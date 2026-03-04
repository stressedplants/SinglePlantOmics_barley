library(vcfR)


# function to clean VCFs for use in PCA ====

# the popmap is used below - so have a separate func for it
fix_popmap_names <- function(vcf_in) {
  popmap <- data.frame(
    id=colnames(vcf_in@gt)[2:length(colnames(vcf_in@gt))],
    pop=substr(colnames(vcf_in@gt)[2:length(colnames(vcf_in@gt))], 3,11)
  )

  # fix sample names - don't want to include directories
  popmap_cleaned <- data.frame(
    id = stringr::str_sub(stringr::str_extract(popmap$id, "[CT].*/"), end = -2),
    pop = stringr::str_extract(popmap$id, "[CT]")
  )
  row.names(popmap_cleaned) <- popmap_cleaned$id

  return(popmap_cleaned)
}

# popmap in should be the output from fix_popmap_names
# this then fixes the names of variables and genotypes
correct_names_gt <- function(vcf_in, popmap_in) {

  vcf_in_cleaned <- vcf_in
  colnames(vcf_in_cleaned@gt)[
    2:length(colnames(vcf_in_cleaned@gt))
  ] <- popmap_in$id

  # strip any information after the genotype
  # this also applied to the format column - e.g. "GT:PL:DP" becomes "GT"
  stripped_gt <- matrix(
    stringr::str_split_i(vcf_in_cleaned@gt, ":", 1),
    ncol = ncol(vcf_in_cleaned@gt)
  )

  # also change any / for | to ensure consistency between phased vs unphased GT
  stripped_gt <- matrix(
    stringr::str_replace_all(stripped_gt, "/", "|"),
    ncol = ncol(stripped_gt)
  )
  colnames(stripped_gt) <- colnames(vcf_in_cleaned@gt)

  vcf_in_cleaned@gt <- stripped_gt

  return(vcf_in_cleaned)
}

# This replaces all instances of "0/0" with 0, "0/1" or "1/0" with 1,
# and "1/1" with 2. It returns a numeric matrix that codes the genotype info.
#
# Before processing, it removes the first column (expected to only contain "GT")
# and throws an error if the remaining values are not all one of the expected
# genotypes.
produce_numeric_gt <- function(char_gt) {

  # check there are no dodgy characters
  # char_gt is a matrix, so c(char_gt) flattens it to a vector
  if (length(setdiff(unique(c(char_gt[,-1])),
                     c("0|0", "0|1", "1|0", "1|1"))) > 0) {
    stop(paste0("Unexpected genotypes in the input! These include:\n",
                head(setdiff(unique(c(char_gt[,-1])),
                             c("0|0", "0|1", "1|0", "1|1")))))
  }

  if (length(setdiff(unique(c(char_gt[,1])),
                     c("GT"))) > 0) {
    stop(paste0("Unexpected FORMAT characters in the input! These include:\n",
                head(setdiff(unique(c(char_gt[,1])),
                             c("GT")))))
  }

  char_gt_numeric <- char_gt
  char_gt_numeric[char_gt == "0|0"] <- 0
  char_gt_numeric[char_gt == "0|1"] <- 1
  char_gt_numeric[char_gt == "1|0"] <- 1
  char_gt_numeric[char_gt == "1|1"] <- 2

  # drop the FORMAT column
  char_gt_numeric <- char_gt_numeric[, -1]

  char_gt_matrix <- matrix(
    as.numeric(char_gt_numeric),
    nrow = nrow(char_gt_numeric)
  )
  colnames(char_gt_matrix) <- colnames(char_gt_numeric)

  return(char_gt_matrix)
}

# takes a pca object and plots the samples coloured by treatment vs. control
plot_pca_variant <- function(pca_in,
                             title_in = "Samples by PCA of variants") {
  pca_summary <- summary(pca_in)

  pca_colours <- vcf_non_missing_popmap[
    row.names(pca_in$x), # so no sample names are mixed up
    "pop"
  ]

  pca_colours <- sapply(pca_colours, function(group_in) {
    ifelse(group_in == "C", "black", "red")
  })

  plot(
    pca_in$x[, 1],
    pca_in$x[, 2],
    col = pca_colours,
    xlab = paste0("PC1 (",
                  sprintf(pca_summary$importance[2, 1]*100, fmt = "%#.1f"),
                  "% of variance)"),
    ylab = paste0("PC2 (",
                  sprintf(pca_summary$importance[2, 2]*100, fmt = "%#.1f"),
                  "% of variance)"),
    main = title_in,
    pch = 1
  )
}
#

