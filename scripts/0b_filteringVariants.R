library(vcfR)

##please note that this requires VCF files which are part of the supplements,
##but that are too big to have in this repository (available on GEO)
##It is fine to skip running this section, as the outputs of this analysis are
##already in the outputs folder and in the figures/supplement section

#library(devtools)
#devtools::install_github("DevonDeRaad/SNPfiltR")
#library(SNPfiltR)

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

# Read in data - ONLY KEEP SNPs WHERE ALL SAMPLES DON'T HAVE MISSING DATA ====

vcf_non_missing_in <- read.vcfR(
  "data/variant_data/only_SNPs_missing_1.recode.vcf"
)

# Fix sample names (to not include directories) ====

vcf_non_missing_popmap <- fix_popmap_names(vcf_non_missing_in)

vcf_non_missing <- correct_names_gt(
  vcf_non_missing_in, vcf_non_missing_popmap
)

# find how many SNPs are on chromosomes vs. scaffolds ====

snp_on_chrom <- stringr::str_detect(vcf_non_missing@fix[, "CHROM"], "CM")
snp_on_scaff <- stringr::str_detect(vcf_non_missing@fix[, "CHROM"], "JAFEGY")

message(paste0("Sanity check 1 - do CHROM names contain both 'CM' and ",
               "'JAFEGY?' ",
               "(They should not!)"))
message(ifelse(any(snp_on_chrom & snp_on_scaff), "Yes", "No"))

message(paste0("Sanity check 2 - do CHROM names containing CM and JAFEGY ",
               "add up to total VCF? (They should!)"))
message(ifelse(sum(snp_on_chrom | snp_on_scaff) == nrow(vcf_non_missing@fix),
               "Yes", "No"))

rm(snp_on_chrom, snp_on_scaff)

# Function for PCA plotting ====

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

# Filter heterzgyous-only variants ====

geno_numeric <- produce_numeric_gt(vcf_non_missing@gt)

# Remove rows which are uniformly one genotype - for example
# from results which were phased as 0/1 or 1/0 in all samples.

uniform_rows <- apply(geno_numeric, 1, function(row_in) {
  all(row_in == row_in[1])
})

geno_numeric <- geno_numeric[!uniform_rows, ]

# save a vcf with the non-genotyped rows
vcf_for_output <- vcf_non_missing
vcf_for_output@fix <- vcf_for_output@fix[!uniform_rows, ]
vcf_for_output@gt <- vcf_for_output@gt[!uniform_rows, ]

write.vcf(
  vcf_for_output,
  "outputs/variants/output_filtered.vcf.gz"
)

# MAF of remaining variants ====

MAF_df <- maf(vcf_for_output)

svg("figures/supplements/notUsed/MAF_hist.svg",
    width = 6, height = 4)
hist(MAF_df[, "Count"],
     nclass = 280,
     xlab = "Count of minor allele (out of 280)",
     main = "")
dev.off()

rm(vcf_for_output, MAF_df)

# PCA on variants ====
variant_pca <- prcomp(t(geno_numeric))
# these don't seem to be related to control vs. treatment which is important
svg("figures/supplements/2_PCA_no_missing.svg",
    width = 7,
    height = 5,
    pointsize = 16)
plot_pca_variant(variant_pca)
legend("center", legend = c("Control", "Treatment"),
       pch = 1, col = c("black", "red"))
abline(v = 0, lty = "dashed")
dev.off()

# save groups for later analysis
snp_group_1 <- names(which(variant_pca$x[, 1] < 0))
snp_group_2 <- names(which(variant_pca$x[, 1] >= 0))

# what are they?
weight_threshold <- 0.02
snp_row_nums <- which(abs(variant_pca$rotation[,1]) > weight_threshold)

location_data <- vcf_non_missing@fix[!uniform_rows, ][snp_row_nums, ]
chrom_or_scaff <- stringr::str_sub(location_data[,1], start = 1, end = 2)
chrom_or_scaff <- sapply(chrom_or_scaff, function(str_in) {
  if (str_in == "CM") return("chromosome")
  if (str_in == "JA") return("scaffold")
})
location_output <- table(chrom_or_scaff)

svg("figures/supplements/1_PCA_loadings_no_missing.svg",
    width = 7,
    height = 5,
    pointsize = 16)
# there are some SNPs with very strong loadings on PC1
plot(variant_pca$rotation[,1],
     xlab = "Variables (in arbitrary order)", ylab = "Weight on PC1")
abline(h = weight_threshold, col = "red")
abline(h = -weight_threshold, col = "red")
text(x = 100, y = -0.05,
     labels = paste0("SNPs with high weight: \n",
                     "On chromosomes: ", location_output["chromosome"], "\n",
                     "On scaffolds: ", location_output["scaffold"]),
     pos = 4,
     cex = 0.7)
dev.off()

# Are pairs always in the same subgroup and do they cluster together? ====

pairs_df <- phenotype_data_all %>%
  select(paired_sample, `RNA seq data name`) %>%
  drop_na()

pair_snp_groups <- apply(pairs_df, 1, function(row_in) {
  if (row_in[1] %in% snp_group_1) {
    return(row_in[2] %in% snp_group_1)
  } else {
    return(row_in[2] %in% snp_group_2)
  }
})

message('Are all pairs in the same SNP subgroup? (Should be genetically identical)')
message(all(pair_snp_groups))

# DGE between 2 SNP-determined sample subgroups ====

CPMs_group_1 <- filtered_CPMs[
  , phenotype_data_all$`RNA seq data name` %in% snp_group_1
]

CPMs_group_2 <- filtered_CPMs[
  , phenotype_data_all$`RNA seq data name` %in% snp_group_2
]

# DGE w/ non-parametric test ====
wilcox_variants_test_file <- "outputs/variants/wilcox_output.RData"

if (!file.exists(wilcox_variants_test_file)) {
  wilcox_output_variants <- sapply(row.names(filtered_CPMs), function(gene_id) {
    wilcox.test(as.numeric(CPMs_group_1[gene_id, ]),
                as.numeric(CPMs_group_2[gene_id, ]))
  })

  save(wilcox_output_variants,
       file = wilcox_variants_test_file)
} else {
  load(wilcox_variants_test_file)
}

adjusted_p_vals <- p.adjust(wilcox_output_variants["p.value", ],
                            method = "BH")

# find the log fold changes
log_fold_changes <- log2(rowMeans(as.matrix(CPMs_group_2)) /
                           rowMeans(as.matrix(CPMs_group_1)))

# Make a custom volcano plot
volcano_data <- data.frame(id = row.names(filtered_CPMs),
                           log2FoldChange = log_fold_changes,
                           p_adj = adjusted_p_vals)

volcano_data$diffexpressed <- "NO"
volcano_data$diffexpressed[volcano_data$log2FoldChange > 1 &
                             volcano_data$p_adj < 0.05] <- "UP"
volcano_data$diffexpressed[volcano_data$log2FoldChange < -1 &
                             volcano_data$p_adj < 0.05] <- "DOWN"

print(paste0("Number of up-regulated genes ",
             "(log2FoldChange > 1 and p_adj < 0.05): ",
             sum(volcano_data$diffexpressed == "UP")))

print(paste0("Number of down-regulated genes ",
             "(log2FoldChange < -1 and p_adj < 0.05): ",
             sum(volcano_data$diffexpressed == "DOWN")))

write.csv(
  volcano_data,
  "outputs/variants/variant_DEGs.csv",
  row.names = FALSE
)

list_total_DEs <- volcano_data$id[
  volcano_data$diffexpressed == "UP" | volcano_data$diffexpressed == "DOWN"
]

# plot adding up all layers we have seen so far
volcano_plot <- ggplot(
  data = volcano_data,
  aes(x = log2FoldChange,
      y = -log10(p_adj),
      col = diffexpressed)
) +
  geom_point() +
  theme_minimal(base_size = 14) +
  scale_color_manual(values = c("red", "black", "blue")) +
  geom_vline(xintercept = c(-1, 1), col = "red") +
  geom_hline(yintercept = -log10(0.05), col = "red")

ggsave("figures/supplements/3_volcano_plot_pcGroups.svg",
       volcano_plot, width = 6, height = 4, units = "in")

subgroup_labelled_by_sample <- sapply(names(filtered_CPMs), function(sname) {
  if (sname %in% snp_group_1) {
    return('group_1')
  } else {
    if (sname %in% snp_group_2) {
      return('group_2')
    } else {
      stop('No assigned group')
    }
  }
})

subgroup_anno <- columnAnnotation(
  df = data.frame(subgroup = as.factor(subgroup_labelled_by_sample)),
  col = list("subgroup" = c(group_1 = "orange", group_2 = "blue"))
)

variant_DEG_heatmap <- ComplexHeatmap::Heatmap(
  scaled_and_truncated_CPMs[list_total_DEs, ],
  top_annotation = subgroup_anno,
  name = "Genotype",
  col = gene_expression_col_fun,
  heatmap_legend_param = gene_expression_lgd_list,
  use_raster = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE
)

svg("figures/supplements/notUsed/DEG_heatmap.svg",
    width = 10, height = 5)
ComplexHeatmap::draw(variant_DEG_heatmap)
dev.off()

# Remove DEGs (related to subgroups) ====

filtered_CPMs <- filtered_CPMs[
  !(row.names(filtered_CPMs) %in% list_total_DEs),
]


# Process full chromosomes, to contain the 200 bp region surrounding each variant
######These files were all downloaded from https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_017309745.1/

extract_seqs <- function(fasta, pos, buffer=200){
  reformatDNA(fasta[[1]][(pos-buffer):(pos+buffer)])
}

extract_all_genes_from_chr <- function(fasta, vcf, chr, buffer=200){
  ids=which(vcf@fix[,"CHROM"]==chr)
  temp=lapply(vcf@fix[ids,"POS"], function(i){
      extract_seqs(fasta, as.numeric(i), buffer)
  })
  names(temp)=paste(vcf@fix[ids,"CHROM"], vcf@fix[ids,"POS"], sep="_")
  temp
}

chr6 <- ape::read.FASTA(
  "data/Synergy_AAC/Ch6_Synergy_AAC.fasta",
  type="DNA"
)
sequences_flanking_variants_chr=extract_all_genes_from_chr(chr6, vcf_non_missing_in, "CM029686.1")
save( sequences_flanking_variants_chr, file="outputs/Synergy_AAC/sequences_flanking_variants_CM029686.1.RData")
rm(chr6)
rm(sequences_flanking_variants_chr)

chr <- ape::read.FASTA(
  "data/Synergy_AAC/Ch0_Synergy_AAC.fasta",
  type="DNA"
)
sequences_flanking_variants_chr=extract_all_genes_from_chr(chr, vcf_non_missing_in, "CM029680.1")
save( sequences_flanking_variants_chr, file="outputs/Synergy_AAC/sequences_flanking_variants_CM029680.1.RData")
rm(chr)
rm(sequences_flanking_variants_chr)

chr <- ape::read.FASTA(
  "data/Synergy_AAC/Synergy_chr1.fasta",
  type="DNA"
)
sequences_flanking_variants_chr=extract_all_genes_from_chr(chr, vcf_non_missing_in, "CM029681.1")
save( sequences_flanking_variants_chr, file="outputs/Synergy_AAC/sequences_flanking_variants_CM029681.1.RData")
rm(chr)
rm(sequences_flanking_variants_chr)

chr <- ape::read.FASTA(
  "data/Synergy_AAC/Synergy_chr2.fasta",
  type="DNA"
)
sequences_flanking_variants_chr=extract_all_genes_from_chr(chr, vcf_non_missing_in, "CM029682.1")
save( sequences_flanking_variants_chr, file="outputs/Synergy_AAC/sequences_flanking_variants_CM029682.1.RData")
rm(chr)
rm(sequences_flanking_variants_chr)

chr <- ape::read.FASTA(
  "data/Synergy_AAC/Synergy_chr3.fasta",
  type="DNA"
)
sequences_flanking_variants_chr=extract_all_genes_from_chr(chr, vcf_non_missing_in, "CM029683.1")
save( sequences_flanking_variants_chr, file="outputs/Synergy_AAC/sequences_flanking_variants_CM029683.1.RData")
rm(chr)
rm(sequences_flanking_variants_chr)

chr <- ape::read.FASTA(
  "data/Synergy_AAC/Synergy_chr4.fasta",
  type="DNA"
)
sequences_flanking_variants_chr=extract_all_genes_from_chr(chr, vcf_non_missing_in, "CM029684.1")
save( sequences_flanking_variants_chr, file="outputs/Synergy_AAC/sequences_flanking_variants_CM029684.1.RData")
rm(chr)
rm(sequences_flanking_variants_chr)

chr <- ape::read.FASTA(
  "data/Synergy_AAC/Synergy_chr5.fasta",
  type="DNA"
)
sequences_flanking_variants_chr=extract_all_genes_from_chr(chr, vcf_non_missing_in, "CM029685.1")
save( sequences_flanking_variants_chr, file="outputs/Synergy_AAC/sequences_flanking_variants_CM029685.1.RData")
rm(chr)
rm(sequences_flanking_variants_chr)




# Remove unnecessary variables ====

rm(
  snp_group_1,
  snp_group_2,
  snp_row_nums,
  subgroup_labelled_by_sample,
  weight_threshold,
  wilcox_variants_test_file,
  wilcox_output_variants,
  uniform_rows,
  pair_snp_groups,
  location_output,
  log_fold_changes,
  list_total_DEs,
  chrom_or_scaff,
  adjusted_p_vals,
  volcano_data,
  volcano_plot,
  vcf_non_missing_popmap,
  vcf_non_missing,
  vcf_non_missing_in,
  variant_pca,
  variant_DEG_heatmap,
  subgroup_anno,
  pairs_df,
  location_data,
  gene_location_df,
  geno_numeric,
  CPMs_group_1,
  CPMs_group_2,
  fix_popmap_names,
  produce_numeric_gt,
  correct_names_gt,
  plot_pca_variant
)

gc()
