library(ggplot2)
library(tidyr)
library(dplyr)

# for GO term overrepresentation etc
library(clusterProfiler)

# for plotting
library(ComplexHeatmap)
library(circlize)
library(viridis)
library(dendsort)
library(vcfR)

# Functions and variables used throughout ====

annotation_compass <- function(label,
                               position = c('N','NE','E','SE','S','SW','W','NW'),
                               padding = grid::unit(c(0.5,0.5),"line"), ...){
  position <- match.arg(position)
  x <- switch (position,
               N = 0.5,
               NE = 1,
               E = 1,
               SE = 1,
               S = 0.5,
               SW = 0,
               W = 0,
               NW = 0
  )
  y <- switch (position,
               N = 1,
               NE = 1,
               E = 0.5,
               SE = 0,
               S = 0,
               SW = 0,
               W = 0.5,
               NW = 1
  )
  hjust <- switch (position,
                   N = 0.5,
                   NE = 1,
                   E = 1,
                   SE = 1,
                   S = 0.5,
                   SW = 0,
                   W = 0,
                   NW = 0
  )
  vjust <- switch (position,
                   N = 1,
                   NE = 1,
                   E = 0.5,
                   SE = 0,
                   S = 0,
                   SW = 0,
                   W = 0.5,
                   NW = 1
  )
  f1 <- switch (position,
                N = 0,
                NE = -1,
                E = -1,
                SE = -1,
                S = 0,
                SW = 1,
                W = 1,
                NW = 1
  )
  f2 <- switch (position,
                N = -1,
                NE = -1,
                E = 0,
                SE = 1,
                S = 1,
                SW = 1,
                W = 0,
                NW = -1
  )
  annotation_custom(grid::textGrob(label,
                                   x = grid::unit(x,"npc") + f1*padding[1] ,
                                   y = grid::unit(y,"npc") + f2*padding[2],
                                   hjust = hjust, vjust = vjust, ...))
}

# Parameters for heatmap plotting ====

gene_expression_col_fun <- colorRamp2(
  seq(from = -3, to = 3, length.out = 10),
  inferno(10)
)

gene_expression_col_fun_scaled <- colorRamp2(
  seq(from = 0, to = 1, length.out = 10),
  inferno(10)
)

gene_expression_col_fun_logPvals <- colorRamp2(
  seq(from = 0, to =5.2, length.out = 10),
  inferno(10)
)

gene_expression_lgd_list <- list(
  col_fun = gene_expression_col_fun,
  title = "",
  at = c(-3, 0, 3),
  labels = c("-3", "0", "3")
)

# Load data frame ====

phenotype_data_meta <- readxl::read_excel(
  "data/phenotype_data_with_RNAseq_labels.xlsx",
  sheet = 2,
  range = "A1:E250",
  col_types = c(
    "numeric",
    "numeric",
    "text",
    "date",
    "date"
  )
)
names(phenotype_data_meta)[1] <- "sample_number"

phenotype_data_meta$Condition <- as.factor(phenotype_data_meta$Condition)

phenotype_data_all <- as.data.frame(phenotype_data_meta)

rm(phenotype_data_meta)

# first load the growth data as TEXT - to include dead / FHB infection notes ====
growth_data_text <- readxl::read_excel(
  "data/phenotype_data_with_RNAseq_labels.xlsx",
  sheet = 2,
  range = "F1:N250",
  col_types = "text"
)

growth_dead_check_df <- apply(growth_data_text, c(1,2), toupper)
growth_dead_check_df <- growth_dead_check_df == "DEAD"
dead_samples <- (rowSums(growth_dead_check_df) > 0)

# if any of the height variables say "dead"
phenotype_data_all$died <- dead_samples

rm(growth_data_text, growth_dead_check_df, dead_samples)

# also load growth data as NUMERIC - so that the heights can be used ====
growth_data_numeric <- readxl::read_excel(
  "data/phenotype_data_with_RNAseq_labels.xlsx",
  sheet = 2,
  range = "F1:N250",
  col_types = "numeric"
)

# can't save the dates in the main data frame but do load them
height_measurement_dates <- sapply(colnames(growth_data_numeric),
                                   function(datenum_in) {
                                     return(as.character(as.Date(as.numeric(datenum_in), origin = "1899-12-30")))
                                   }
)

# now change the column names to be easy to access
colnames(growth_data_numeric) <- sapply(1:9, function(i_in) {
  paste0("height_", i_in)
})
names(height_measurement_dates) <- colnames(growth_data_numeric)

phenotype_data_all <- cbind(phenotype_data_all, growth_data_numeric)

rm(growth_data_numeric)

# finally process all the extra data about harvesting and RNA-seq ====

harvesting_data <- readxl::read_excel(
  "data/phenotype_data_with_RNAseq_labels.xlsx",
  sheet = 2,
  range = "O1:AA250",
  col_types = c(
    "date",
    "date",
    "date",
    "numeric",
    "numeric",
    "numeric",
    "numeric",
    "numeric",
    "numeric",
    "text",
    "text",
    "text",
    "text"
  )
)

# change text "NA" to R NAs
harvesting_data[, 10:13] <- apply(harvesting_data[, 10:13], c(1,2),
                                  function(value_in) {
                                    ifelse(value_in == "NA", NA, value_in)
                                  })

phenotype_data_all <- cbind(phenotype_data_all, harvesting_data)

rm(harvesting_data)

# variable_descriptions <- readxl::read_excel(
#   "data/phenotype_data_with_RNAseq_labels.xlsx",
#   sheet = 1,
#   skip = 3,
#   col_names = FALSE
# )

# Remove the weird samples ====

# T53 apparently died but was then sequenced
# Only one C91 was sequenced but there are two labelled C91 RNA samples
phenotype_data_all <- phenotype_data_all %>%
  filter(!(`RNA extraction ID` %in% c("53", "91_2")))

# Only keep sequenced samples ====

phenotype_data_all$was_sequenced <- !(is.na(
  phenotype_data_all$`RNA seq data name`
))

phenotype_data_all <- phenotype_data_all %>% filter(was_sequenced)

# Add variable to determine if part of a pair or not (or ambiguous) ====

pair_category <- sapply(
  phenotype_data_all$`RNA seq data name`,
  function(rna_name) {

    # if there is no _1 or _2 at the end, must be a head from a single plant
    if (stringr::str_sub(rna_name, -2, -2) != "_") {
      return('single_plant')
    } else {
      # now check for the matching pair
      last_two <- stringr::str_sub(rna_name, -2)

      if (!(last_two %in% c("_1", "_2"))) stop("Bad RNA seq name")

      if (last_two == "_1") {
        should_match <- paste0(stringr::str_sub(rna_name, end = -3), "_2")
        if (should_match %in% phenotype_data_all$`RNA seq data name`) {
          return("paired")
        } else {
          return("ambiguous")
        }
      }
    }

    if (last_two == "_2") {
      should_match <- paste0(stringr::str_sub(rna_name, end = -3), "_1")
      if (should_match %in% phenotype_data_all$`RNA seq data name`) {
        return("paired")
      } else {
        return("ambiguous")
      }
    }
  }
)

phenotype_data_all$pair_category <- as.factor(pair_category)

rm(pair_category)

# also create a variable with the matching name for each sample
paired_sample <- sapply(
  phenotype_data_all$`RNA seq data name`,
  function(rna_name) {
    is_paired <- ((phenotype_data_all %>%
                     filter(`RNA seq data name` == rna_name) %>%
                     select(pair_category))[1,1] == "paired")

    if (is_paired) {
      last_two <- stringr::str_sub(rna_name, -2)

      if (last_two == "_1") {
        return(paste0(stringr::str_sub(rna_name, end = -3), "_2"))
      } else {
        return(paste0(stringr::str_sub(rna_name, end = -3), "_1"))
      }

    } else {
      return(NA)
    }
  }
)

phenotype_data_all$paired_sample <- paired_sample
rm(paired_sample)

# load STAR gene counts ====

STAR_in_files <- list.files(path = "data/STAR_readpergene", full.names = TRUE)

# read one file to set up the data.frame
# the first column is gene IDs
# the second is gene counts
gnames_in <- read.delim(STAR_in_files[1], skip = 4, header = FALSE)[, 1]

STAR_gene_counts <- data.frame(matrix(nrow = length(gnames_in), ncol = 0))
row.names(STAR_gene_counts) <- gnames_in

for (fname in STAR_in_files) {
  temp_in <- read.delim(fname, skip = 4, header = FALSE)[, 1:2]
  sample_name <- gsub("data/STAR_readpergene/", "", fname)
  sample_name <- gsub(".ReadsPerGene.out.tab", "", sample_name)

  STAR_gene_counts[temp_in[,1], sample_name] <- temp_in[,2]
}

STAR_gene_counts <- STAR_gene_counts[, phenotype_data_all$`RNA seq data name`]

rm(STAR_in_files, gnames_in, temp_in, sample_name, fname)

# Create Counts Per Million table ====

sample_sum_counts <- colSums(STAR_gene_counts)

unfiltered_CPMs <- STAR_gene_counts
for (col_i in 1:ncol(unfiltered_CPMs)) {
  unfiltered_CPMs[, col_i] <- (1e6 / sample_sum_counts[col_i]) *
    unfiltered_CPMs[, col_i]
}

rm(col_i, sample_sum_counts)

# Select low threshold ====

low_removed_func <- function(low_threshold) {
  new_df <- unfiltered_CPMs %>%
    mutate(sum_counts = rowSums(across(where(is.numeric)))) %>%
    filter(sum_counts != 0) %>%
    filter(sum_counts >= low_threshold) %>%
    select(!sum_counts)

  return(new_df)
}

num_removed_func <- function(low_threshold) {
  return(nrow(unfiltered_CPMs) - nrow(low_removed_func(low_threshold)))
}

threshold_tests <- seq(from = 0, to = 5, by = 0.25)

low_plot <- ggplot(data.frame(low_threshold = threshold_tests,
                              num_removed = sapply(threshold_tests, num_removed_func)),
                   aes(x = low_threshold, y = num_removed)) +
  geom_point() +
  geom_vline(xintercept = 1) +
  xlab("Threshold for low gene expression (CPM)") +
  ylab("Number of genes removed")

ggsave("figures/supplements/0_low_plot.svg",
       low_plot, width = 6, height = 4, units = "in")

rm(low_plot)

filtered_CPMs <- low_removed_func(1)

rm(threshold_tests, low_removed_func, num_removed_func)

# Save data tables for elastic net modelling ====

elastic_net_models <- phenotype_data_all %>%
  select(contains("height") | `RNA seq data name` | AUDPC |
           pair_category | contains("Severity") | Condition)

write.csv(elastic_net_models, file = "outputs/data_tables/elastic_net_data.csv")

rm(elastic_net_models)

z_scored_log_CPMs <- as.data.frame(t(scale(t(log10(filtered_CPMs + 1)),
                                           center = TRUE,
                                           scale = TRUE)))

write.csv(signif(filtered_CPMs, 5),
          file = "outputs/data_tables/CPMs.csv")

write.csv(signif(z_scored_log_CPMs, 5),
          file = "outputs/data_tables/z_scored_log_CPMs.csv")

# useful for heatmaps
scaled_and_truncated_CPMs <- apply(z_scored_log_CPMs,
                                   c(1,2), function(val) {
                                     if (val > 3) val <- 3
                                     if (val < -3) val <- -3
                                     return(val)
                                   }
)

# Load helper functions / data frames for reading the annotation ====

gff_annotation <- ape::read.gff("data/annotation/Synergy_w_interpro.gff3")

GO_containing_rows <- stringr::str_detect(gff_annotation$attributes, "Ontology")
only_GO_rows <- gff_annotation[GO_containing_rows, ]

rm(GO_containing_rows)

# returns all GO terms related to a gene ID
get_GO_for_gene_transcript <- function(gene_id) {

  # don't want g2 to also match g200 or g201 ...
  # try to make a regex that only allows the gene_id then non-numeric char

  # NOTE: this only matches transcripts at the moment - since genes end with an
  # end of line character
  gene_containing_rows <- stringr::str_detect(only_GO_rows$attributes,
                                              paste0("ID=", gene_id, "[^0-9]"))
  specific_df <- only_GO_rows[gene_containing_rows, ]

  # there may be multiple rows, so just return all GO terms in any row
  GO_summarised <- unique(unlist(
    stringr::str_extract_all(specific_df[, "attributes"], "GO:[0-9]*")
  ))

  return(GO_summarised)
}

gene_location_df <- gff_annotation %>%
  filter(type == "gene") %>%
  mutate(gene_id = stringr::str_remove_all(attributes, "ID="), .before = seqid)

# take a single chromosome and position and return a list of gene IDs
# overlapping that base
get_genes_from_location <- function(CHROM_in, POS_in) {
  # coerce POS_in to a numeric - otherwise the filtering goes haywire!!
  POS_in <- as.numeric(POS_in)

  subset_loc_df <- gene_location_df %>%
    filter(seqid == CHROM_in) %>%
    filter(start <= POS_in) %>%
    filter(end >= POS_in) %>%
    select(gene_id)

  return(subset_loc_df[, "gene_id"])
}

# Prepare data for clusterProfiler  ====

full_GO_annotation_file <- "outputs/data_tables/full_GO_annotation.Rdata"

if (!file.exists(full_GO_annotation_file)) {

  # process the attributes variable to produce transcript IDs, gene IDs, and GO
  GO_df_rough <- only_GO_rows %>%
    select(attributes) %>%
    mutate(transcript_ID = stringr::str_extract(attributes,
                                                paste0("ID=.*;P"))) %>%
    mutate(transcript_ID = stringr::str_remove(transcript_ID, "ID=")) %>%
    mutate(transcript_ID = stringr::str_remove(transcript_ID, ";P")) %>%
    mutate(gene_ID = stringr::str_remove(transcript_ID, ".t.*")) %>%
    mutate(GO_terms = stringr::str_extract_all(attributes, "GO:[0-9]*")) %>%
    select(-attributes)

  # now need to process this to create an input for buildGOmap
  # we need to have 2 columns, one with the GO terms and another with the genes
  # there can be duplicate GO terms, and one gene per GO term
  all_GO_terms <- unique(unlist(GO_df_rough$GO_terms))

  genes_per_GO <- pbapply::pbsapply(all_GO_terms, function(GO_term) {
    GO_df_single <- GO_df_rough[unlist(lapply(GO_df_rough$GO_terms,
                                              function(glist) {
                                                GO_term %in% glist
                                              })),
    ]

    return(unique(GO_df_single$gene_ID))
  })

  term_to_gene <- data.frame(matrix(NA, ncol = 2, nrow = 0))
  for (i in 1:length(genes_per_GO)) {
    go_term <- names(genes_per_GO)[i]
    single_df <- data.frame(go_term, genes_per_GO[[go_term]])
    term_to_gene <- rbind(term_to_gene, single_df)
  }
  names(term_to_gene) <- c("GO TERM", "GENE")

  # process using GOSemSim

  full_GO_annotation <- buildGOmap(term_to_gene)

  save(full_GO_annotation, file = full_GO_annotation_file)
  rm(term_to_gene, genes_per_GO, all_GO_terms, GO_df_rough, single_df, i, go_term)
} else {
  load(full_GO_annotation_file)
}

rm(full_GO_annotation_file)

# Create a named vector to clean up file names (OrthoFinder) ====

# Can be used to correct all the names of samples in different files
improved_names <- c("Barley (Morex v3)",
                    "Rice (Nipponbare)",
                    # two versions of the maize file crop up
                    "Maize (B73)",
                    "Maize (B73)",
                    "Wheat (Chinese Spring)",
                    "Barley (AAC Synergy)")
names(improved_names) <-
  c("GCF_904849725.1_MorexV3_pseudomolecules_assembly_translated_cds",
    "GCF_034140825.1_ASM3414082v1_translated_cds",
    # two versions of the maize file crop up
    "GCF_902167145.1_Zm.B73.REFERENCE.NAM.5.0_translated_cds",
    "GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_translated_cds",
    "GCF_018294505.1_IWGSC_CS_RefSeq_v2.1_translated_cds",
    "our_annotation_prots")

replace_name_if_available <- function(names_in) {
  output_names <- names_in

  # find where we have a name we can replace
  test_name <- improved_names[names_in]
  replace_positions <- which(!is.na(test_name))

  output_names[replace_positions] <- test_name[replace_positions]

  return(output_names)
}

# Load the data frame of AAC Synergy Orthologs ====

processed_orthos_file <- "outputs/data_tables/AAC_synergy_orthos.RData"

if (!file.exists(processed_orthos_file)) {
  AAC_synergy_orthos <- read.delim(
    "data/orthoFinder/our_annotation_prots.tsv"
  )

  AAC_synergy_orthos <- AAC_synergy_orthos %>%
    mutate(Species = replace_name_if_available(Species)) %>%
    rename_with(replace_name_if_available)

  # Make new rows for every gene mentioned and remove .[transcript_ID]
  AAC_synergy_orthos <- AAC_synergy_orthos %>%
    mutate(`Barley (AAC Synergy)` = strsplit(
      as.character(`Barley (AAC Synergy)`), ", ")
    ) %>%
    unnest(`Barley (AAC Synergy)`) %>%
    mutate(`Barley (AAC Synergy)` = trimws(`Barley (AAC Synergy)`)) %>%
    mutate(`Barley (AAC Synergy)` = tools::file_path_sans_ext(
      `Barley (AAC Synergy)`
    ))

  # Also expand all the orthologs
  AAC_synergy_orthos <- AAC_synergy_orthos %>%
    mutate(Orthologs = strsplit(
      as.character(Orthologs), ", ")
    ) %>%
    unnest(Orthologs) %>%
    mutate(Orthologs = trimws(Orthologs))

  save(AAC_synergy_orthos, file = processed_orthos_file)

} else {
  load(processed_orthos_file)
}

# Retreive amino acid sequences based on genes ====

###Try out Synergy AAC
#chr6 <- ape::read.FASTA(
#  "data/Synergy_AAC/Ch6_Synergy_AAC.fasta",
#  type="DNA"
#)

#extract_chr6_seqs <- function(pos){
#  detect_regex <- paste0("gene=", gene_vec, " ", collapse = "|")

#  annotation_AAs[
#    stringr::str_detect(names(annotation_AAs), detect_regex)
#  ]
#}

annotation_AAs <- ape::read.FASTA(
  "data/annotation/prot_seq.fa",
  type = "aa"
)

extract_AA_seqs <- function(gene_vec) {
  detect_regex <- paste0("gene=", gene_vec, " ", collapse = "|")

  annotation_AAs[
    stringr::str_detect(names(annotation_AAs), detect_regex)
  ]
}

# ape stores fasta data as raw - so this is a convenience function to get the
# protein sequences as strings
convert_AA_seqs_to_strs <- function(AA_list, remove_stop_asterix = TRUE) {

  return(lapply(as.character(AA_list), function(obj_in) {
    collapsed_str <- paste0(obj_in, collapse = "")

    if (remove_stop_asterix) {
      stringr::str_remove_all(collapsed_str,
                              pattern = "\\*")
    } else {
      collapsed_str
    }

  }))

}



gene_location_df <- gff_annotation %>%
  filter(type == "gene") %>%
  mutate(gene_id = stringr::str_remove_all(attributes, "ID="), .before = seqid)

# take a single chromosome and position and return a list of gene IDs
# overlapping that base
get_genes_from_location <- function(CHROM_in, POS_in) {
  # coerce POS_in to a numeric - otherwise the filtering goes haywire!!
  POS_in <- as.numeric(POS_in)

  subset_loc_df <- gene_location_df %>%
    filter(seqid == CHROM_in) %>%
    filter(start <= POS_in) %>%
    filter(end >= POS_in) %>%
    select(gene_id)

  return(subset_loc_df[, "gene_id"])
}


transcript_location_df <- gff_annotation %>%
  filter(type == "transcript") %>%
  mutate(gene_id = stringr::str_remove_all(attributes, "ID="), .before = seqid)

# take a single chromosome and position and return a list of gene IDs
# overlapping that base
get_transcript_from_location <- function(CHROM_in, POS_in) {
  # coerce POS_in to a numeric - otherwise the filtering goes haywire!!
  POS_in <- as.numeric(POS_in)

  subset_loc_df <- transcript_location_df %>%
    filter(seqid == CHROM_in) %>%
    filter(start <= POS_in) %>%
    filter(end >= POS_in) %>%
    select(gene_id)

  return(subset_loc_df[, "gene_id"])
}


reformatDNA  <- function(dna){
  ## DNAbin to matrix

  temp <- as.character(dna)

  ## As DNAbin uses a bitCode, the codes must be translated to standard chars.

  temp <- car::recode(temp,"'88'='A';
                                      '28'='C'; '04'='-'; '48'='G';
                                      '02'='?'; '18'='T'; 'f0'='N'")

  return(paste(temp, collapse = ""))
}


vcf_non_missing_in <- read.vcfR(
  "outputs/variants/output_filtered.vcf.gz"
)
