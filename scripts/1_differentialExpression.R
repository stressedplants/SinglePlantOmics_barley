#############################
# Description: Determine if differentially expressed genes are correlated with traits
#############################

####Set-up
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

#BiocManager::install("GOfuncR")
library(GOfuncR)


################
# Step 1:  Perform differential gene expression analysis between treatment and controls

# Create factor with sample names for treatments - plotting ====

treatment_factor <- phenotype_data_all$Condition
names(treatment_factor) <- phenotype_data_all$`RNA seq data name`

# Create separate CPM tables for control and treatmet ====

CPMs_control <- filtered_CPMs[,
                              phenotype_data_all$`RNA seq data name`[phenotype_data_all$Condition == "Control"]
]

CPMs_treatment <- filtered_CPMs[,
                                phenotype_data_all$`RNA seq data name`[phenotype_data_all$Condition == "Treatment"]
]

# DGE w/ non-parametric test ====

wilcox_test_file <- "outputs/treatment_v_control/wilcox_output.RData"

if (!file.exists(wilcox_test_file)) {

  wilcox_output <- sapply(row.names(filtered_CPMs), function(gene_id) {
    wilcox.test(as.numeric(CPMs_control[gene_id, ]),
                as.numeric(CPMs_treatment[gene_id, ]))
  })

  save(wilcox_output, file = wilcox_test_file)
} else {
  load(wilcox_test_file)
}

adjusted_p_vals <- p.adjust(wilcox_output["p.value", ],
                            method = "BH")

# find the log fold changes
log_fold_changes <- log2(rowMeans(as.matrix(CPMs_treatment)) /
                           rowMeans(as.matrix(CPMs_control)))

diff_log_fold_boundary <- 0.25
p_adj_boundary <- 0.05

# Make a custom volcano plot
volcano_data <- data.frame(id = row.names(filtered_CPMs),
                           log2FoldChange = log_fold_changes,
                           p_adj = adjusted_p_vals)

volcano_data$diffexpressed <- "NO"
volcano_data$diffexpressed[volcano_data$log2FoldChange > diff_log_fold_boundary &
                             volcano_data$p_adj < p_adj_boundary] <- "UP"
volcano_data$diffexpressed[volcano_data$log2FoldChange < -diff_log_fold_boundary &
                             volcano_data$p_adj < p_adj_boundary] <- "DOWN"

write.csv(
  volcano_data,
  "outputs/treatment_v_control/treatment_v_control_DEGs.csv",
  row.names = FALSE
)

list_total_DEs <- volcano_data$id[
  volcano_data$diffexpressed == "UP" | volcano_data$diffexpressed == "DOWN"
]

print(paste0("Number of up-regulated genes ",
             "(log2FoldChange > ",
             diff_log_fold_boundary,
             " and p_adj < ",
             p_adj_boundary,
             "): ",
             sum(volcano_data$diffexpressed == "UP")))

print(paste0("Number of up-regulated genes ",
             "(log2FoldChange < ",
             -diff_log_fold_boundary,
             " and p_adj < ",
             p_adj_boundary,
             "): ",
             sum(volcano_data$diffexpressed == "DOWN")))


# plot adding up all layers we have seen so far
volcano_plot <- ggplot(
  data = volcano_data,
  aes(x = log2FoldChange,
      y = -log10(p_adj),
      col = diffexpressed,
      text = id)
) +
  geom_point(size = 0.5) +
  scale_color_manual(values = c("red", "black", "blue")) +
  geom_vline(xintercept = c(-diff_log_fold_boundary,
                            diff_log_fold_boundary),
             col = "red") +
  geom_hline(yintercept = -log10(p_adj_boundary), col = "red") +
  theme_classic() +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank()) +
  guides(col = "none")

x_range <- ggplot_build(volcano_plot)$layout$panel_params[[1]]$x.range

density_plot <- ggplot(data = volcano_data %>% filter(!(diffexpressed == "NO")),
                       aes(x = log2FoldChange)) +
  geom_histogram(colour = "black", fill = "darkgrey",
                 binwidth = 0.1) +
  geom_vline(xintercept = c(-diff_log_fold_boundary,
                            diff_log_fold_boundary),
             linetype = 2) +
  scale_x_continuous(limits = x_range, expand = c(0, 0)) +
  scale_y_sqrt() +
  xlab("Fold change (log2 transformed)") +
  theme_minimal()

svg("figures/fig1/0_volcano_plot_treatment_v_control.svg", width = 7,
    height = 5, pointsize = 12)
cowplot::plot_grid(
  volcano_plot,
  density_plot,
  align = "v",
  ncol = 1,
  rel_heights = c(2,1)
)
dev.off()

# Pretty heatmap of differentially expressed genes ====
# (but separate control and treatment samples)

scaled_DEGs <- scaled_and_truncated_CPMs[list_total_DEs, ]

row_DEG_anno <- rowAnnotation(
  df = volcano_data %>% filter(id %in% list_total_DEs) %>% select(diffexpressed),
  col = list("diffexpressed" = c("UP" = "#56A3A6", "DOWN" = "#DB504A")),
  show_annotation_name = FALSE,
  annotation_label = list("diffexpressed" = " ")
)

h1 <- Heatmap(scaled_DEGs[, colnames(CPMs_control)],
              name = "control",
              show_heatmap_legend = FALSE,
              show_row_names = FALSE,
              show_column_names = FALSE,
              col = gene_expression_col_fun,
              left_annotation = row_DEG_anno,
              show_row_dend = FALSE,
              use_raster = FALSE)

AUDPC_annotation_df <- phenotype_data_all %>%
  filter(`RNA seq data name` %in% colnames(CPMs_treatment)) %>%
  select(AUDPC, `RNA seq data name`)

AUDPC_annotation_vec <- AUDPC_annotation_df$AUDPC
names(AUDPC_annotation_vec) <- AUDPC_annotation_df$`RNA seq data name`

AUDPC_anno <- HeatmapAnnotation(
  df = data.frame("AUDPC" = AUDPC_annotation_vec[colnames(CPMs_treatment)]),
  col = list("AUDPC" = circlize::colorRamp2(c(0, 15), c("white", "red"))),
  show_annotation_name = FALSE
)

dend_out <- as.dendrogram(hclust(dist(t(scaled_DEGs[, colnames(CPMs_treatment)]))))
dend_sorted <- dendsort(dend_out)

h2 <- Heatmap(scaled_DEGs[, colnames(CPMs_treatment)],
              name = "treatment",
              show_row_names = FALSE,
              show_column_names = FALSE,
              show_row_dend = FALSE,
              cluster_columns = dend_sorted,
              top_annotation = AUDPC_anno,
              heatmap_legend_param = gene_expression_lgd_list,
              col = gene_expression_col_fun,
              use_raster = FALSE)

combined_heatmap_1 <- h1 + h2

png("figures/supplements/4_combined_heatmap_treatment_v_control.png",
    width = 7, height = 5, units = "in", res = 600,
    pointsize = 11)
draw(combined_heatmap_1)
dev.off()


# Box plots fn ====

single_gene_box_plot <- function(gene_id,
                                 new_title = NULL) {

  reduced_df <- data.frame(
    expr = c(t(scaled_and_truncated_CPMs[gene_id,
                                         phenotype_data_all$`RNA seq data name`])),
    condition = c(t(phenotype_data_all[, "Condition"]))
  )

  if (is.null(new_title)) {
    new_title <- gene_id
  }

  output <- ggplot(reduced_df, aes(x = condition, y = expr)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(height = 0, width = 0.1) +
    labs(title = paste0(new_title,
                        " ~ Adjusted p value: ",
                        formatC(adjusted_p_vals[gene_id],
                                digits = 2,
                                format = "e")))

  return(output)
}


# GO term overrepresentation ====

up_enricher <- enricher(
  (volcano_data %>% filter(diffexpressed == "UP") %>% select(id))[[1]],
  TERM2GENE = full_GO_annotation
)

up_GO_names_df <- GOfuncR::get_names(up_enricher@result$ID)

# check they are the same order of IDs
all(up_GO_names_df$go_id == up_enricher@result$ID)
up_enricher@result$Description <- up_GO_names_df$go_name

write.csv(up_enricher@result %>% filter(qvalue < 0.05),
          file = "outputs/treatment_v_control/up_data.csv")

# make a plot of interesting enriched GO terms

interesting_up_GO_terms <- c(
  "GO:0004364",
  "GO:0009873",
  "GO:0004568",
  "GO:0016998",
  "GO:0004674"
)

pretty_GO_up_plot <- dotplot(
  up_enricher,
  showCategory = up_enricher@result[interesting_up_GO_terms, "Description"],
  x = "GeneRatio",
  color = "qvalue"
) +
  theme(axis.text.y = element_text(size = 10),
        aspect.ratio = 1.5) +
  scale_x_continuous(limits = c(0.005, 0.025))

ggsave("figures/supplements/5_pretty_GO_up_treatment_v_control.svg",
       pretty_GO_up_plot,
       width = 1600,
       height = 1200,
       units = "px")

# Save terms for down-regulated genes ====

down_enricher <- enricher(
  (volcano_data %>% filter(diffexpressed == "DOWN") %>% select(id))[[1]],
  TERM2GENE = full_GO_annotation
)

down_GO_names_df <- GOfuncR::get_names(down_enricher@result$ID)
down_enricher@result$Description <- down_GO_names_df$go_name

write.csv(down_enricher@result %>% filter(qvalue < 0.05),
          file = "outputs/treatment_v_control/down_data.csv")

###########################################################
#  Step 2:  Repeat this analysis for high AUC and low AUC genes

# Find high v low AUDPC samples ====

phenotype_data_treatment <- phenotype_data_all %>%
  filter(Condition == "Treatment")

AUDPC_quantiles <- quantile(phenotype_data_treatment$AUDPC, c(0, 1/4, 3/4, 1))

low_AUDPC_samples <- phenotype_data_treatment %>%
  filter(AUDPC <= AUDPC_quantiles[2])

high_AUDPC_samples <- phenotype_data_treatment %>%
  filter(AUDPC >= AUDPC_quantiles[3])

AUDPC_categories <- sapply(phenotype_data_treatment$`RNA seq data name`, function(sname) {
  if (sname %in% low_AUDPC_samples$`RNA seq data name`) {
    return("Low")
  } else {
    if (sname %in% high_AUDPC_samples$`RNA seq data name`) {
      return("High")
    } else {
      return("Middle")
    }
  }

})
names(AUDPC_categories) <- phenotype_data_treatment$`RNA seq data name`

# Save a histogram of AUDPC ====

svg("figures/supplements/notUsed/audpc_hist.svg",
    width = 6, height = 4)
hist(phenotype_data_treatment$AUDPC, breaks = 20,
     main = "", xlab = 'AUDPC')
abline(v = AUDPC_quantiles[2:3], lty = "dashed")
dev.off()

# Run DESeq2 with gene counts ====

combined_gene_counts_AUDPC <- STAR_gene_counts[
  row.names(filtered_CPMs),
  c(low_AUDPC_samples$`RNA seq data name`,
    high_AUDPC_samples$`RNA seq data name`)
]

colData_df <- data.frame(AUDPC_categories) %>%
  filter(AUDPC_categories != "Middle")
colData_df <- as.data.frame(
  as.factor(colData_df[colnames(combined_gene_counts_AUDPC), ])
)
names(colData_df) <- c("AUDPC_cat")
row.names(colData_df) <- colnames(combined_gene_counts_AUDPC)

dds_file <- "outputs/AUDPC_cat/dds.Rdata"

if (!file.exists(dds_file)) {
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = combined_gene_counts_AUDPC,
    colData = colData_df,
    design = ~ AUDPC_cat
  )
  dds <- DESeq2::DESeq(dds)

  save(dds, file = dds_file) #note that up and down is opposite of what you might think it means
} else {
  load(dds_file)
}

res <- DESeq2::results(dds)

# Volcano plot ====

diff_log_fold_boundary_AUDPC <- 1
p_adj_boundary_AUDPC <- 0.05

# Make a custom volcano plot
volcano_data_AUDPC <- data.frame(id = row.names(res),
                                 log2FoldChange = -res$log2FoldChange,  #I need the minus because the treatment and control are swapped
                                 p_adj = res$padj)

volcano_data_AUDPC$diffexpressed <- "NO"
volcano_data_AUDPC$diffexpressed[volcano_data_AUDPC$log2FoldChange > diff_log_fold_boundary_AUDPC &
                                   volcano_data_AUDPC$p_adj < p_adj_boundary_AUDPC] <- "UP"
volcano_data_AUDPC$diffexpressed[volcano_data_AUDPC$log2FoldChange < -diff_log_fold_boundary_AUDPC &
                                   volcano_data_AUDPC$p_adj < p_adj_boundary_AUDPC] <- "DOWN"


write.csv(
  volcano_data_AUDPC,
  "outputs/AUDPC_cat/AUDPC_DEGs.csv",
  row.names = FALSE
)

list_total_DEs_AUDPC <- volcano_data_AUDPC$id[
  volcano_data_AUDPC$diffexpressed == "UP" | volcano_data_AUDPC$diffexpressed == "DOWN"
]

print(paste0("Number of up-regulated genes ",
             "(log2FoldChange > ",
             diff_log_fold_boundary_AUDPC,
             " and p_adj < ",
             p_adj_boundary_AUDPC,
             "): ",
             sum(volcano_data_AUDPC$diffexpressed == "UP")))

print(paste0("Number of down-regulated genes ",
             "(log2FoldChange < ",
             -diff_log_fold_boundary_AUDPC,
             " and p_adj < ",
             p_adj_boundary_AUDPC,
             "): ",
             sum(volcano_data_AUDPC$diffexpressed == "DOWN")))

# plot adding up all layers we have seen so far
volcano_plot_AUDPC <- ggplot(
  data = volcano_data_AUDPC,
  aes(x = log2FoldChange,
      y = -log10(p_adj),
      col = diffexpressed,
      text = id)
) +
  geom_point(size = 0.5) +
  scale_color_manual(values = c("red", "black", "blue")) +
  geom_vline(xintercept = c(-diff_log_fold_boundary_AUDPC,
                            diff_log_fold_boundary_AUDPC),
             col = "red") +
  geom_hline(yintercept = -log10(p_adj_boundary_AUDPC), col = "red") +
  theme_classic() +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank()) +
  guides(col = "none")

x_range_AUDPC <- ggplot_build(volcano_plot_AUDPC)$layout$panel_params[[1]]$x.range

density_plot_AUDPC <- ggplot(data = volcano_data_AUDPC %>% filter(!(diffexpressed == "NO")),
                             aes(x = log2FoldChange)) +
  geom_histogram(colour = "black", fill = "darkgrey",
                 binwidth = 0.1) +
  geom_vline(xintercept = c(-diff_log_fold_boundary_AUDPC,
                            diff_log_fold_boundary_AUDPC),
             linetype = 2) +
  scale_x_continuous(limits = x_range_AUDPC, expand = c(0, 0)) +
  scale_y_sqrt() +
  xlab("Fold change (log2 transformed)") +
  theme_minimal()

svg("figures/fig1/1_volcano_plot_AUDPC.svg", width = 7,
    height = 5, pointsize = 12)
cowplot::plot_grid(
  volcano_plot_AUDPC,
  density_plot_AUDPC,
  align = "v",
  ncol = 1,
  rel_heights = c(2,1)
)
dev.off()

single_gene_box_plot_AUDPC <- function(gene_id,
                                       remove_middle = TRUE,
                                       new_title = NULL) {

  reduced_df <- data.frame(
    expr = c(t(scaled_and_truncated_CPMs[gene_id,
                                         phenotype_data_treatment$`RNA seq data name`])),
    condition = factor(AUDPC_categories, levels = c("Low",
                                                    "Middle",
                                                    "High"))
  )

  if (remove_middle) {
    reduced_df <- reduced_df %>% filter(condition != "Middle")
  }

  if (is.null(new_title)) {
    new_title <- gene_id
  }

  output <- ggplot(reduced_df, aes(x = condition, y = expr)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(height = 0, width = 0.1) +
    scale_x_discrete() +
    ylab("Normalised expression")

  return(output)
}

# save an example box plot
eg_plot <- single_gene_box_plot_AUDPC("g10600") +
  scale_x_discrete(labels = c("Bottom 25% AUDPC", "Top 25% AUDPC")) +
  xlab(element_blank()) +
  theme_minimal(base_size = 16)

ggsave("figures/supplements/notUsed/eg_box_plot.svg", eg_plot,
       width = 5, height = 5)


up_enricher_AUDPC <- enricher(
  (volcano_data_AUDPC %>% filter(diffexpressed == "UP") %>% select(id))[[1]],
  TERM2GENE = full_GO_annotation
)
up_GO_names_df_AUDPC <- GOfuncR::get_names(up_enricher_AUDPC@result$ID)
up_enricher_AUDPC@result$Description <- up_GO_names_df_AUDPC$go_name
write.csv(up_enricher_AUDPC@result %>% filter(qvalue < 0.05),
          file = "outputs/AUDPC_cat/up_enriched.csv")

interesting_up_GO_terms_AUDPC <- c(
  "GO:0004364",
  "GO:0004497",
  "GO:0020037",
  "GO:0009873",
  "GO:0005509",
  "GO:0043565",
  "GO:0006568",
  "GO:0140359",
  "GO:0004867",
  "GO:0016829",
  "GO:0010181",
  "GO:0003955",
  "GO:1901505",
  "GO:0009733",
  "GO:0022804"
)

pretty_GO_up_plot_AUDPC <- dotplot(
  up_enricher_AUDPC,
  showCategory = up_enricher_AUDPC@result[interesting_up_GO_terms_AUDPC, "Description"],
  x = "GeneRatio",
  color = "qvalue"
) +
  theme(axis.text.y = element_text(size = 10),
        aspect.ratio = 1.5)+
  scale_x_continuous(limits = c(0.0, 0.06))

ggsave("figures/fig1/2_GO_up_AUDPC.svg", pretty_GO_up_plot_AUDPC,
       width = 2000,
       height = 2000,
       units = "px")

down_enricher_AUDPC <- enricher(
  (volcano_data_AUDPC %>% filter(diffexpressed == "DOWN") %>% select(id))[[1]],
  TERM2GENE = full_GO_annotation
)
down_GO_names_df_AUDPC <- GOfuncR::get_names(down_enricher_AUDPC@result$ID)
down_enricher_AUDPC@result$Description <- down_GO_names_df_AUDPC$go_name
write.csv(down_enricher_AUDPC@result %>% filter(qvalue < 0.05),
          file = "outputs/AUDPC_cat/down_enriched.csv")

interesting_down_GO_terms_AUDPC <- c(
  "GO:0044255",
  "GO:0010333",
  "GO:0016835",
  "GO:0016746",
  "GO:0009611"
)


pretty_GO_down_plot_AUDPC <- dotplot(
  down_enricher_AUDPC,
  showCategory = down_enricher_AUDPC@result[interesting_down_GO_terms_AUDPC, "Description"],
  x = "GeneRatio",
  color = "qvalue"
) +
  theme(axis.text.y = element_text(size = 10),
        aspect.ratio = 1.5) +
  scale_x_continuous(limits = c(0.01, 0.1))

ggsave("figures/fig1/3_GO_down_AUDPC.svg", pretty_GO_down_plot_AUDPC,
       width = 1600,
       height = 1600,
       units = "px")

# Get genes related to GO terms mentioned above ====


# NA values in description will mess up the filtering
up_enricher_res_no_NA <- up_enricher_AUDPC@result %>% remove_missing()

genes_related_to_all_GO <- sapply(
  up_enricher_AUDPC@result[interesting_up_GO_terms_AUDPC, "Description"],
  function(GO_desc) {
    strsplit(up_enricher_res_no_NA[up_enricher_res_no_NA$Description == GO_desc,
                                   "geneID"],
             split = "/"
    )
  }
)

down_enricher_res_no_NA <- down_enricher_AUDPC@result %>% remove_missing()

genes_related_to_all_GO <- c(
  genes_related_to_all_GO,
  sapply(
    down_enricher_AUDPC@result[interesting_down_GO_terms_AUDPC, "Description"],
    function(GO_desc) {
      strsplit(down_enricher_res_no_NA[down_enricher_res_no_NA$Description == GO_desc,
                                       "geneID"],
               split = "/")
    }
  )
)


# Mean correlations between up and down GO terms ====

# for every pair of terms, get the average correlation between the genes
# contained in them

data_for_corrs <- log10(filtered_CPMs[
  unlist(genes_related_to_all_GO, use.names = FALSE),
  c(low_AUDPC_samples$`RNA seq data name`,
    high_AUDPC_samples$`RNA seq data name`)
] + 1)

get_cor_mat <- function(mat_1, mat_2, method_in) {
  apply(mat_1, 1, function(row_1) {
    apply(mat_2, 1, function(row_2) {
      cor(row_1, row_2, method = method_in)
    })
  })
}

cor_go_mat <- matrix(nrow = length(genes_related_to_all_GO),
                     ncol = length(genes_related_to_all_GO))
colnames(cor_go_mat) <- names(genes_related_to_all_GO)
rownames(cor_go_mat) <- names(genes_related_to_all_GO)

for (term_i in names(genes_related_to_all_GO)) {
  for (term_j in names(genes_related_to_all_GO)) {
    terms_cor_mat <- get_cor_mat(
      data_for_corrs[genes_related_to_all_GO[[term_i]], ],
      data_for_corrs[genes_related_to_all_GO[[term_j]], ],
      method_in = "spearman"
    )

    cor_go_mat[term_i, term_j] <- mean(terms_cor_mat)
  }
}

# # TESTING
# get_cor_mat(
#   data_for_corrs[genes_related_to_all_GO[[names(genes_related_to_all_GO)[1]]], ],
#   data_for_corrs[genes_related_to_all_GO[[names(genes_related_to_all_GO)[2]]], ],
#   method = "pearson"
# )

# Heatmaps of these ====

correlation_GO_mat <- pheatmap(
  cor_go_mat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  breaks = c(-1, 0, 1),
  color = c("blue", "white", "red"),
  display_numbers = TRUE,
  gaps_row = 4,
  gaps_col = 4
)

svg("figures/supplements/6_correlation_GO_heatmap_AUDPC.svg",
    width = 7,
    height = 5)
draw(correlation_GO_mat)
dev.off()

# heatmap of gene expression of two groups ====

heatmap_two_GO_terms <- function(
    desc_1, # first GO description
    desc_2, # second GO description
    # option to plot all genes (control and sample) or just high / low AUDPC
    use_all_genes = TRUE,
    GO_term_fontsize = 12
) {
  # get genes related to both terms
  genes_related_to_both_list <-  genes_related_to_all_GO[c(desc_1, desc_2)]

  if (use_all_genes) {
    data_for_two_GO <- scaled_and_truncated_CPMs[
      unlist(genes_related_to_both_list, use.names = FALSE),
    ]
  } else {
    data_for_two_GO <- scaled_and_truncated_CPMs[
      unlist(genes_related_to_both_list, use.names = FALSE),
      c(low_AUDPC_samples$`RNA seq data name`,
        high_AUDPC_samples$`RNA seq data name`)
    ]
  }

  # this vector labels the names of GO terms by genes associated with them
  output_vector <- setNames(rep(names(genes_related_to_both_list),
                                times = sapply(genes_related_to_both_list, length)),
                            unlist(genes_related_to_both_list))

  # make a basic heatmap once to get the order of the clusters
  ht <- Heatmap(as.matrix(data_for_two_GO),
                row_split = output_vector)

  # Draw the heatmap to access the ordering
  # use a NULL device so it doesn't show
  pdf(NULL)
  ht <- draw(ht)
  dev.off()

  # Get the order of the row split after clustering
  split_order <- unique(output_vector[unlist(row_order(ht))])

  # wrap the long GO terms to make them readable
  wrapped_groups <- sapply(split_order, function(x) {
    paste(strwrap(x, width = 25), collapse = "\n")
  })

  # draw the heatmap with all the annotations as per usual
  two_term_heatmap <- Heatmap(
    as.matrix(data_for_two_GO),
    row_split = output_vector,
    cluster_columns = TRUE,
    col = gene_expression_col_fun,
    heatmap_legend_param = gene_expression_lgd_list,
    show_row_names = FALSE,
    show_column_names = FALSE,
    use_raster = FALSE,
    row_title_gp = gpar(fontsize = GO_term_fontsize),
    row_title = wrapped_groups
  )

  return(two_term_heatmap)
}

csr_gta_heatmap <- heatmap_two_GO_terms(
  "cell surface receptor signaling pathway",
  "glutathione transferase activity",
  use_all_genes = FALSE
)

svg("figures/supplements/notUsed/csr_gta_heatmap.svg",
    width = 7,
    height = 5)
draw(csr_gta_heatmap)
dev.off()

#########################################################
# Step 3: look at overlaps of gene lists

DEG_treatment_v_control=read.csv("outputs/treatment_v_control/treatment_v_control_DEGs.csv", header=T)
DEG_AUDPC_cat=read.csv("outputs/AUDPC_cat/AUDPC_DEGs.csv", header=T)

up_tvc=DEG_treatment_v_control[which(DEG_treatment_v_control$diffexpressed=="UP"),]
down_tvc=DEG_treatment_v_control[which(DEG_treatment_v_control$diffexpressed=="DOWN"),]
up_audpc=DEG_AUDPC_cat[which(DEG_AUDPC_cat$diffexpressed=="UP"),]
down_audpc=DEG_AUDPC_cat[which(DEG_AUDPC_cat$diffexpressed=="DOWN"),]

#shared
print("up tvc vs up audpc")
print(length(which(up_tvc$id %in% up_audpc$id)))
print("down tvc vs down audpc")
print(length(which(down_tvc$id %in% down_audpc$id)))

print("up tvc vs down audpc")
print(length(which(up_tvc$id %in% down_audpc$id)))
print("down tvc vs up audpc")
print(length(which(down_tvc$id %in% up_audpc$id)))

#print genes that are up in treatment but anti-correlated with AUDPC
gs=up_tvc$id[which(up_tvc$id %in% down_audpc$id)]
convert_AA_seqs_to_strs(extract_AA_seqs(gs))
#These two genes are:
#     endo-1,4-beta-xylanase 1-like:  XP_044983946.1 -- linked to defense response!
#     cytochrome b561 and DOMON domain-containing protein At3g25290-like:  XP_044946921.1 -- also associated with stress


#total counts
dim(up_tvc)
dim(down_tvc)
dim(up_audpc)
dim(down_audpc)

#extract the genes that are upregulated in treatment plants,
#but downregulated in high AUDPC plants and see what their GO terms are
ids_both=up_tvc$id[which(up_tvc$id %in% up_audpc$id)]
enricher_both <- enricher(
  ids_both,
  TERM2GENE = full_GO_annotation
)
GO_names_both <- GOfuncR::get_names(enricher_both@result$ID)
enricher_both@result$Description <- GO_names_both$go_name
write.csv(enricher_both@result %>% filter(qvalue < 0.05),
          file = "outputs/AUDPC_cat/enriched_both.csv")

interesting_GO_terms_both <- c(
  "GO:0004364",
  "GO:0016765",
  "GO:0006790",
  "GO:0008194",
  "GO:0006568",
  "GO:0009873",
  "GO:0004497",
  "GO:0043565",
  "GO:0043436",
  "GO:0046906",
  "GO:0016829",
  "GO:0016829",
  "GO:0016829",
  "GO:0016829",
  "GO:0004568"
)

pretty_GO_up_plot_both <- dotplot(
  enricher_both,
  showCategory = enricher_both@result[interesting_GO_terms_both, "Description"],
  x = "GeneRatio",
  color = "qvalue"
) +
  theme(axis.text.y = element_text(size = 10),
        aspect.ratio = 1.5)+
  scale_x_continuous(limits = c(0.00, 0.07))

ggsave("figures/fig1/4_GO_up_treatment_up_AUDPC.svg",
       pretty_GO_up_plot_both,
       width = 2000,
       height = 2000,
       units = "px")

############################################################
# Step 4 Compare physiological traits, among singleton treatment
diseaseData=read.csv("data/data_phenotype_chemotype_ML_Apr_2025_np.csv", header=T)
#grab RNA-seq data
normCPM=read.csv("outputs/data_tables/z_scored_log_CPMs.csv")

##############
#identify singletons
#make sure plant has lesion and is represented in the RNA-seq dataset
ids_lesions_and_seq=which(as.numeric(diseaseData$Severity...20.DPI)>0 & diseaseData$RNA.library.ID %in% colnames(normCPM))


#how many of these are from the same plant? 38
length(grep("_", diseaseData$RNA.library.ID[ids_lesions_and_seq]))

#first, let's focus on the plants where there is only 1 sample
ids_simple=ids_lesions_and_seq[grep("_", diseaseData$RNA.library.ID[ids_lesions_and_seq], invert=T)]
diseaseData$RNA.library.ID[ids_simple]

diseaseData_filtered=diseaseData[ids_simple,c("Severity...7.DPI", "Severity...11.DPI", "Severity...15.DPI", "Severity...20.DPI", "AUDPC", "Dry.weight..mg.", "X3.15DON.per.mg..ug.", "X3.15DON.per.head..ug.", "Total.DON.per.mg..ug.", "Total.DON.per.head..ug.")]
diseaseData_filtered=apply(diseaseData_filtered, c(1,2), function(i){as.numeric(i)})
rownames(diseaseData_filtered)=diseaseData[ids_simple, "RNA.library.ID"]
diseaseData_filtered=data.frame(diseaseData_filtered)

###Add fungal prop data
species=read.table("data/output.summary_entry_species.tsv", row.names = 1)
diseaseData_filtered$fungalProp=as.numeric(species[rownames(diseaseData_filtered), 2])

##Add fungal data to full dataset
diseaseData_hasRNAseq=diseaseData[which(nchar(diseaseData[, "RNA.library.ID"])>0 &
                                        nchar(diseaseData[, "RNA.library.ID"])<10),]
rownames(diseaseData_hasRNAseq)=diseaseData_hasRNAseq$RNA.library.ID
diseaseData_hasRNAseq$fungalProp=as.numeric(species[rownames(diseaseData_hasRNAseq), 2])
write.csv(diseaseData_hasRNAseq, file="outputs/diseaseTable_withFungi.csv", quote=F)


oldNames=colnames(diseaseData_filtered)
newNames=c("DPI day 7", "DPI day 11", "DPI day 15", "DPI day 20",
           "AUDPC", "Dry weight (mg)", "15 DON ug/mg", "15 DON ug/head", "Total DON ug/mg", "Total DON ug/head", "% fungal RNA")
colnames(diseaseData_filtered)=newNames
correlationMat=apply(diseaseData_filtered, 2, function(i){
  apply(diseaseData_filtered, 2, function(j){
    cor(i, j, method="spearman")
  })
})

correlation_mat <- pheatmap(
  correlationMat,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  breaks = c(-1, 0, 1),
  color = c("blue", "white", "red"),
  display_numbers = TRUE,
  gaps_row = c(5,6,10),
  gaps_col = c(5,6,10)
)

svg("figures/supplements/7_Spearman_correlation_heatmap_traits.svg",
    width = 7,
    height = 5)
draw(correlation_mat)
dev.off()

#On the basis of this, we can now choose a few traits to focus on
diseaseData_fewerCols=diseaseData_filtered[,c("DPI day 7", "DPI day 20", "AUDPC", "Dry weight (mg)", "Total DON ug/mg", "% fungal RNA")]

###########################################################
# Step 5: Compare differentially expressed genes with physiological traits

#filteredGenes
normCPM_filtered=normCPM[,rownames(diseaseData_filtered)]
rownames(normCPM_filtered)=normCPM[,1]
normCPM_filtered=normCPM_filtered[which(apply(normCPM_filtered, 1, function(i){sd(i)>0})),]
correlationMat=apply(diseaseData_filtered, 2, function(i){
  apply(normCPM_filtered, 1, function(j){
    cor(i, j, method="spearman")
  })
})
boxplot(correlationMat, las=2)
###now repeat this for four gene sets: up/down regulated genes in the TvC and AUDPC top/bottom sets
dim(up_tvc)
dim(down_tvc)
dim(up_audpc)
dim(down_audpc)

diffExpGenes=list(up_tvc=up_tvc$id, down_tvc=down_tvc$id,
                  up_audpc=up_audpc$id, down_audpc=down_audpc$id)

corr_mat_diffExp=lapply(diffExpGenes, function(i){
       mat=normCPM_filtered[i,]
       apply(mat, 1, function(i){
         apply(diseaseData_fewerCols, 2, function(j){
           cor(i,j, method="spearman")
         })
       })
})

#turn this into a tidy table for ggplot

temp=lapply(names(corr_mat_diffExp), function(i){
  temp=lapply(rownames(corr_mat_diffExp[[i]]), function(j){
    cbind(rep(i, dim(corr_mat_diffExp[[i]])[2]),
          rep(j, dim(corr_mat_diffExp[[i]])[2]),
          corr_mat_diffExp[[i]][j,])
  })
  do.call(rbind, temp)
})
tidy_spearmans=do.call(rbind, temp)
colnames(tidy_spearmans)=c("genes", "trait", "value")
tidy_spearmans=data.frame(tidy_spearmans)
tidy_spearmans$genes=factor(tidy_spearmans$genes, labels=c("Down in high AUDPC", "Down in treatment", "Up in high AUDPC", "Up in treatment"))
tidy_spearmans$trait=factor(tidy_spearmans$trait, levels=c("% fungal RNA",
                                                              "Total DON ug/mg",
                                                              "AUDPC",
                                                              "DPI day 7",
                                                              "DPI day 20",
                                                              "Dry weight (mg)"))
tidy_spearmans$value=as.numeric(tidy_spearmans$value)

ggplot(data=tidy_spearmans, aes(fill=genes, y=value, x=trait))+geom_abline(slope=0, intercept=0)+
  geom_boxplot()+
  theme_minimal()+
  xlab("Trait")+ylab("Spearman's correlation")+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  scale_fill_manual(values=c("indianred1",
                             "orchid2",
                             "steelblue3",
                             "darkgoldenrod2"))+ylim(-1, 1)

ggsave(filename = "figures/fig1/5_correlation_of_genes_to_traits.svg",
       width=1800, height=2000, unit="px")

