###################################
# Description: here we develop a pseudotime and look at how genes change over the pseudotime
###################################
library(magick)

################
# Step 1: Make a pseudotime for up- and down- genes (treatment vs control) and check consistency

makePseudotimeCollection <- function(normExp, k=20, seed=123){
  set.seed(seed)
  #randomly split genes into k groups
  shuffledGenes=sample(rownames(normExp))
  category=rep(1:k, round(length(shuffledGenes)/k)+1)[1:length(shuffledGenes)]

  #for each group 1:k, take the sum of the expression values and calculate the order
  sapply(1:k, function(i){
    rank(colSums(normExp[shuffledGenes[which(category==i)],]))
  })

}

upGenes=normCPM_filtered[diffExpGenes$up_tvc,]
downGenes=normCPM_filtered[diffExpGenes$down_tvc,]
downGenes=downGenes[which(!is.na(rowSums(downGenes))),]
combinedSameDirection=rbind(upGenes, -downGenes)

#figure out best k for consistency of pseudotime
k_test=sapply(seq(4, 500, 2), function(k){
  pseudotime=makePseudotimeCollection(combinedSameDirection, k=k)
  pseudotime2=makePseudotimeCollection(combinedSameDirection, k=k, seed=321)

  #calculate median rank

  consensus_pseudotime=order(apply(pseudotime, 1, function(j){
    mean(j)
  }))

  consensus_2_pseudotime=order(apply(pseudotime2, 1, function(j){
    mean(j)
  }))

  cor(consensus_pseudotime, consensus_2_pseudotime, method="spearman")
})
pdf("figures/supplements/notUsed/choosingK.pdf")
plot(seq(4, 500, 2), k_test, xlab="k", ylab="Spearman's correlation with two random seeds")
dev.off()
#Actually k doesn't really matter, but results do vary, so best to take a consensus of the consensus

#make a consensus pseudotime

consensus_up_pseudotime=makePseudotimeCollection(upGenes, k=300)

medians_up=apply(consensus_up_pseudotime, 1, function(i){ median(i)})
pseudotime_up=rank(medians_up)
pseudotime_up_consistency=pheatmap(consensus_up_pseudotime[order(pseudotime_up),], cluster_rows=F)
svg("figures/supplements/8_consistency_up_pseudotime.svg",
    width = 7,
    height = 5)
draw(pseudotime_up_consistency)
dev.off()


consensus_down_pseudotime=makePseudotimeCollection(downGenes, k=300)

medians_down=apply(consensus_down_pseudotime, 1, function(i){ median(i)})
pseudotime_down=rank(medians_down)
pseudotime_down_consistency=pheatmap(consensus_down_pseudotime[order(pseudotime_down),], cluster_rows=F)
svg("figures/supplements/9_consistency_down_pseudotime.svg",
    width = 7,
    height = 5)
draw(pseudotime_down_consistency)
dev.off()


###########################
# Step 2: Look at gene expression over pseudotime


annot_samples=data.frame(diseaseData_fewerCols[,c("% fungal RNA", "AUDPC", "Total DON ug/mg")])
colnames(annot_samples)=c("percent fungi", "AUDPC", "Total DON ug per mg")
#####scale expression from 0 to 1
downGenesScaled=apply(downGenes, 1, function(i){
  (i-min(i))/(max(i)-min(i))
})
set.seed(123)
a=pheatmap(t(downGenesScaled)[,order(pseudotime_down)], cluster_cols=F,
         annotation_col = annot_samples[order(pseudotime_down),], cutree_rows = 2,
         show_rownames = F, show_colnames=F, col=gene_expression_col_fun_scaled)

svg("figures/fig2/0_pseudotime_down_genes.svg",
    width = 7,
    height = 5)
set.seed(123)
draw(a)
dev.off()

upGenesScaled=apply(upGenes, 1, function(i){
  (i-min(i))/(max(i)-min(i))
})
set.seed(123)
a=pheatmap(t(upGenesScaled)[,order(pseudotime_up)], cluster_cols=F,
           annotation_col = annot_samples[order(pseudotime_up),], cutree_rows=8,
           show_rownames = F, show_colnames = F, col=gene_expression_col_fun_scaled)
a=draw(a)
clusts_upGenes_by_id=row_order(a)
clusts_upGenes_by_name=lapply(clusts_upGenes_by_id, function(i){
  rownames(t(upGenesScaled)[,order(pseudotime_up)])[i]
})


svg("figures/fig2/1_pseudotime_up_genes.svg",
    width = 7,
    height = 5)
set.seed(123)
draw(a)
dev.off()

#####################################
# Step 3: Look at GO terms within some of the larger clusters

allGO=lapply(c(1:8), function(cl){
  clust_enricher <- enricher(
    clusts_upGenes_by_name[[cl]],
    TERM2GENE = full_GO_annotation
  )

  write.csv( clusts_upGenes_by_name[[cl]],
            file = paste("outputs/clusts_up_pseudotime/genes_by_clusts/clust_",cl, "_gene_names.csv", sep=""))


  GO_names_df <- GOfuncR::get_names(clust_enricher@result$ID)
  clust_enricher@result$Description <- GO_names_df$go_name
  write.csv(clust_enricher@result %>% filter(qvalue < 0.05),
            file = paste("outputs/clusts_up_pseudotime/clust_",cl, "_enriched.csv", sep=""))

  clust_enricher@result
})

####Now, let's grab the significant GO terms from clusters 1, 7, 8
# Let's track their q-scores over the three clusters
GOs_up=unique(c( (allGO[[1]] %>% filter(qvalue < 0.05))[,1],
              (allGO[[7]] %>% filter(qvalue < 0.05))[,1],
              (allGO[[8]] %>% filter(qvalue < 0.05))[,1]))

GOs_up_descr_lookup=rbind(rbind(allGO[[1]], allGO[[7]]), allGO[[8]])
GOs_up_descr=sapply(GOs_up, function(i){
  GOs_up_descr_lookup[which(GOs_up_descr_lookup[,1]==i)[1], "Description"]
})
GOs_up_descr_lookup=GOs_up_descr_lookup[which(GOs_up_descr_lookup[,1] %in% GOs_up),]
#get clusters of GO terms that are essentially equivalent
up_GO_annotation=full_GO_annotation[which(full_GO_annotation[,2] %in% up_tvc[,1]),]
overlappingGOMat=sapply(GOs_up_descr_lookup[,1], function(i){
  i_genes=up_GO_annotation[which(up_GO_annotation[,1]==i),2]
  sapply(GOs_up_descr_lookup[,1], function(j){
    j_genes=up_GO_annotation[which(up_GO_annotation[,1]==j),2]
    length(which(i_genes %in% j_genes))/length(j_genes)
  })
})

###We need to decide which GO terms to include in our GO term plot.  Find % overlap of GO terms within this gene list and pick one term per cluster
a=pheatmap(overlappingGOMat, cutree_cols = 30, show_rownames = F, show_colnames = F)
a=draw(a)
clusts_GOterms=column_order(a)
clusts_GOterms_by_name=lapply(clusts_GOterms, function(i){
  temp=colnames(overlappingGOMat)[i]
  GOs_up_descr_lookup[which(GOs_up_descr_lookup[,1] %in% temp),c("ID", "Description")]
})

svg("figures/supplements/10_clusterGOterms_to_select_representative_set.svg",
    width = 7,
    height = 5)
set.seed(123)
draw(a)
dev.off()


#from here, I picked 1 GO term per cluster
mainGOs=read.csv("outputs/clusts_up_pseudotime/GOcategories_inCl1_7_8.csv")

####Make a table of GO term G-values so we can track GO terms over the three clusters
GO_qvalues=sapply(GOs_up, function(go){
    sapply(c(1,7,8), function(i){
      if(go %in% allGO[[i]][,1]){
        -log10(allGO[[i]][which(allGO[[i]][,1]==go),"qvalue"])
      }else{0}
    })
})
rownames(GO_qvalues)=c("late", "early", "medium")
colnames(GO_qvalues)=GOs_up_descr
GO_qvalues=GO_qvalues[,which(nchar(colnames(GO_qvalues))>4)]

###Do a full heatmap and then a smaller one for the main text
a=pheatmap(t(GO_qvalues)[,c("early", "medium", "late")], cluster_cols = F,
         col=gene_expression_col_fun_logPvals)

svg("figures/supplements/11_GOterms_over_pseudotime.svg",
    width = 7,
    height = 30)
set.seed(123)
draw(a)
dev.off()

#Smaller one, with a representative from each GO cluster
include=unique(GOs_up_descr_lookup[which(GOs_up_descr_lookup[,1] %in% mainGOs[,1]),2])
a=pheatmap(t(GO_qvalues)[include,c("early", "medium", "late")], cluster_cols = F,
         col=gene_expression_col_fun_logPvals)
svg("figures/fig2/2_GOterms_over_pseudotime_condensed.svg",
    width = 5,
    height = 7)

draw(a)
dev.off()


####Now, do a comparison between the two pseudotimes
cor(pseudotime_down, pseudotime_up, method="spearman")
svg("figures/fig2/3_comparePseudotimes.svg",
    width=3, height=3.2)
plot(pseudotime_down, pseudotime_up, pch=20, col="grey", xlim=c(0,50), ylim=c(0,50), xlab="Pseudotime, down", ylab="Pseudotime, up")
abline(50, -1)
dev.off()

###################################
#Step 4:  Map pseudotime to PCA plot

pca_up=prcomp(t(upGenes))
summary(pca_up)
svg("figures/fig2/5_PCA_up.svg",
    width=5, height=5)
plot(pca_up$x[,1], pca_up$x[,2], col=inferno(50)[rank(pseudotime_up)], pch=19, xlab="PC1 (55.1% variance)", ylab="PC2 (9.1% variance)")

dev.off()

pca_down=prcomp(t(downGenes))
summary(pca_down)
svg("figures/fig2/5_PCA_down.svg",
    width=5, height=5)
plot(pca_down$x[,1], pca_down$x[,2], col=inferno(50)[rank(pseudotime_down)], pch=19, xlab="PC1 (71.3% variance)", ylab="PC2 (5.7% variance)")
dev.off()


############################
# Step 5: Look at correlation between pseudotimes and physiological traits

order_to_be_consistent=c("% fungal RNA",
                         "Total DON ug/mg",
                         "AUDPC",
                         "DPI day 7",
                         "DPI day 20",
                         "Dry weight (mg)", "Other pseudotime")
diseaseData_fewerCols_up=diseaseData_fewerCols
diseaseData_fewerCols_up$'Other pseudotime'=-rank(pseudotime_down)

cor_with_pseudotime_up=apply(diseaseData_fewerCols_up, 2, function(i){
  cor(rank(pseudotime_up), i, method="spearman")
})


barplot(cor_with_pseudotime_up[order_to_be_consistent], las=2, ylim=c(0, 0.85), ylab="Spearman's correlation")

#repeat for down
diseaseData_fewerCols_down=diseaseData_fewerCols
diseaseData_fewerCols_down$'Other pseudotime'=rank(pseudotime_up)

cor_with_pseudotime_down=apply(diseaseData_fewerCols_down, 2, function(i){
  cor(rank(pseudotime_down), i, method="spearman")
})

par(mar=c(10,4,4,2))
barplot(-cor_with_pseudotime_down[order_to_be_consistent], las=2, ylim=c(0, 0.85), ylab="Spearman's correlation")


#make into tidy table for ggplot
temp=rbind(cbind(cor_with_pseudotime_up[order_to_be_consistent], rep("up", length(order_to_be_consistent))),
      cbind(-cor_with_pseudotime_down[order_to_be_consistent], rep("down", length(order_to_be_consistent))))
temp=cbind(rownames(temp), temp)
temp=data.frame(temp)
colnames(temp)=c("Trait", "Correlation", "GeneSet")
temp[,1]=factor(temp[,1], levels= order_to_be_consistent)
temp[,2]=as.numeric(temp[,2])
temp[,3]=factor(temp[,3])

ggplot(temp, aes(x=Trait, y=Correlation, fill=GeneSet))+
  geom_bar(stat="identity", position="dodge") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  ylab("Spearman's correlation to pseudotime")+
  scale_fill_manual(values=c("orchid3","darkgoldenrod2"))

ggsave("figures/fig2/6_correlation_pseudotime_traits.svg",
       width=1300, height=1200, unit="px")

