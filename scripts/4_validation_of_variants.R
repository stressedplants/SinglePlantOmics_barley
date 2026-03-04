##############################################
#  Description: the aim is to try to validate the predictive power of the QTLs using
#               the testing set
##############################################

#################
# Step 1: grab all the plants that were treated AND that have two heads sequenced of the same plant
ids_complex=ids_lesions_and_seq[grep("_", diseaseData$RNA.library.ID[ids_lesions_and_seq], invert=F)]
diseaseData$RNA.library.ID[ids_complex]

#remove samples where only one of the pair had a high quality sequence
freq=table(unlist(strsplit(diseaseData$RNA.library.ID[ids_complex], "_")))
rm_singletons=c( paste(names(freq[which(freq==1)]), "_1", sep=""), paste(names(freq[which(freq==1)]), "_2", sep=""))

ids_complex=ids_complex[which(!diseaseData$RNA.library.ID[ids_complex] %in% rm_singletons)]

diseaseData_complex=diseaseData[ids_complex,c("Severity...7.DPI", "Severity...11.DPI", "Severity...15.DPI", "Severity...20.DPI", "AUDPC", "Dry.weight..mg.", "X3.15DON.per.mg..ug.", "X3.15DON.per.head..ug.", "Total.DON.per.mg..ug.", "Total.DON.per.head..ug.")]
rownames(diseaseData_complex)=diseaseData$RNA.library.ID[ids_complex]

###Add fungal prop data
species=read.table("data/output.summary_entry_species.tsv", row.names = 1)
diseaseData_complex$fungalProp=as.numeric(species[rownames(diseaseData_complex), 2])

oldNames=colnames(diseaseData_complex)
newNames=c("DPI day 7", "DPI day 11", "DPI day 15", "DPI day 20",
           "AUDPC", "Dry weight (mg)", "15 DON ug/mg", "15 DON ug/head", "Total DON ug/mg", "Total DON ug/head", "% fungal RNA")
colnames(diseaseData_complex)=newNames




################
# Step 2: predict the genotype of each plant at the loci of interest

loci_of_interest=unique(signSNPs_exact$snp[which(signSNPs_exact$trait!="Dry weight (mg)")])
#loci_of_interest=unique(signSNPs_exact[which(signSNPs_exact$pValue<0.001), "snp"])[[1]]
chr_pos_interest=sapply(loci_of_interest, function(i){
    temp=strsplit(i, "_")
    c(temp[[1]][1], temp[[1]][2])
})
chr_pos_interest=data.frame(t(chr_pos_interest))
colnames(chr_pos_interest)=c("chr", "pos")

ids=apply(chr_pos_interest, 1, function(i){
    which(vcf_non_missing_in@fix[,"CHROM"]==i["chr"] &
    as.numeric(vcf_non_missing_in@fix[,"POS"])==as.numeric(i["pos"]))
})

genotype_mat=vcf_non_missing_in@gt[ids,rownames(diseaseData_complex)]

genotype_mat_num=apply(genotype_mat, c(1,2), function(i){
  if(i=="0|0"){0}else{
    if(i=="1|1"){1}else{
      0.5
    }
  }
})

#combine samples
odds=genotype_mat_num[,seq(1, length(colnames(genotype_mat_num)), 2)]
evens=genotype_mat_num[,seq(2, length(colnames(genotype_mat_num)), 2)]

####Strategy for dealing with discrepancies
#all discrepancies get turned to hetero

genotype_mat_num_adj=sapply(1:length(colnames(odds)), function(i){
  a=odds[,i]
  b=evens[,i]
  temp=a
  temp[which( (a-b)!=0 )]=0.5
  temp
})

colnames(genotype_mat_num_adj)=colnames(odds)
rownames(genotype_mat_num_adj)=names(ids)

#filter for variants where:
#   there are at least 3 pairs of plants that have the minor allele
ids_enough_variation=apply(genotype_mat_num_adj, 1, function(i){
    sort(table(i), decreasing = T)[1]<(length(i)-3)
})

compressed_geno_mat=genotype_mat_num_adj[ids_enough_variation,]
pheatmap(genotype_mat_num_adj)


genotype_mat_num_adj_minor=genotype_mat_num_adj[which(apply(genotype_mat_num_adj, 1, function(i){sd(i)>0})),]

genotype_mat_num_adj_minor=apply(genotype_mat_num_adj_minor, 1, function(i){
  order=sort(table(i), decreasing=T)
  sapply(i, function(j){
    which(names(order)==j)
  })
})
write.csv(compressed_geno_mat, file="outputs/variants/variants_found_in_testSet.csv")
a=pheatmap(compressed_geno_mat)
svg("figures/supplements/13_variants_in_test_set.svg",
    width=5, height=5)
draw(a)
dev.off()

################
# Step 3 Compare values across pairs

odds=diseaseData_complex[seq(1, length(rownames(diseaseData_complex)), 2),]
evens=diseaseData_complex[seq(2, length(rownames(diseaseData_complex)), 2),]

similarity_between_pairs=sapply(c(1:length(colnames(odds))), function(i){
  plot(odds[,i], evens[,i], main=colnames(odds)[i])
  c(cor(as.numeric(odds[,i]), as.numeric(evens[,i]), method="spearman"),
    cor.test(as.numeric(odds[,i]), as.numeric(evens[,i]), method="spearman")$p.value)
})

colnames(similarity_between_pairs)=colnames(odds)

#tidy table
df_similarity=data.frame("Trait"=factor(order_to_be_consistent[-7], levels=order_to_be_consistent[-7]), "Correlation"=similarity_between_pairs[1,order_to_be_consistent[-7]])

ggplot(df_similarity, aes(x=Trait, y=Correlation))+
  geom_bar(stat="identity") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  ylab("Spearman's correlation, replicates")+
  ylim(0, 0.6)

ggsave(file="figures/fig4/0_correlation_between_twins.svg",
       width=4, height=4)

odds_disease=apply(odds, c(1,2), function(i){as.numeric(i)})
evens_disease=apply(evens, c(1,2), function(i){as.numeric(i)})
avg_disease=(odds_disease+evens_disease)/2

############################################################
# Step 4  Look at overall relationship between genotype and traits
#
#pca=prcomp(t(genotype_mat_num_adj))

pca=prcomp(genotype_mat_num_adj_minor, scale.=T)
summary(pca) #PC1=20.7%, PC2=14.7%

svg("figures/supplements/14_pca_AUC_colours.svg",
    width=3.5, height=3.5)
plot(pca$x[,1], pca$x[,2], pch=19, col=inferno(17)[rank(avg_disease[,"AUDPC"])],
     xlab="PC1 (20.7%)", ylab="PC2 (14.7%)")
dev.off()

svg("figures/supplements/14b_pca_DON_colours.svg",
    width=3.5, height=3.5)
plot(pca$x[,1], pca$x[,2], pch=19, col=inferno(17)[rank(avg_disease[,"Total DON ug/mg"])],
     xlab="PC1 (20.7%)", ylab="PC2 (14.7%)")
dev.off()

svg("figures/supplements/14c_pca_fungal_colours.svg",
    width=3.5, height=3.5)
plot(pca$x[,1], pca$x[,2], pch=19, col=inferno(17)[rank(avg_disease[,"% fungal RNA"])],
     xlab="PC1 (20.7%)", ylab="PC2 (14.7%)")
dev.off()

plot(pca$x[,1], avg_disease[,"AUDPC"])

cor_pc1=apply(avg_disease, 2, function(i){
  cor(pca$x[,1], i, method="spearman")
})

cor_pc2=apply(avg_disease, 2, function(i){
  cor(pca$x[,2], i, method="spearman")
})

##TODO:  maybe merge all correlations into one super correlations plot


#tidy for ggplot
df_cor_pc=data.frame("Trait"=factor(c(order_to_be_consistent[-7], order_to_be_consistent[-7]), levels=order_to_be_consistent[-7]),
                     "Correlation"=c(cor_pc1[order_to_be_consistent[-7]],cor_pc2[order_to_be_consistent[-7]]),
                     "PC"=c(rep("PC1", length(order_to_be_consistent[-7])), rep("PC2", length(order_to_be_consistent[-7]))))

ggplot(df_cor_pc, aes(x=Trait, y=Correlation, fill=PC))+
  geom_bar(stat="identity", position = "dodge") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))+
  ylab("Spearman's correlation")+
  ylim(-0.75, 0.75)+
  scale_fill_manual(values=c("orchid3","darkgoldenrod2"))

ggsave("figures/fig4/1_correlation_PC_v_traits.svg",
       width=4, height=3.5)

####Which genes have high PC loadings?
svg("figures/fig4/3_PC_loadings.svg", width=3.5, height=3.5)
plot(pca$rotation[,1], pca$rotation[,2], xlab="Loadings PC1", ylab="Loadings PC2")
#lab=c(names(which.max(pca$rotation[,1])),
#      names(which.min(pca$rotation[,1])),
#      names(which.max(pca$rotation[,2])),
#      names(which.min(pca$rotation[,2])))

#grab top 5 genotypes across each axes
lab=unique(c( names(sort(abs(pca$rotation[,1]), decreasing = T)[1:5]),
       names(sort(abs(pca$rotation[,2]), decreasing = T)[1:5])))
abline(v=0, h=0)
points(pca$rotation[lab,1], pca$rotation[lab,2], pch=19, col="orchid3")

print(sort(pca$rotation[lab,1]))

dev.off()

############################
# Step 5: show how genes with extreme loadings in PCA correlate with genotype (look at effect size)
handpicked=names(sort(pca$rotation[lab,1])[c(1:2, (length(lab)-1):length(lab))])

tidy_validation=lapply(handpicked, function(i_nm){
  i=genotype_mat_num_adj[i_nm,]
  allele_column=i
  #make tidy table: allele, trait, value
  #take average across odds and evens

  temp1=lapply(colnames(avg_disease), function(j){
    a=cbind("allele"=allele_column, "trait"=rep(j, length(allele_column)))
    a=cbind(a, "value"=odds_disease[,j])
    a=cbind(a, "rep"=1)
    a=cbind(a, "scaled_value"=(avg_disease[,j]-min(avg_disease[,j]))/(max(avg_disease[,j])-min(avg_disease[,j])))
  })
  temp2=lapply(colnames(avg_disease), function(j){
    a=cbind("allele"=allele_column, "trait"=rep(j, length(allele_column)))
    a=cbind(a, "value"=evens_disease[,j])
    a=cbind(a, "rep"=2)
    a=cbind(a, "scaled_value"=(avg_disease[,j]-min(avg_disease[,j]))/(max(avg_disease[,j])-min(avg_disease[,j])))
  })
  temp=rbind(temp1, temp2)
  temp=data.frame(do.call(rbind, temp))
  print(dim(temp))
  temp$allele=factor(temp$allele, levels=names(sort(table(i), decreasing=T)),
                     labels=c("major", "minor"))
  #temp$allele=factor(temp$allele, levels=names(table(i)),
  #                   labels=c("allele 1", "allele 2"))
  temp$trait=factor(temp$trait)
  temp$value=as.numeric(temp$value)
  temp$scaled_value=as.numeric(temp$scaled_value)

  #ggplot(temp, aes(x=trait, y=scaled_value, fill=allele))+geom_boxplot(outlier.shape=NA)+
  #  geom_point(position=position_jitterdodge())+
  #  theme_minimal()+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
  cbind("variant"=rep(i_nm, length(temp[,1])), temp)

})

tidy_validation=as.data.frame(do.call(rbind, tidy_validation))

tidy_validation$variant=factor(tidy_validation$variant)
tidy_validation$allele=factor(tidy_validation$allele)
tidy_validation$trait=factor(tidy_validation$trait)
tidy_validation$value=as.numeric(tidy_validation$value)
tidy_validation$scaled_value=as.numeric(tidy_validation$scaled_value)


trait="% fungal RNA"
tidy_validation$doubleGroup=paste(tidy_validation$rep, tidy_validation$allele)
ggplot(tidy_validation[which(tidy_validation$trait==trait),], aes(x=variant, y=log(1+value), fill=doubleGroup))+geom_boxplot(outlier.shape=NA)+
  geom_point(position=position_jitterdodge(jitter.width=0.1))+
  theme_minimal()+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave("figures/fig4/4a_fungal_topLoadingsBoxplot.svg", width=4, height=4)



trait="AUDPC"
tidy_validation$doubleGroup=paste(tidy_validation$rep, tidy_validation$allele)
ggplot(tidy_validation[which(tidy_validation$trait==trait),], aes(x=variant, y=value, fill=doubleGroup))+geom_boxplot(outlier.shape=NA)+
  theme_minimal()+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  geom_point(position=position_jitterdodge(jitter.width=0.1))
ggsave("figures/fig4/4b_AUDpC_topLoadingsBoxplot.svg", width=4, height=4)


trait="Total DON ug/mg"
tidy_validation$doubleGroup=paste(tidy_validation$rep, tidy_validation$allele)
ggplot(tidy_validation[which(tidy_validation$trait==trait),], aes(x=variant, y=value, fill=doubleGroup))+geom_boxplot(outlier.shape=NA)+
  geom_point(position=position_jitterdodge(jitter.width=0.1))+
  theme_minimal()+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
ggsave("figures/fig4/4c_DON_topLoadingsBoxplot.svg", width=4, height=4)





