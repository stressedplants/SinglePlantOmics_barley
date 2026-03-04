############################################
# Description:  Do a GWAS analysis using single plant omics data
############################################

library(statgenGWAS)
library(vcfR)

################
#Step 1: make a gData object, which combines genotypic and phenotypic data into a list

#read in data
vcf_non_missing_in <- read.vcfR(
  "outputs/variants/output_filtered.vcf.gz"
)
#only include variants that are not mapped to chromosomes
include=grep("CM", vcf_non_missing_in@fix[,1])

#map: physical positions of markers on the chromosome
map=vcf_non_missing_in@fix[include,c(1,2)]
colnames(map)=c("chr", "pos")
map=data.frame(map)
map$chr=factor(map$chr)
map$pos=as.numeric(map$pos)

#marker: columns are markers, rows are genotypes --ideally numeric
marker=t(apply(vcf_non_missing_in@gt[include,], c(1,2), function(i){
  if(i=="0|0"){0}else{if(i=="1|1"){1}else{0.5}}
}))
colnames(marker)=paste(map[,1], map[,2], sep = "_")
rownames(map)=colnames(marker)
rownames(marker)=colnames(vcf_non_missing_in@gt[include,])

#filter to only include singleton fusarium plants
marker=marker[rownames(diseaseData_fewerCols),]

#now filter genotypes, so they have more than 10% minor allele in this subset
thresh=0.9
include_marker=which(apply(marker, 2, function(i){
  temp=sort(table(i), decreasing=T)[1]<=(thresh*dim(marker)[1])
}))

map=map[include_marker,]
marker=marker[,include_marker]

#pheno: geno, then traits
pheno=diseaseData_fewerCols
pheno=cbind(genotype=rownames(diseaseData_fewerCols),diseaseData_fewerCols)
pheno$pseudo_up=rank(pseudotime_up)
pheno$pseudo_down=rank(pseudotime_down)

#kinship: relatedness of markers
kinship=kinship(marker, method="IBS")

#bring it together
gD=createGData(geno=marker, map=map, kin=kinship, pheno=pheno)

##TODO save as a supplement
svg("figures/supplements/12_genetic_map.svg",
    width=6, height=4.5)
plot(gD)
dev.off()


####################################
# Step 2: Run GWAS
set.seed(123)
GWAS <- runSingleTraitGwas(gData = gD,
                                traits = colnames(pheno)[-c(1,2,3)], thrType = "fdr")
summary(GWAS)
# TODO save these manhattan plots
svg("figures/fig3/0_manhattan_pseudo_down.svg",
    width=8, height=2)
plot(GWAS, plotType = "manhattan", trait = "pseudo_down")
dev.off()

svg("figures/fig3/0_manhattan_pseudo_up.svg",
    width=8, height=2)
plot(GWAS, plotType = "manhattan", trait = "pseudo_up")
dev.off()

#supplements
svg("figures/fig3/0_manhattan_fungalRNA.svg",
    width=8, height=2)
plot(GWAS, plotType = "manhattan", trait = "% fungal RNA")
dev.off()

svg("figures/fig3/0_manhattan_weight.svg",
    width=8, height=2)
plot(GWAS, plotType = "manhattan", trait = "Dry weight (mg)")
dev.off()
svg("figures/fig3/0_manhattan_AUDPC.svg",
    width=8, height=2)
plot(GWAS, plotType = "manhattan", trait = "AUDPC")
dev.off()
svg("figures/fig3/0_manhattan_DON.svg",
    width=8, height=2)
plot(GWAS, plotType = "manhattan", trait = "Total DON ug/mg")
dev.off()



#######
# Step 3: Look at the significant variants

#TODO save this
signSNPs=GWAS$signSnp$pheno
signSNPs_exact=signSNPs[which(signSNPs$snpStatus=="significant SNP"),]

#grab all DNA surrounding variants
chr=paste("outputs/Synergy_AAC/sequences_flanking_variants_CM02968", 0:6, ".1.RData", sep="")
regions=list()
for(i in chr){
  load(i)
  regions=c(regions, i=sequences_flanking_variants_chr)
}
names(regions)=substring(names(regions), 3)
unlist_regions=unlist(regions)
sapply(unique(signSNPs$trait), function(i){
     temp=signSNPs[which(signSNPs$trait==i),]

     nm=paste(as.character(temp[, "chr"][[1]]), temp[,"pos"][[1]], sep="_")
     print(nm)
     file=paste("outputs/GWAS_sequences/variants_in_trait_", sub("/", "-",i), ".fasta", sep="")

     temp=unlist(lapply(nm, function(n){
       print(n)
       if(n %in% names(unlist_regions)){
         c(paste(">", n), unlist_regions[n])
       }
      else{
        print(n)
         c(paste(">",n), "ATGCT")
       }
     }))

     write.table(temp, file=file, quote=F, row.names = F, col.names = F)

})

####Make compact version of precise matches:
sapply(unique(signSNPs_exact$trait), function(i){
  temp=signSNPs_exact[which(signSNPs_exact$trait==i),]

  nm=paste(as.character(temp[, "chr"][[1]]), temp[,"pos"][[1]], sep="_")
  print(nm)
  file=paste("outputs/GWAS_sequences/exact_variants_in_trait_", sub("/", "-",i), ".fasta", sep="")

  temp=unlist(lapply(nm, function(n){
    print(n)
    if(n %in% names(unlist_regions)){
      c(paste(">", n), unlist_regions[n])
    }
    else{
      print(n)
      c(paste(">",n), "ATGCT")
    }
  }))

  write.table(temp, file=file, quote=F, row.names = F, col.names = F)

})




########
#















##############################Experimental stuff

#filter for being IN significant SNP, not just region
signSNPs=signSNPs[which(signSNPs$snpStatus=="significant SNP"),]

devtools::install_github("PhanstielLab/bedtoolsr")


#what genes do these belong to?
genes_in_variants=apply(signSNPs, 1, function(i){
  a=get_genes_from_location(i["chr"], i["pos"])
  if(length(a)>0){a}else{NA}
})

#signSNPs$gene=genes_in_variants

#genes_in_variants_merged=unique(unlist(genes_in_variants))

##### Which SNPs were found multiple times?
freqSNP=table(signSNPs$snp)
freqSNP=freqSNP[which(freqSNP>1)]

bool_cooccur=sapply(names(freqSNP), function(i){
  sapply(unique(signSNPs$trait), function(j){
    max((signSNPs[which(signSNPs$snp==i),"trait"]==j)+0)
  })
})

################################
# Let's try to use the fasta to get the right annotation

sequence<- treeio::read.fasta(file = "data/Synergy_AAC/Ch6_Synergy_AAC.fasta", type = "NT")



################################
#From this, we see there are several regions to follow up on

#Look at large region that has pseudotimes and % fungal RNA
pseudo_fungal=colnames(bool_cooccur)[which(apply(bool_cooccur, 2, function(i){
  (i["pseudo_down"]+i["pseudo_up"]+i["% fungal RNA"])==3
}))]

pos_pseudo_fungal=signSNPs[which(signSNPs$snp %in% pseudo_fungal), c("chr", "pos")]

chr="CM029686.1"
region=1000
post_start=min(pos_pseudo_fungal$pos[which(pos_pseudo_fungal$chr==chr)])-region
post_stop=max(pos_pseudo_fungal$pos[which(pos_pseudo_fungal$chr==chr)])+region

ids=which(gff_annotation$seqid==chr &
            gff_annotation$start>=post_start &
            gff_annotation$start<=post_stop)

grabRegion=gff_annotation[ids,]

#g25413
convert_AA_seqs_to_strs(extract_AA_seqs("g25413"))
#BLASTp reveals that this is closest to: wall-associated receptor kinase 3-like [Triticum dicoccoides]
#GOs are: "calcium ion binding" and "polysaccharide binding"

#Now, let's get the other marker in this region
chr="CM029681.1"
region=20000 ###worrisome-- big window
post_start=min(pos_pseudo_fungal$pos[which(pos_pseudo_fungal$chr==chr)])-region
post_stop=max(pos_pseudo_fungal$pos[which(pos_pseudo_fungal$chr==chr)])+region

ids=which(gff_annotation$seqid==chr &
            gff_annotation$start>=post_start &
            gff_annotation$start<=post_stop)

grabRegion=gff_annotation[ids,]

#"g6508"
convert_AA_seqs_to_strs(extract_AA_seqs("g6508"))
#blastp reveals it to be a copper transporter 6-like [Hordeum vulgare subsp. vulgare]


####All the DON ones:  they either represent a common feature with pseudo_down or with AUDPC
#DON pseudo first
pseudo_DON=colnames(bool_cooccur)[which(apply(bool_cooccur, 2, function(i){
  (i["pseudo_down"]+i["Total DON ug/mg"])==2
}))]

pos_pseudo_DON=signSNPs[which(signSNPs$snp %in% pseudo_DON), c("chr", "pos")]

chr="CM029684.1"
region=10  #YAY: finally a proper gene match!
post_start=min(pos_pseudo_DON$pos[which(pos_pseudo_DON$chr==chr)])-region
post_stop=max(pos_pseudo_DON$pos[which(pos_pseudo_DON$chr==chr)])+region

ids=which(gff_annotation$seqid==chr &
            gff_annotation$start>=post_start &
            gff_annotation$start<=post_stop)

grabRegion=gff_annotation[ids,]

#g15531
convert_AA_seqs_to_strs(extract_AA_seqs("g15531"))
#BLASTp reveals that this is closest to: cell division cycle protein 48 homolog [Hordeum vulgare subsp. vulgare]
#https://www.sciencedirect.com/science/article/abs/pii/S0168945218309117


DON_AUDPC=colnames(bool_cooccur)[which(apply(bool_cooccur, 2, function(i){
  (i["Total DON ug/mg"]+i["AUDPC"])==2
}))]

pos_DON_AUDPC=signSNPs[which(signSNPs$snp %in% DON_AUDPC), c("chr", "pos")]

chr="CM029686.1"
region=10000
post_start=min(pos_DON_AUDPC$pos[which(pos_DON_AUDPC$chr==chr)])-region
post_stop=max(pos_DON_AUDPC$pos[which(pos_DON_AUDPC$chr==chr)])+region

ids=which(gff_annotation$seqid==chr &
            gff_annotation$start>=post_start &
            gff_annotation$start<=post_stop)

grabRegion=gff_annotation[ids,]

#g25413
convert_AA_seqs_to_strs(extract_AA_seqs("g25413"))
#BLASTp reveals that this is closest to: wall-associated receptor kinase 3-like [Triticum dicoccoides]
#GOs are: "calcium ion binding" and "polysaccharide binding"


######
# Find gene containing variant

######
#
