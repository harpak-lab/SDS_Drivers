# Kasimatis Comparison

#### Set up ####

library(ggplot2)

setwd("/scratch/08312/mjm8356/HumanSperm/KasimatisComp/")
# setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/FINAL/Revision/")
Kasimatis_tab_VU <- read.table("Kasimatis_FileS11_best_blatscore_xy_hit_length_filtered_bv_gwas.tsv",
                               header = TRUE,fill = TRUE)
Kasimatis_tab_VU$logP <- -log(Kasimatis_tab_VU$P,base = 10)
Kasimatis_tab_UKB <- read.table("Kasimatis_FileS12_best_blatscore_xy_hit_length_filtered_uk_gwas.tsv",
                                header = TRUE,fill = TRUE)
Kasimatis_tab_UKB$logP <- -log(Kasimatis_tab_UKB$P,base = 10)
FocalSNPsdf <- read.table("FocalSNPs_loc_LRdups.txt",
                          header = TRUE)
FocalSNPsrsID <- read.table("FocalSNPs_loc_LRdups_rsID.txt",
                            header = FALSE)

#### LD sites ####

# To get sites in LD with each other

# Make SNP files and commands

pfile_commandfi <- c()
for(i in 1:nrow(FocalSNPsdf)){
  print(FocalSNPsdf$Gene[i])
  
  SNPs_VU <- Kasimatis_tab_VU$SNP[which(Kasimatis_tab_VU$CHR == FocalSNPsdf$Chr[i])]
  SNPs_UK <- Kasimatis_tab_UKB$SNP[which(Kasimatis_tab_UKB$CHR == FocalSNPsdf$Chr[i])]
  
  SNPs_VU <- c(SNPs_VU,as.character(FocalSNPsrsID[i,]))
  SNPs_UK <- c(SNPs_UK,as.character(FocalSNPsrsID[i,]))
  
  print("Writing SNPs VU")
  write.table(SNPs_VU,paste0(FocalSNPsdf$Gene[i],"_SNPs_VU.txt"),
              quote = FALSE,col.names = FALSE,row.names = FALSE)
  print("Writing SNPs UK")
  write.table(SNPs_UK,paste0(FocalSNPsdf$Gene[i],"_SNPs_UK.txt"),
              quote = FALSE,col.names = FALSE,row.names = FALSE)
  
  pfile_commandfi <- c(pfile_commandfi,
                       paste0("$HOME/plink2 --bfile g1000_eur --extract ",
                              FocalSNPsdf$Gene[i],"_SNPs_VU.txt",
                              " --make-pfile --out ",FocalSNPsdf$Gene[i],"_snps_VU"))
  
  pfile_commandfi <- c(pfile_commandfi,
                       paste0("$HOME/plink2 --bfile g1000_eur --extract ",
                              FocalSNPsdf$Gene[i],"_SNPs_UK.txt",
                              " --make-pfile --out ",FocalSNPsdf$Gene[i],"_snps_UK"))
}

write.table(pfile_commandfi,"pfile_CommandsFile.txt",
            quote = FALSE,col.names = FALSE,row.names = FALSE)

commandfi <- c()
for(i in 1:nrow(FocalSNPsdf)){
  print("Writing commands")
  for(j in 1:3){
    commandfi <- c(commandfi,
                   paste0("$HOME/plink2 --pfile ",FocalSNPsdf$Gene[i],"_snps_VU",
                          " --chr ",FocalSNPsdf$Chr[i],
                          " --ld-snp ",FocalSNPsrsID[[j]][i],
                          # " --ld-snp-list ",FocalSNPsdf$Gene[i],"_SNPs_VU.txt ",
                          " --ld-window-r2 -1 --r2-phased --out ",FocalSNPsdf$Gene[i],"_",FocalSNPsrsID[[j]][i],"_VU"))
    commandfi <- c(commandfi,
                   paste0("$HOME/plink2 --pfile ",FocalSNPsdf$Gene[i],"_snps_UK",
                          " --chr ",FocalSNPsdf$Chr[i],
                          " --ld-snp ",FocalSNPsrsID[[j]][i],
                          # " --ld-snp-list ",FocalSNPsdf$Gene[i],"_SNPs_VU.txt ",
                          " --ld-window-r2 -1 --r2-phased --out ",FocalSNPsdf$Gene[i],"_",FocalSNPsrsID[[j]][i],"_VU"))
  }
}

print("Writing command file")
write.table(commandfi,"LD_CommandsFile.txt",
            quote = FALSE,col.names = FALSE,row.names = FALSE)

# BASH commands
# $HOME/plink2 --pfile g1000_eur --chr 1 --ld-snp rsID --ld-snp-list my_snps.txt --r2 --out ld_results
# cat pfile_CommandsFile.txt | bash
# head -3 LD_CommandsFile.txt | tail - 1 | bash

#### Get sites for liftover
# BioVU

VU_sites <- paste0("chr",Kasimatis_tab_VU$chr_pos,"-",Kasimatis_tab_VU$BP)
UK_sites <- paste0("chr",Kasimatis_tab_UKB$chr_pos,"-",Kasimatis_tab_UKB$BP)

write.table(VU_sites,"Kasimatis_VU_sites.bed",
            col.names = FALSE,row.names = FALSE,quote = FALSE)
write.table(UK_sites,"Kasimatis_UK_sites.bed",
            col.names = FALSE,row.names = FALSE,quote = FALSE)

#### Compare LD sites ####

# BioVU

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/FINAL/Revision/")

Kasimatis_VU_38 <- read.table("Kasimatis_VU_sites_38.bed",
                              header = FALSE)
Kasimatis_VU_38$Site <- sub("-.*","",Kasimatis_VU_38$V1)
Kasimatis_VU_38$Site <- sub("chr","",Kasimatis_VU_38$Site)

Kasimatis_VU_38_failed <- read.table("Kasimatis_VU_sites_38_failed.bed",
                                     header = FALSE)
Kasimatis_VU_38_failed$Site <- sub("-.*","",Kasimatis_VU_38_failed$V1)

Kasimatis_tab_VU$GRCh38 <- NA
Kasimatis_tab_VU$GRCh38[which(!(paste0("chr",Kasimatis_tab_VU$chr_pos) %in% Kasimatis_VU_38_failed$Site))] <- Kasimatis_VU_38$Site

genelist <- c("ANKRD36C","ANKRD36","LAMA2","RUNX1","PTPRM","DCC","DLG2","DPEP2",
              "GRID2","DUS2","CNTNAP2","SVEP1")

outdf <- data.frame(Gene = genelist,
                    quantile = NA)

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/")

for(g in c("ANKRD36C","ANKRD36","LAMA2","RUNX1","PTPRM","DCC","DLG2","DPEP2",
           "GRID2","DUS2","CNTNAP2","SVEP1")){
  print(g)
  LD_UKB <- read.table(paste0(g,"_LD_UKB.vcor"),header = FALSE)
  LD_gnomAD <- read.table(paste0(g,"_LD_gnomAD.txt"),header = TRUE)
  LD_AoU <- read.table(paste0(g,"_LD_HAIL.txt"),header = TRUE)
  
  LD_gnomAD <- LD_gnomAD[which(!is.na(LD_gnomAD$pearson_correlation)),]
  LD_gnomAD <- LD_gnomAD[which(LD_gnomAD$pearson_correlation <= 1),]
  LD_gnomAD <- LD_gnomAD[which(LD_gnomAD$pearson_correlation >= -1),]
  LD_AoU <- LD_AoU[which(!is.na(LD_AoU$pearson_correlation)),]
  LD_AoU <- LD_AoU[which(LD_AoU$pearson_correlation <= 1),]
  LD_AoU <- LD_AoU[which(LD_AoU$pearson_correlation >= -1),]
  LD_UKB <- LD_UKB[which(!is.na(LD_UKB$V7)),]
  
  sharedsites <- intersect(LD_AoU$locus,intersect(LD_gnomAD$locus,paste0("chr",LD_UKB$V6)))
  
  LD_gnomAD <- LD_gnomAD[which(LD_gnomAD$locus %in% sharedsites),]
  LD_AoU <- LD_AoU[which(LD_AoU$locus %in% sharedsites),]
  LD_UKB <- LD_UKB[which(paste0("chr",LD_UKB$V6) %in% sharedsites),]
  
  LD_gnomAD$r2 <- LD_gnomAD$pearson_correlation^2
  LD_AoU$r2 <- LD_AoU$pearson_correlation^2
  
  LD_gnomAD <- LD_gnomAD[which(LD_gnomAD$locus %in% paste0("chr",Kasimatis_tab_VU$GRCh38)),]
  LD_AoU <- LD_AoU[which(LD_AoU$locus %in% paste0("chr",Kasimatis_tab_VU$GRCh38)),]
  LD_UKB <- LD_UKB[which(LD_UKB$V6 %in% Kasimatis_tab_VU$GRCh38),]
  
  r2avg <- (LD_UKB$V7 + LD_AoU$r2 + LD_gnomAD$r2)/3
  LDsite <- LD_UKB$V6[which.max(r2avg)]
  
  # Kasimatis_tab_VU$P[which(Kasimatis_tab_VU$GRCh38 == LDsite)]
  print(Kasimatis_tab_VU$logP[which(Kasimatis_tab_VU$GRCh38 == LDsite)])
}




#### Compare Genes ####

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/FINAL/Revision/")

annot <- read.table("gencode.v21.annotation.protein_coding.genenames.all.txt",
                    header = FALSE,sep = "\t")
names(annot) <- c("GeneName","seqname","start","end","strand")

annot$seqname <- paste0("chr",annot$seqname)

Kasimatis_VU_38 <- read.table("Kasimatis_VU_sites_38.bed",
                              header = FALSE)
Kasimatis_VU_38$Site <- sub("-.*","",Kasimatis_VU_38$V1)
Kasimatis_VU_38$Site <- sub("chr","",Kasimatis_VU_38$Site)

Kasimatis_VU_38_failed <- read.table("Kasimatis_VU_sites_38_failed.bed",
                                     header = FALSE)
Kasimatis_VU_38_failed$Site <- sub("-.*","",Kasimatis_VU_38_failed$V1)

Kasimatis_tab_VU$GRCh38 <- NA
Kasimatis_tab_VU$GRCh38[which(!(paste0("chr",Kasimatis_tab_VU$chr_pos) %in% Kasimatis_VU_38_failed$Site))] <- Kasimatis_VU_38$Site

Kasimatis_tab_VU$GRCh38_BP <- as.numeric(sub(".*:","",Kasimatis_tab_VU$GRCh38))

Kasimatis_UK_38 <- read.table("Kasimatis_UK_sites_38.bed",
                              header = FALSE)
Kasimatis_UK_38$Site <- sub("-.*","",Kasimatis_UK_38$V1)
Kasimatis_UK_38$Site <- sub("chr","",Kasimatis_UK_38$Site)

Kasimatis_UK_38_failed <- read.table("Kasimatis_UK_sites_38_failed.bed",
                                     header = FALSE)
Kasimatis_UK_38_failed$Site <- sub("-.*","",Kasimatis_UK_38_failed$V1)

Kasimatis_tab_UKB$GRCh38 <- NA
Kasimatis_tab_UKB$GRCh38[which(!(paste0("chr",Kasimatis_tab_UKB$chr_pos) %in% Kasimatis_UK_38_failed$Site))] <- Kasimatis_UK_38$Site

Kasimatis_tab_UKB$GRCh38_BP <- as.numeric(sub(".*:","",Kasimatis_tab_UKB$GRCh38))

KasOutDF <- data.frame(gene = NA,
                       pval_VU = NA,
                       pval_UK = NA)

KasOutDF <- data.frame(gene = annot$GeneName,
                       pval_VU = NA,
                       pval_UK = NA)

# write.table(KasOutDF,"Kas_Gene_Pvals.txt",row.names = FALSE,col.names = TRUE,
#             quote = FALSE,sep = "\t")

cat("\n")
for(i in 1:nrow(annot)){
  cat(annot$GeneName[i]," ",i,"/",nrow(annot),"                    \r")
  # KasOutDF$gene <- annot$GeneName[i]
  if(length(which(paste0("chr",Kasimatis_tab_VU$CHR) == annot$seqname[i] &
           Kasimatis_tab_VU$GRCh38_BP >= (annot$start[i] - 1000) &
           Kasimatis_tab_VU$GRCh38_BP <= (annot$end[i]))) > 0){
    KasOutDF$pval_VU[i] <- min(Kasimatis_tab_VU$P[which(paste0("chr",Kasimatis_tab_VU$CHR) == annot$seqname[i] &
                                                          Kasimatis_tab_VU$GRCh38_BP >= (annot$start[i] - 1000) &
                                                          Kasimatis_tab_VU$GRCh38_BP <= (annot$end[i]))])
  }
  if(length(which(paste0("chr",Kasimatis_tab_UKB$CHR) == annot$seqname[i] &
                  Kasimatis_tab_UKB$GRCh38_BP >= (annot$start[i] - 1000) &
                  Kasimatis_tab_UKB$GRCh38_BP <= (annot$end[i]))) > 0){
    KasOutDF$pval_UK[i] <- min(Kasimatis_tab_UKB$P[which(paste0("chr",Kasimatis_tab_UKB$CHR) == annot$seqname[i] &
                                                           Kasimatis_tab_UKB$GRCh38_BP >= (annot$start[i] - 1000) &
                                                           Kasimatis_tab_UKB$GRCh38_BP <= (annot$end[i]))])
  }
  # write.table(KasOutDF,"Kas_Gene_Pvals.txt",append = TRUE,row.names = FALSE,col.names = FALSE,
  #             quote = FALSE,sep = "\t")
}
cat("\n")

write.table(KasOutDF,"Kas_Gene_Pvals.txt",row.names = FALSE,col.names = TRUE,
            quote = FALSE,sep = "\t")

KasOutDF <- read.table("Kas_Gene_Pvals.txt",header = TRUE)
KasOutDF[which(KasOutDF$gene == "ANKRD36C"),]

genelist <- c("ANKRD36C","ANKRD36","LAMA2","RUNX1","PTPRM","DCC","DLG2","DPEP2",
              "GRID2","DUS2","CNTNAP2","SVEP1")
KasPlotDF <- data.frame(gene = genelist,
                        VU_P = NA,
                        UK_P = NA,
                        VU_Quant = NA,
                        UK_Quant = NA)

for(g in genelist){
  print(g)
  i <- which(genelist == g)
  KasPlotDF$VU_P[i] <- KasOutDF$pval_VU[which(KasOutDF$gene == g)]
  KasPlotDF$UK_P[i] <- KasOutDF$pval_UK[which(KasOutDF$gene == g)]
  KasPlotDF$VU_Quant[i] <- length(which(KasOutDF$pval_VU < KasOutDF$pval_VU[which(KasOutDF$gene == g)]))/nrow(KasOutDF)
  KasPlotDF$UK_Quant[i] <- length(which(KasOutDF$pval_UK < KasOutDF$pval_UK[which(KasOutDF$gene == g)]))/nrow(KasOutDF)
}

KasPlotDF$VU_Quant <- KasPlotDF$VU_Quant * 100
KasPlotDF$UK_Quant <- KasPlotDF$UK_Quant * 100

KasPlotDF$Frac_VU <- genelengthsComp$VUavg_scaled
KasPlotDF$Frac_UK <- genelengthsComp$UKavg_scaled

KasPlotDF$Count_VU <- genelengthsKas$KasVU
KasPlotDF$Count_UK <- genelengthsKas$KasUK

KasPlotDF$FracAnnot_VU <- NA
KasPlotDF$FracAnnot_UK <- NA

for(g in KasPlotDF$gene){
  print(g)
  KasPlotDF$FracAnnot_VU[which(KasPlotDF$gene == g)] <-
    KasPlotDF$Count_VU[which(KasPlotDF$gene == g)]/(annot$end[which(annot$GeneName == g)] - annot$start[which(annot$GeneName == g)] - 1000)
  KasPlotDF$FracAnnot_UK[which(KasPlotDF$gene == g)] <-
    KasPlotDF$Count_UK[which(KasPlotDF$gene == g)]/(annot$end[which(annot$GeneName == g)] - annot$start[which(annot$GeneName == g)] - 1000)
}

ggplot(KasPlotDF[order(KasPlotDF$VU_P,decreasing = TRUE),],
       aes(x = VU_P,
           y = factor(KasPlotDF[order(KasPlotDF$VU_P,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$VU_P,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = Frac_VU*max(KasPlotDF$VU_P)),
           fill = "grey",alpha = 0.5)  +
  geom_point() +
  geom_vline(xintercept = 0.05,lty = "dashed",color = "red") + theme_bw() +
  ggtitle("Gene-wide p-values using Kasimatis BioVU results") +
  labs(x = "P-value",y = "")
ggplot(KasPlotDF[order(KasPlotDF$UK_P,decreasing = TRUE),],
       aes(x = UK_P,
           y = factor(KasPlotDF[order(KasPlotDF$UK_P,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$UK_P,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = Frac_UK*max(KasPlotDF$UK_P)),
           fill = "grey",alpha = 0.5)  +
  geom_point() +
  geom_vline(xintercept = 0.05,lty = "dashed",color = "red") + theme_bw() +
  ggtitle("Gene-wide p-values using Kasimatis UKB results") +
  labs(x = "P-value",y = "")

ggplot(KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),],
       aes(x = VU_Quant,
           y = factor(KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = Frac_VU*max(KasPlotDF$VU_Quant)),
           fill = "grey",alpha = 0.5)  +
  geom_point() +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") + theme_bw() +
  ggtitle("Gene-wide p-value quantiles using Kasimatis BioVU results") +
  labs(x = "P-value",y = "")
ggplot(KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),],
       aes(x = UK_Quant,
           y = factor(KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = Frac_UK*max(KasPlotDF$UK_Quant)),
           fill = "grey",alpha = 0.5)  +
  geom_point() +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") + theme_bw() +
  ggtitle("Gene-wide p-value quantiles using Kasimatis UKB results") +
  labs(x = "P-value",y = "")

ggplot(KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),],
       aes(x = VU_Quant,
           y = factor(KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = (Frac_VU/max(KasPlotDF$Frac_VU))*max(KasPlotDF$VU_Quant)),
           fill = "grey",alpha = 0.5)  +
  geom_point() +
  annotate("text",x = max(KasPlotDF$VU_Quant)*0.85,y = 5,hjust = 0,
           label = paste0("Corr = ",
                          round(cor.test(x = KasPlotDF$VU_Quant,y = KasPlotDF$Frac_VU)$estimate,2),
                          "\np-value = ",
                          round(cor.test(x = KasPlotDF$VU_Quant,y = KasPlotDF$Frac_VU)$p.value,2))) +
  annotate("text",x = ((KasPlotDF$Frac_VU/max(KasPlotDF$Frac_VU))*max(KasPlotDF$VU_Quant))[which(KasPlotDF$gene == "PTPRM")],
           y = 12,hjust = 1,
           label = "Scaled SNP Fraction",color = "darkgrey") +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") + theme_bw() +
  ggtitle("Gene-wide p-value quantiles using Kasimatis BioVU results") +
  labs(x = "P-value",y = "")
ggplot(KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),],
       aes(x = UK_Quant,
           y = factor(KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = (Frac_UK/max(KasPlotDF$Frac_UK))*max(KasPlotDF$UK_Quant)),
           fill = "grey",alpha = 0.5)  +
  annotate("text",x = max(KasPlotDF$UK_Quant)*0.75,y = 5.5,hjust = 0,
           label = paste0("Corr = ",
                          round(cor.test(x = KasPlotDF$UK_Quant,y = KasPlotDF$Frac_UK)$estimate,2),
                          "\np-value = ",
                          round(cor.test(x = KasPlotDF$UK_Quant,y = KasPlotDF$Frac_UK)$p.value,2))) +
  annotate("text",x = (KasPlotDF$Frac_UK*max(KasPlotDF$UK_Quant))[which(KasPlotDF$gene == "GRID2")],
           y = 12,hjust = 1,
           label = "Scaled SNP Fraction",color = "darkgrey") +
  geom_point() +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") + theme_bw() +
  ggtitle("Gene-wide p-value quantiles using Kasimatis UKB results") +
  labs(x = "P-value",y = "")

ggplot(KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),],
       aes(x = VU_Quant,
           y = factor(KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$VU_Quant,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = (Count_VU/max(KasPlotDF$Count_VU))*max(KasPlotDF$VU_Quant)),
           fill = "grey",alpha = 0.5)  +
  geom_point() +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") + theme_bw() +
  annotate("text",x = max(KasPlotDF$VU_Quant)*0.75,y = 5,hjust = 0,
           label = paste0("Corr = ",
                          round(cor.test(x = KasPlotDF$VU_Quant,y = KasPlotDF$Count_VU)$estimate,2),
                          "\np-value = ",
                          round(cor.test(x = KasPlotDF$VU_Quant,y = KasPlotDF$Count_VU)$p.value,2))) +
  annotate("text",x = ((KasPlotDF$Count_VU/max(KasPlotDF$Count_VU))*max(KasPlotDF$VU_Quant))[which(KasPlotDF$gene == "PTPRM")],
           y = 12,hjust = 1,
           label = "Scaled SNP Count",color = "darkgrey") +
  ggtitle("Gene-wide p-value quantiles using Kasimatis BioVU results") +
  labs(x = "P-value Quantile",y = "")
ggplot(KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),],
       aes(x = UK_Quant,
           y = factor(KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),"gene"],
                      levels = KasPlotDF[order(KasPlotDF$UK_Quant,decreasing = TRUE),"gene"]))) +
  geom_col(aes(x = (Count_UK/max(KasPlotDF$Count_UK))*max(KasPlotDF$UK_Quant)),
           fill = "grey",alpha = 0.5)  +
  geom_point() +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") + theme_bw() +
  annotate("text",x = max(KasPlotDF$UK_Quant)*0.75,y = 5,hjust = 0,
           label = paste0("Corr = ",
                          round(cor.test(x = KasPlotDF$UK_Quant,y = KasPlotDF$Count_UK)$estimate,2),
                          "\np-value = ",
                          round(cor.test(x = KasPlotDF$UK_Quant,y = KasPlotDF$Count_UK)$p.value,2))) +
  annotate("text",x = ((KasPlotDF$Count_UK/max(KasPlotDF$Count_UK))*max(KasPlotDF$UK_Quant))[which(KasPlotDF$gene == "GRID2")],
           y = 12,hjust = 1,
           label = "Scaled SNP Count",color = "darkgrey") +
  ggtitle("Gene-wide p-value quantiles using Kasimatis UKB results") +
  labs(x = "P-value Quantile",y = "")

cor(x = KasPlotDF$UK_Quant,y = KasPlotDF$Frac_UK,method = "spearman")
cor.test(x = KasPlotDF$UK_Quant,y = KasPlotDF$Frac_UK)$p.value
cor.test(x = KasPlotDF$VU_Quant,y = KasPlotDF$Frac_VU)$p.value

cor.test(x = KasPlotDF$UK_P,y = KasPlotDF$Frac_UK)
cor.test(x = KasPlotDF$VU_P,y = KasPlotDF$Frac_VU)

cor.test(x = KasPlotDF$UK_Quant,y = KasPlotDF$FracAnnot_UK)
cor.test(x = KasPlotDF$VU_Quant,y = KasPlotDF$FracAnnot_VU)

cor.test(x = KasPlotDF$UK_Quant,y = KasPlotDF$Count_UK)
cor.test(x = KasPlotDF$VU_Quant,y = KasPlotDF$Count_VU)

#### Compare Gene SNP count ####

getSNPcount <- function(gene){
  # gene <- "GRID2"
  chr <- as.numeric(sub("chr","",annot$seqname[which(annot$GeneName == gene)]))
  
  cat("\n")
  cat(gene," on chr",chr,"\n")
  
  cat("Getting gnomAD table\n")
  
  gnomADtab <- gnomADINFO[which(gnomADINFO$CHROM == paste0("chr",chr)),]
  if(length(which(duplicated(gnomADtab$POS))) > 0){
    gnomADtab <- gnomADtab[-which(duplicated(gnomADtab$POS)),]
  }
  
  siterange <- c(NA,NA)
  siterange[1] <- annot$start[which(annot$GeneName == gene)] - 1000
  siterange[2] <- annot$end[which(annot$GeneName == gene)]
  
  cat("Getting UKB table")
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  blocks <- seq(floor(siterange[1]/20000000),floor(siterange[2]/20000000))*1000
  block <- blocks[1]
  cat("\n")
  cat("block",block,"\n")
  if(plink){
    # print("Reading in male table")
    mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print("Reading in female table")
    ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print(head(mfi))
    # print(head(ffi))
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- as.numeric(sub(".*:","",mfi$SITE))
    ffi$POS <- as.numeric(sub(".*:","",ffi$SITE))
    
    if(nrow(mfi) != nrow(ffi)){
      POSkeep_m <- which(mfi$POS %in% ffi$POS)
      POSkeep_f <- which(ffi$POS %in% mfi$POS)
      mfi <- mfi[POSkeep_m,]
      ffi <- ffi[POSkeep_f,]
    }
    
    if(nrow(mfi) == 0 | nrow(ffi) == 0){
      outdf <- data.frame(CHROM = chr,
                          POS = 0,
                          SITE = paste0("chr",chr,":0"),
                          MALT = 100,
                          MREF = 100,
                          FALT = 100,
                          FREF = 100)
      return(outdf)
    }
    
    # print("Filtering tables")
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    if(length(AN0) > 0){
      mfi <- mfi[-AN0,]
      ffi <- ffi[-AN0,]
    }
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    mfi$AF <- mfi$AC/mfi$AN
    ffi$AF <- ffi$AC/ffi$AN
    
  }else{
    # print("Reading in male table")
    mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Reading in female table")
    ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Filtering tables")
    mfi <- mfi[-grep(",",mfi$ALT),]
    ffi <- ffi[-grep(",",ffi$ALT),]
    
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    mfi <- mfi[-AN0,]
    ffi <- ffi[-AN0,]
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    mfi$AF <- mfi$AC/mfi$AN
    ffi$AF <- ffi$AC/ffi$AN
    
  }
  
  UKBtab <- data.frame(POS = mfi$POS,
                       REF = mfi$REF,
                       ALT = mfi$ALT,
                       MAC = mfi$AC,
                       FAC = ffi$AC,
                       MAN = mfi$AN,
                       FAN = ffi$AN,
                       MAF = mfi$AF,
                       FAF = ffi$AF)
  
  
  if(length(blocks) > 1){
    for(block in blocks[2:length(blocks)]){
      cat("\n")
      cat("block",block,"\n")
      if(plink){
        # print("Reading in male table")
        mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                     delim = "\t",
                     col_types = "ccccddcddd")
        
        # print("Reading in female table")
        ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                     delim = "\t",
                     col_types = "ccccddcddd")
        
        # print(head(mfi))
        # print(head(ffi))
        
        mfi$CHROM <- paste0("chr",mfi$CHROM)
        ffi$CHROM <- paste0("chr",ffi$CHROM)
        
        mfi$POS <- as.numeric(sub(".*:","",mfi$SITE))
        ffi$POS <- as.numeric(sub(".*:","",ffi$SITE))
        
        if(nrow(mfi) != nrow(ffi)){
          POSkeep_m <- which(mfi$POS %in% ffi$POS)
          POSkeep_f <- which(ffi$POS %in% mfi$POS)
          mfi <- mfi[POSkeep_m,]
          ffi <- ffi[POSkeep_f,]
        }
        
        if(nrow(mfi) == 0 | nrow(ffi) == 0){
          outdf <- data.frame(CHROM = chr,
                              POS = 0,
                              SITE = paste0("chr",chr,":0"),
                              MALT = 100,
                              MREF = 100,
                              FALT = 100,
                              FREF = 100)
          return(outdf)
        }
        
        # print("Filtering tables")
        AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
        if(length(AN0) > 0){
          mfi <- mfi[-AN0,]
          ffi <- ffi[-AN0,]
        }
        
        mfi$AC <- as.numeric(mfi$AC)
        ffi$AC <- as.numeric(ffi$AC)
        
        mfi$AF <- mfi$AC/mfi$AN
        ffi$AF <- ffi$AC/ffi$AN
        
      }else{
        # print("Reading in male table")
        mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                     delim = "\t",show_col_types = FALSE)
        
        # print("Reading in female table")
        ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
                     delim = "\t",show_col_types = FALSE)
        
        # print("Filtering tables")
        mfi <- mfi[-grep(",",mfi$ALT),]
        ffi <- ffi[-grep(",",ffi$ALT),]
        
        AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
        mfi <- mfi[-AN0,]
        ffi <- ffi[-AN0,]
        
        mfi$AC <- as.numeric(mfi$AC)
        ffi$AC <- as.numeric(ffi$AC)
        
        mfi$AF <- mfi$AC/mfi$AN
        ffi$AF <- ffi$AC/ffi$AN
        
      }
      
      UKBtab_i <- data.frame(POS = mfi$POS,
                             REF = mfi$REF,
                             ALT = mfi$ALT,
                             MAC = mfi$AC,
                             FAC = ffi$AC,
                             MAN = mfi$AN,
                             FAN = ffi$AN,
                             MAF = mfi$AF,
                             FAF = ffi$AF)
      UKBtab <- rbind(UKBtab,UKBtab_i)
      
    }
  }
  
  UKBtab$POS <- as.numeric(UKBtab$POS)
  
  # UKBHWE$POS <- as.numeric(UKBHWE$POS)
  
  
  cat("Getting AoU table\n")
  # print("Reading in male table")
  mfiAoU <- vroom(paste0("AoU/",gene,"_fromVDS_WB_M_MergeCounts.txt"),
                  delim = "\t",
                  col_types = "ccccddcddd")
  
  # print("Reading in female table")
  ffiAoU <- vroom(paste0("AoU/",gene,"_fromVDS_WB_F_MergeCounts.txt"),
                  delim = "\t",
                  col_types = "ccccddcddd")
  
  mfiAoU$CHROM <- paste0("chr",mfiAoU$CHROM)
  ffiAoU$CHROM <- paste0("chr",ffiAoU$CHROM)
  
  mfiAoU$POS <- as.numeric(sub(".*:","",mfiAoU$POS))
  ffiAoU$POS <- as.numeric(sub(".*:","",ffiAoU$POS))
  
  if(nrow(mfiAoU) != nrow(ffiAoU)){
    POSkeep_m <- which(mfiAoU$POS %in% ffiAoU$POS)
    POSkeep_f <- which(ffiAoU$POS %in% mfiAoU$POS)
    mfiAoU <- mfiAoU[POSkeep_m,]
    ffiAoU <- ffiAoU[POSkeep_f,]
  }

  if(nrow(mfiAoU) == 0 | nrow(ffiAoU) == 0){
    outdf <- data.frame(CHROM = chr,
                        POS = 0,
                        SITE = paste0("chr",chr,":0"),
                        MALT = 100,
                        MREF = 100,
                        FALT = 100,
                        FREF = 100)
    return(outdf)
  }

  if(length(which(duplicated(mfiAoU$POS))) > 0){mfiAoU <- mfiAoU[-which(duplicated(mfiAoU$POS)),]}
  if(length(which(duplicated(ffiAoU$POS))) > 0){ffiAoU <- ffiAoU[-which(duplicated(ffiAoU$POS)),]}
  
  # print("Filtering tables")
  AN0 <- which(mfiAoU$AN == 0 | ffiAoU$AN == 0)
  if(length(AN0) > 0){
    mfiAoU <- mfiAoU[-AN0,]
    ffiAoU <- ffiAoU[-AN0,]
  }
  
  mfiAoU$AC <- as.numeric(mfiAoU$AC)
  ffiAoU$AC <- as.numeric(ffiAoU$AC)
  
  mfiAoU$AF <- mfiAoU$AC/mfiAoU$AN
  ffiAoU$AF <- ffiAoU$AC/ffiAoU$AN
  
  AoUtab <- data.frame(POS = mfiAoU$POS,
                       REF = mfiAoU$REF,
                       ALT = mfiAoU$ALT,
                       MAC = mfiAoU$AC,
                       FAC = ffiAoU$AC,
                       MAN = mfiAoU$AN,
                       FAN = ffiAoU$AN,
                       MAF = mfiAoU$AF,
                       FAF = ffiAoU$AF)

  AoUtab$POS <- as.numeric(AoUtab$POS)

  gnomADtab <- gnomADtab[which(gnomADtab$POS > siterange[1] &
                                 gnomADtab$POS < siterange[2]),]
  UKBtab <- UKBtab[which(UKBtab$POS > siterange[1] &
                           UKBtab$POS < siterange[2]),]
  AoUtab <- AoUtab[which(AoUtab$POS > siterange[1] &
                           AoUtab$POS < siterange[2]),]
  
  
  gnomADtab$SITE <- paste0(chr,":",gnomADtab$POS)
  UKBtab$SITE <- paste0(chr,":",UKBtab$POS)
  AoUtab$SITE <- paste0(chr,":",AoUtab$POS)
  
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% LRsites)),]
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% mismapped$site)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% LRsites)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% mismapped$site)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% LRsites)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% mismapped$site)),]
  
  return(c(gnomAD = nrow(gnomADtab),UKB = nrow(UKBtab),AoU = nrow(AoUtab)))
}

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/")

genelengthsKas <- data.frame(gene = genelist,
                          KasVU = NA,
                          KasUK = NA)
genelengths <- data.frame(gene = genelist,
                          UKB = c(41578,43087,171579,329749,227469,349851,633975,3987,419580,25295,657700,58729),
                          gnomAD = c(6100,6577,26025,51585,34871,55761,95873,604,63952,3995,109023,9149),
                          AoU = c(26695,27241,107588,199759,143008,117219,394090,2438,263777,16034,411570,36501))
for(g in genelist){
  print(g)
  i <- which(annot$GeneName == g)
  j <- which(genelengths$gene == g)
  genelengthsKas$KasVU[j] = length(which(paste0("chr",Kasimatis_tab_VU$CHR) == annot$seqname[i] &
                                        Kasimatis_tab_VU$GRCh38_BP >= (annot$start[i] - 1000) &
                                        Kasimatis_tab_VU$GRCh38_BP <= (annot$end[i])))
  genelengthsKas$KasUK[j] = length(which(paste0("chr",Kasimatis_tab_UKB$CHR) == annot$seqname[i] &
                                        Kasimatis_tab_UKB$GRCh38_BP >= (annot$start[i] - 1000) &
                                        Kasimatis_tab_UKB$GRCh38_BP <= (annot$end[i])))
  # outvec <- getSNPcount(g)
  # genelengths$UKB[j] <- outvec[2]
  # genelengths$gnomAD[j] <- outvec[1]
  # genelengths$AoU[j] <- outvec[3]
}

genelengthsComp <- data.frame(gene = genelist,
                              VU_UKB = genelengthsKas$KasVU/genelengths$UKB,
                              VU_gnomAD = genelengthsKas$KasVU/genelengths$gnomAD,
                              VU_AoU = genelengthsKas$KasVU/genelengths$AoU,
                              UK_UKB = genelengthsKas$KasUK/genelengths$UKB,
                              UK_gnomAD = genelengthsKas$KasUK/genelengths$gnomAD,
                              UK_AoU = genelengthsKas$KasUK/genelengths$AoU)
genelengthsComp$VUavg <- (genelengthsComp[[2]] + genelengthsComp[[3]] + genelengthsComp[[4]])/3
genelengthsComp$UKavg <- (genelengthsComp[[5]] + genelengthsComp[[6]] + genelengthsComp[[7]])/3

genelengthsComp$VUavg_scaled <- genelengthsComp$VUavg/max(genelengthsComp$VUavg)
genelengthsComp$UKavg_scaled <- genelengthsComp$UKavg/max(genelengthsComp$UKavg)

genelengthsComp <- genelengthsComp[order(genelengthsComp$VUavg),]
genelengthsComp$gene <- factor(genelengthsComp$gene,levels = rev(genelengthsComp$gene))

genelengthsComp_Long <- data.frame(gene = rep(genelengthsComp$gene,6),
                                   fraction = c(genelengthsComp$VU_UKB,
                                                genelengthsComp$VU_AoU,
                                                genelengthsComp$VU_gnomAD,
                                                genelengthsComp$UK_UKB,
                                                genelengthsComp$UK_AoU,
                                                genelengthsComp$UK_gnomAD),
                                   comparison = rep(c("VU to UKB","VU to AoU",
                                                      "VU to gnomAD","UK to UKB",
                                                      "UK to AoU","UK to gnomAD"),each = 12))

genelengthsComp_Long$comparison <- factor(genelengthsComp_Long$comparison,
                                          levels = c("VU to UKB","VU to AoU",
                                                     "VU to gnomAD","UK to UKB",
                                                     "UK to AoU","UK to gnomAD"))

ggplot(genelengthsComp_Long[which(genelengthsComp_Long$comparison %in% c("VU to UKB","VU to AoU","VU to gnomAD")),],
       aes(x = gene,y = fraction,fill = comparison)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("VU to UKB" = "royalblue1",
                               "VU to AoU" = "royalblue4",
                               "VU to gnomAD" = "royalblue3",
                               "UK to UKB" = "tomato1",
                               "UK to AoU" = "tomato4",
                               "UK to gnomAD" = "tomato3")) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))

#### Correlation of Kas vs Us pvals ####

setwd("/scratch/08312/mjm8356/HumanSperm/")
library(vroom)

Kasimatis_tab_UKB <- read.table("KasimatisComp/Kasimatis_FileS12_best_blatscore_xy_hit_length_filtered_uk_gwas.tsv",
                                header = TRUE,fill = TRUE)
Kasimatis_tab_UKB$logP <- -log(Kasimatis_tab_UKB$P,base = 10)

outdf <- data.frame(CHR = Kasimatis_tab_UKB$CHR,
                    POS = Kasimatis_tab_UKB$BP,
                    Kas = Kasimatis_tab_UKB$P,
                    LogKas = Kasimatis_tab_UKB$logP,
                    Ming = NA,
                    LogMing = NA)

chrblocks <- c(9,12,9,9,9,8,7,7,6,6,
               6,6,5,5,5,4,4,4,2,3,
               2,2)

for(chr in 1:22){
  cat("chr",chr)
  KasTab_i <- Kasimatis_tab_UKB[which(Kasimatis_tab_UKB$CHR == chr),]
  print(nrow(KasTab_i))
  
  block <- 0
  
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  cat("\n")
  cat("block",block,"\n")
  if(plink){
    # print("Reading in male table")
    mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print("Reading in female table")
    ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print(head(mfi))
    # print(head(ffi))
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- as.numeric(sub(".*:","",mfi$SITE))
    ffi$POS <- as.numeric(sub(".*:","",ffi$SITE))
    
    mfi <- mfi[which(mfi$POS %in% KasTab_i$BP),]
    ffi <- ffi[which(ffi$POS %in% KasTab_i$BP),]
    
    if(nrow(mfi) != nrow(ffi)){
      POSkeep_m <- which(mfi$POS %in% ffi$POS)
      POSkeep_f <- which(ffi$POS %in% mfi$POS)
      mfi <- mfi[POSkeep_m,]
      ffi <- ffi[POSkeep_f,]
    }
    
    # print(head(mfi))
    # print(head(ffi))
    # 
    print(nrow(mfi))
    print(nrow(ffi))
    
    if(nrow(mfi) == 0 | nrow(ffi) == 0){
      outdf_i <- data.frame(CHROM = chr,
                          POS = 0,
                          SITE = paste0("chr",chr,":0"),
                          MALT = 100,
                          MREF = 100,
                          FALT = 100,
                          FREF = 100)
      # return(outdf_i)
    }
    
    # print(length(which(duplicated(mfi$POS))))
    # print(length(which(duplicated(ffi$POS))))
    # 
    # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
    # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
    
    # print("Filtering tables")
    AN0 <- which(mfi$AN != 0 & ffi$AN != 0)
    if(length(AN0) > 0){
      mfi <- mfi[AN0,]
      ffi <- ffi[AN0,]
    }
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    mfi$AF <- mfi$AC/mfi$AN
    ffi$AF <- ffi$AC/ffi$AN
    
  }else{
    # print("Reading in male table")
    mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Reading in female table")
    ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Filtering tables")
    mfi <- mfi[-grep(",",mfi$ALT),]
    ffi <- ffi[-grep(",",ffi$ALT),]
    
    mfi$POS <- as.numeric(mfi$POS)
    ffi$POS <- as.numeric(ffi$POS)
    
    # print(head(KasTab_i$BP))
    # print(head(mfi$POS))
    # print(head(ffi$POS))
    # print(length(which(mfi$POS %in% KasTab_i$BP)))

    mfi <- mfi[which(mfi$POS %in% KasTab_i$BP),]
    ffi <- ffi[which(ffi$POS %in% KasTab_i$BP),]
    
    # print(head(mfi))
    # print(head(ffi))
    
    AN0 <- which(mfi$AN != 0 & ffi$AN != 0)
    mfi <- mfi[AN0,]
    ffi <- ffi[AN0,]
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    mfi$AF <- mfi$AC/mfi$AN
    ffi$AF <- ffi$AC/ffi$AN
    
  }
  
  UKBtab <- data.frame(POS = mfi$POS,
                       REF = mfi$REF,
                       ALT = mfi$ALT,
                       MAC = mfi$AC,
                       FAC = ffi$AC,
                       MAN = mfi$AN,
                       FAN = ffi$AN,
                       MAF = mfi$AF,
                       FAF = ffi$AF)
  
  # print(head(UKBtab))
  
  for(block in 1:chrblocks[chr]){
    # if(chr < 5){plink <- FALSE}else{plink <- TRUE}
    cat("\n")
    cat("block",block*1000,"\n")
    if(plink){
      # print("Reading in male table")
      mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block*1000,".txt"),
                   delim = "\t",
                   col_types = "ccccddcddd")
      
      # print("Reading in female table")
      ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block*1000,".txt"),
                   delim = "\t",
                   col_types = "ccccddcddd")
      
      # print(head(mfi))
      # print(head(ffi))
      
      mfi$CHROM <- paste0("chr",mfi$CHROM)
      ffi$CHROM <- paste0("chr",ffi$CHROM)
      
      mfi$POS <- as.numeric(sub(".*:","",mfi$SITE))
      ffi$POS <- as.numeric(sub(".*:","",ffi$SITE))
      
      mfi <- mfi[which(mfi$POS %in% KasTab_i$BP),]
      ffi <- ffi[which(ffi$POS %in% KasTab_i$BP),]
      
      if(nrow(mfi) != nrow(ffi)){
        POSkeep_m <- which(mfi$POS %in% ffi$POS)
        POSkeep_f <- which(ffi$POS %in% mfi$POS)
        mfi <- mfi[POSkeep_m,]
        ffi <- ffi[POSkeep_f,]
      }
      
      # print(head(mfi))
      # print(head(ffi))
      # 
      # print(nrow(mfi))
      # print(nrow(ffi))
      
      if(nrow(mfi) == 0 | nrow(ffi) == 0){
        outdf_i <- data.frame(CHROM = chr,
                            POS = 0,
                            SITE = paste0("chr",chr,":0"),
                            MALT = 100,
                            MREF = 100,
                            FALT = 100,
                            FREF = 100)
        # return(outdf)
      }
      
      # print(length(which(duplicated(mfi$POS))))
      # print(length(which(duplicated(ffi$POS))))
      # 
      # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
      # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
      
      # print("Filtering tables")
      AN0 <- which(mfi$AN != 0 & ffi$AN != 0)
      if(length(AN0) > 0){
        mfi <- mfi[AN0,]
        ffi <- ffi[AN0,]
      }
      
      mfi$AC <- as.numeric(mfi$AC)
      ffi$AC <- as.numeric(ffi$AC)
      
      mfi$AF <- mfi$AC/mfi$AN
      ffi$AF <- ffi$AC/ffi$AN
      
    }else{
      # print("Reading in male table")
      mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.",block*1000,".txt"),
                   delim = "\t",show_col_types = FALSE)
      
      # print("Reading in female table")
      ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.",block*1000,".txt"),
                   delim = "\t",show_col_types = FALSE)
      
      # print("Filtering tables")
      mfi <- mfi[-grep(",",mfi$ALT),]
      ffi <- ffi[-grep(",",ffi$ALT),]
      
      mfi$POS <- as.numeric(mfi$POS)
      ffi$POS <- as.numeric(ffi$POS)
      
      # print(head(KasTab_i$BP))
      # print(head(mfi$POS))
      # print(head(ffi$POS))
      # print(length(which(mfi$POS %in% KasTab_i$BP)))
      
      mfi <- mfi[which(mfi$POS %in% KasTab_i$BP),]
      ffi <- ffi[which(ffi$POS %in% KasTab_i$BP),]
      
      # print(head(mfi))
      # print(head(ffi))
      
      AN0 <- which(mfi$AN != 0 & ffi$AN != 0)
      mfi <- mfi[AN0,]
      ffi <- ffi[AN0,]
      
      mfi$AC <- as.numeric(mfi$AC)
      ffi$AC <- as.numeric(ffi$AC)
      
      mfi$AF <- mfi$AC/mfi$AN
      ffi$AF <- ffi$AC/ffi$AN
      
    }
    
    UKBtab_i <- data.frame(POS = mfi$POS,
                           REF = mfi$REF,
                           ALT = mfi$ALT,
                           MAC = mfi$AC,
                           FAC = ffi$AC,
                           MAN = mfi$AN,
                           FAN = ffi$AN,
                           MAF = mfi$AF,
                           FAF = ffi$AF)
    
    # UKBHWE <- data.frame(POS = mfi$POS,
    #                      AA_M = mfi$AA,
    #                      Aa_M = mfi$Aa,
    #                      aa_M = mfi$aa,
    #                      AA_F = ffi$AA,
    #                      Aa_F = ffi$Aa,
    #                      aa_F = ffi$aa)
    
    UKBtab_i$POS <- as.numeric(UKBtab_i$POS)
    
    # print(head(UKBtab_i))
    
    UKBtab <- rbind(UKBtab,UKBtab_i)
    
  }
  
  # print(head(UKBtab))
  
  cat(length(which(outdf$CHR == chr)),"\n")
  cat(length(UKBtab$POS),"\n")
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB_og <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB_og,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350

  outdf$Ming[which(outdf$CHR == chr & outdf$POS %in% UKBtab$POS)] <- pval_UKB_og
  outdf$LogMing[which(outdf$CHR == chr & outdf$POS %in% UKBtab$POS)] <- pval_UKB

}

write.table(outdf,"Kas_Ming_Comparison.txt",
            sep = "\t",row.names = FALSE,col.names = TRUE,quote = FALSE)

Kas_Ming_Comparison <- read.table("Kas_Ming_Comparison.txt",header = TRUE)

Kas_Ming_Comparison_filt <- Kas_Ming_Comparison[which(!is.na(Kas_Ming_Comparison$LogMing)),]

plot(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
     rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
     pch = 16,col = rgb(0,0,0,0.1),
     # xaxt = "n",yaxt = "n",
     main = "Individual site p-value ranks",
     xlab = "Kasimatis et al p-value rank",
     ylab = "This study p-value rank")
# axis(side = 1,
#      at = seq(0,14741.05,length.out = 5),
#      labels = seq(0,100000,length.out = 5))
# axis(side = 2,
#      at = seq(0,14741.05,length.out = 3),
#      labels = seq(0,100000,length.out = 3))
legend("bottomright",legend = paste0("Pearson corr = ",
                                   round(cor(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
                                             rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
                                             method = "pearson"),digits = 3),
                                   "\np = ",
                                   signif(cor.test(rank(Kas_Ming_Comparison$LogKas[which(!is.na(Kas_Ming_Comparison$LogMing))]),
                                                   rank(Kas_Ming_Comparison$LogMing[which(!is.na(Kas_Ming_Comparison$LogMing))]))$p.value,
                                          digits = 3)),
       text.col = "red",adj = c(0,0.25),bg = "white")
lines(smooth.spline(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
                    rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))])),
      col = "red",lwd = 2)

plot(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
     rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
     pch = 16,col = rgb(0,0,0,0.1),
     xaxt = "n",yaxt = "n",
     xlim = c(16927,max(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]))),
     ylim = c(16927,max(rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]))),
     main = "Individual site p-value ranks",
     xlab = "Kasimatis et al p-value rank",
     ylab = "This study p-value rank")
axis(side = 1,
     at = seq(16927,max(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))])),length.out = 5),
     labels = seq(114829,115989,length.out = 5))
axis(side = 2,
     at = seq(16927,max(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))])),length.out = 3),
     labels = seq(114829,115989,length.out = 3))
legend("bottomright",legend = paste0("Pearson corr = ",
                                 round(cor(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
                                           rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
                                           method = "pearson"),digits = 3)),
       text.col = "red",adj = 0,bg = "white")


cor(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))])[which(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]) > 14000)],
    rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))])[which(rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]) > 13999)])

cor(rank(Kas_Ming_Comparison_filt$LogKas[which(rank(Kas_Ming_Comparison_filt$LogKas,ties.method = "first") > quantile(rank(Kas_Ming_Comparison_filt$LogKas,ties.method = "first"),0.99))],ties.method = "first"),
    rank(Kas_Ming_Comparison_filt$LogMing[which(rank(Kas_Ming_Comparison_filt$LogMing,ties.method = "first") > quantile(rank(Kas_Ming_Comparison_filt$LogMing,ties.method = "first"),0.99))],ties.method = "first"))

plot(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
     Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
     pch = 16,col = rgb(0,0,0,0.1),
     xlim = c(0,quantile(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],0.99)),
     ylim = c(0,quantile(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],0.99)),
     main = "Individual site p-values",
     xlab = expression("Kasimatis et al -log"[10]*"(p)"),
     ylab = expression("This study -log"[10]*"(p)"))
legend("bottomright",legend = paste0("Pearson corr = ",
                                 round(cor(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
                                           Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
                                           method = "pearson"),digits = 3),
                                 "\np = ",
                                 signif(cor.test(Kas_Ming_Comparison$LogKas[which(!is.na(Kas_Ming_Comparison$LogMing))],
                                                 Kas_Ming_Comparison$LogMing[which(!is.na(Kas_Ming_Comparison$LogMing))])$p.value,
                                        digits = 3)),
       text.col = "red",adj = c(0,0.25),bg = "white")
lines(smooth.spline(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
                    Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
      col = "red",lwd = 2)
text(1.75,0.8,"Cubic spline fit",col = "red")

# plot(rank(Kas_Ming_Comparison_filt$LogKas,ties.method = "random"),
#      rank(Kas_Ming_Comparison_filt$LogMing,ties.method = "random"),
#      pch = 16,col = rgb(0,0,0,0.01))
# 
# plot(Kas_Ming_Comparison$LogKas[which(!is.na(Kas_Ming_Comparison$LogMing))],
#      Kas_Ming_Comparison$LogMing[which(!is.na(Kas_Ming_Comparison$LogMing))],
#      pch = 16,col = rgb(0,0,0,0.01),
#      xlim = c(0,quantile(Kas_Ming_Comparison$LogKas,0.99,na.rm = TRUE)),
#      ylim = c(0,quantile(Kas_Ming_Comparison$LogMing,0.99,na.rm = TRUE)))

cor.test(Kas_Ming_Comparison$LogKas[which(!is.na(Kas_Ming_Comparison$LogMing))],
    Kas_Ming_Comparison$LogMing[which(!is.na(Kas_Ming_Comparison$LogMing))])

cor(Kas_Ming_Comparison$LogKas[which(!is.na(Kas_Ming_Comparison$LogMing))],
    Kas_Ming_Comparison$LogMing[which(!is.na(Kas_Ming_Comparison$LogMing))],
    method = "spearman")

cor.test(rank(Kas_Ming_Comparison$LogKas[which(!is.na(Kas_Ming_Comparison$LogMing))]),
    rank(Kas_Ming_Comparison$LogMing[which(!is.na(Kas_Ming_Comparison$LogMing))]))

cor(rank(Kas_Ming_Comparison$LogKas[which(!is.na(Kas_Ming_Comparison$LogMing))]),
    rank(Kas_Ming_Comparison$LogMing[which(!is.na(Kas_Ming_Comparison$LogMing))]),
    method = "spearman")

cor(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
    Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
    method = "pearson")

cor(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
    Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))],
    method = "spearman")

cor(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
    rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
    method = "pearson")

cor(rank(Kas_Ming_Comparison_filt$LogKas[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
    rank(Kas_Ming_Comparison_filt$LogMing[which(!duplicated(Kas_Ming_Comparison_filt$LogMing))]),
    method = "spearman")


# Get Kas pvals for each gene
annot <- read.table("gencode.v21.annotation.protein_coding.genenames.all.txt",
                    header = FALSE,sep = "\t")
names(annot) <- c("GeneName","seqname","start","end","strand")

outdf <- data.frame(Gene = annot$GeneName,
                    KasP = NA,
                    LogKasP = NA)

cat("\n")
for(i in 1:nrow(outdf)){
  cat(i,"/",nrow(outdf),"\r")
  gene_i <- outdf$Gene[i]
  annot_i <- which(annot$GeneName == gene_i)
  
  KasTab_i <- Kasimatis_tab_UKB[which(Kasimatis_tab_UKB$CHR == annot$seqname[annot_i]),]
  KasTab_i <- KasTab_i[which(KasTab_i$BP >= (annot$start[annot_i] - 1000) &
                               KasTab_i$BP <= (annot$end[annot_i])),]
  
  if(nrow(KasTab_i) == 0){
    next
  }
  
  outdf$KasP[annot_i] <- min(KasTab_i$P)
  outdf$LogKasP[annot_i] <- max(-log(KasTab_i$P,base = 10))
}
cat("\n")

write.table(outdf,"Kas_Gene_Pvals_UKB.txt",
            sep = "\t",row.names = FALSE,col.names = TRUE,quote = FALSE)

KasGenePvalsUKB <- read.table("Kas_Gene_Pvals_UKB.txt",header = TRUE)

MingGenePvals <- read.table("LRdups/NEW_pvals_annotations_LRdups.chr1.txt",
                            header = TRUE)
for(i in 1:22){
  print(i)
  MingGenePvals <- rbind(MingGenePvals,
                         read.table(paste0("LRdups/NEW_pvals_annotations_LRdups.chr",i,".txt"),
                                    header = TRUE))
}

MingGenePvals <- MingGenePvals[which(MingGenePvals$Gene %in% KasGenePvalsUKB$Gene),]

MingGenePvals <- MingGenePvals[-which(duplicated(MingGenePvals$Gene)),]

KasGenePvalsUKB <- KasGenePvalsUKB[which(KasGenePvalsUKB$Gene %in% MingGenePvals$Gene),]

length(which(KasGenePvalsUKB$Gene != MingGenePvals$Gene))

KasGenePvalsUKB$LogMing <- MingGenePvals$MAX_UKB

KasGenePvalsUKB_filt <- KasGenePvalsUKB[which(!is.na(KasGenePvalsUKB$LogKasP) &
                                                !is.na(KasGenePvalsUKB$LogMing)),]

plot(KasGenePvalsUKB_filt$LogKasP,KasGenePvalsUKB_filt$LogMing,
     pch = 16,col = rgb(0,0,0,0.1),
     xlim = c(0,quantile(KasGenePvalsUKB_filt$LogKasP,0.99)),
     ylim = c(0,quantile(KasGenePvalsUKB_filt$LogMing,0.99)),
     main = "Gene p-values",
     xlab = expression("Kasimatis et al -log"[10]*"(p)"),
     ylab = expression("This study -log"[10]*"(p)"))
legend("bottomright",legend = paste0("Pearson corr = ",
                                 round(cor(KasGenePvalsUKB_filt$LogKasP,
                                           KasGenePvalsUKB_filt$LogMing,
                                           method = "pearson"),digits = 3),
                                 "\np = ",
                                 signif(cor.test(KasGenePvalsUKB_filt$LogKasP,
                                                 KasGenePvalsUKB_filt$LogMing)$p.value,
                                        digits = 3)),
       text.col = "red",adj = c(0,0.25),bg = "white")
lines(smooth.spline(KasGenePvalsUKB_filt$LogKasP,KasGenePvalsUKB_filt$LogMing),
      col = "red",lwd = 2)
text(3,5,labels = "Cubic spline fit",col = "red")

siggenes <- c("ANKRD36C","ANKRD36","GRID2","DUS2","CNTNAP2","LAMA2","RUNX1","PTPRM","DCC","DLG2","DPEP2","SVEP1")

plot(rank(KasGenePvalsUKB_filt$LogKasP),
     rank(KasGenePvalsUKB_filt$LogMing),
     pch = 16,col = rgb(0,0,0,0.1),
     main = "Gene p-value ranks",
     xlab = "Kasimatis et al p-value rank",
     ylab = "This study p-value rank",
     ylim = c(0,17000))
points(rank(KasGenePvalsUKB_filt$LogKasP)[which(KasGenePvalsUKB_filt$Gene %in% siggenes)],
       rank(KasGenePvalsUKB_filt$LogMing)[which(KasGenePvalsUKB_filt$Gene %in% siggenes)],
       pch = 16,col = "blue")
text(11000,16800,labels = "Cross-study significant genes",col = "blue")
legend("bottomright",legend = paste0("Pearson corr = ",
                                 round(cor(rank(KasGenePvalsUKB_filt$LogKasP),
                                           rank(KasGenePvalsUKB_filt$LogMing),
                                           method = "pearson"),digits = 3),
                                 "\np < 2.2e-16"),
       text.col = "red",adj = c(0,0.25),bg = "white")
lines(smooth.spline(rank(KasGenePvalsUKB_filt$LogKasP),
                    rank(KasGenePvalsUKB_filt$LogMing)),
      col = "red",lwd = 2)
# text(16050,8950,labels = "Cubic spline fit",col = "white")
# text(16000,9000,labels = "Cubic spline fit",col = "red")


cor.test(KasGenePvalsUKB_filt$LogKasP,KasGenePvalsUKB_filt$LogMing,
    method = "pearson")
cor(KasGenePvalsUKB_filt$LogKasP,KasGenePvalsUKB_filt$LogMing,
    method = "spearman")

cor.test(rank(KasGenePvalsUKB_filt$LogKasP),rank(KasGenePvalsUKB_filt$LogMing),
    method = "pearson")
cor(rank(KasGenePvalsUKB_filt$LogKasP),rank(KasGenePvalsUKB_filt$LogMing),
    method = "spearman")

summary(lm(LogMing ~ LogKasP,data = KasGenePvalsUKB_filt))

# Get panel for title
plot(1:5,1:5,type = "n",
     main = "Comparison of Kasimatis et al. vs this study using UKB data",
     cex.main = 2)

# Check specific UKB sites in WGS
library(vroom)

get_chisq_tab <- function(chr,pos){
  block <- floor(pos/20000000)
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  cat("\n")
  cat("block",block,"\n")
  if(plink){
    # print("Reading in male table")
    mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print("Reading in female table")
    ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print(head(mfi))
    # print(head(ffi))
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- as.numeric(sub(".*:","",mfi$SITE))
    ffi$POS <- as.numeric(sub(".*:","",ffi$SITE))
    
    if(nrow(mfi) != nrow(ffi)){
      POSkeep_m <- which(mfi$POS %in% ffi$POS)
      POSkeep_f <- which(ffi$POS %in% mfi$POS)
      mfi <- mfi[POSkeep_m,]
      ffi <- ffi[POSkeep_f,]
    }
    
    # print(head(mfi))
    # print(head(ffi))
    # 
    print(nrow(mfi))
    print(nrow(ffi))
    
    if(nrow(mfi) == 0 | nrow(ffi) == 0){
      outdf_i <- data.frame(CHROM = chr,
                            POS = 0,
                            SITE = paste0("chr",chr,":0"),
                            MALT = 100,
                            MREF = 100,
                            FALT = 100,
                            FREF = 100)
      # return(outdf_i)
    }
    
    # print(length(which(duplicated(mfi$POS))))
    # print(length(which(duplicated(ffi$POS))))
    # 
    # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
    # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
    
    # print("Filtering tables")
    AN0 <- which(mfi$AN != 0 & ffi$AN != 0)
    if(length(AN0) > 0){
      mfi <- mfi[AN0,]
      ffi <- ffi[AN0,]
    }
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    mfi$AF <- mfi$AC/mfi$AN
    ffi$AF <- ffi$AC/ffi$AN
    
  }else{
    # print("Reading in male table")
    mfi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Reading in female table")
    ffi <- vroom(paste0("UKB/WGS/chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Filtering tables")
    mfi <- mfi[-grep(",",mfi$ALT),]
    ffi <- ffi[-grep(",",ffi$ALT),]
    
    mfi$POS <- as.numeric(mfi$POS)
    ffi$POS <- as.numeric(ffi$POS)
    
    # print(head(KasTab_i$BP))
    # print(head(mfi$POS))
    # print(head(ffi$POS))
    # print(length(which(mfi$POS %in% KasTab_i$BP)))
    
    # print(head(mfi))
    # print(head(ffi))
    
    AN0 <- which(mfi$AN != 0 & ffi$AN != 0)
    mfi <- mfi[AN0,]
    ffi <- ffi[AN0,]
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    mfi$AF <- mfi$AC/mfi$AN
    ffi$AF <- ffi$AC/ffi$AN
    
  }
  
  UKBtab <- data.frame(POS = mfi$POS,
                       REF = mfi$REF,
                       ALT = mfi$ALT,
                       MAC = mfi$AC,
                       FAC = ffi$AC,
                       MAN = mfi$AN,
                       FAN = ffi$AN,
                       MAF = mfi$AF,
                       FAF = ffi$AF)
  
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  
  return(chitab_UKB[which(UKBtab$POS == pos),])
  
}

get_chisq_tab(1,864757)

#### DEPRECATED CODE ####
getClosestSNPs <- function(chr,pos){
  Kasimatis_tab_VU_i <- Kasimatis_tab_VU[which(Kasimatis_tab_VU$CHR == chr),]
  closestpos <- which.min(abs(Kasimatis_tab_VU_i$BP - pos))
  # print(Kasimatis_tab_VU_i[(closestpos-5):(closestpos+5),])
  
  closestlogP <- Kasimatis_tab_VU_i$logP[closestpos]
  
  return(closestlogP)
}

# getClosestSNPs(7,148372326)

FocalLoci <- read.table("C:/Users/mattj/Desktop/UTA/HumanSperm/LRdups/FocalSNPs_loc_LRdups.txt",
                        header = TRUE)

SNP_P <- c()
SNP_quantile <- c()

for(i in 1:nrow(FocalLoci)){
  for(j in 3:5){
    print(paste0(FocalLoci$Gene[i]," ",FocalLoci$Chr[i],":",FocalLoci[i,j]))
    closesti <- getClosestSNPs(FocalLoci$Chr[i],FocalLoci[i,j])
    print(length(which(Kasimatis_tab_VU$logP >= max(closesti)))/length(Kasimatis_tab_VU$logP))
    SNP_P <- c(SNP_P,max(closesti))
    SNP_quantile <- c(SNP_quantile,
                      length(which(Kasimatis_tab_VU$logP >= max(closesti)))/length(Kasimatis_tab_VU$logP))
  }
}

for(i in 1:nrow(FocalLoci)){
  print(paste0(FocalLoci$Gene[i]," ",FocalLoci$Chr[i],":",mean(as.numeric(FocalLoci[i,3:5]))))
  closesti <- getClosestSNPs(FocalLoci$Chr[i],mean(as.numeric(FocalLoci[i,3:5])))
  print(closesti)
  print(length(which(Kasimatis_tab_VU$logP >= max(closesti)))/length(Kasimatis_tab_VU$logP))
  SNP_P <- c(SNP_P,max(closesti))
  SNP_quantile <- c(SNP_quantile,
                    length(which(Kasimatis_tab_VU$logP >= max(closesti)))/length(Kasimatis_tab_VU$logP))
}

for(i in 1:nrow(FocalLoci)){
  print(paste0(FocalLoci$Gene[i]," ",FocalLoci$Chr[i],":",mean(as.numeric(FocalLoci[i,3:5]))))
  closesti <- getClosestSNPs(FocalLoci$Chr[i],mean(as.numeric(FocalLoci[i,3:5])))
  print(closesti)
  print(length(which(Kasimatis_tab_UKB$logP >= max(closesti)))/length(Kasimatis_tab_UKB$logP))
  SNP_P <- c(SNP_P,max(closesti))
  SNP_quantile <- c(SNP_quantile,
                    length(which(Kasimatis_tab_UKB$logP >= max(closesti)))/length(Kasimatis_tab_UKB$logP))
}

hist(Kasimatis_tab_VU$logP[which(Kasimatis_tab_VU$logP <= 3)],
     breaks = 20,xlab = expression(-log[10]*"(p-value) in Kasimatis"),
     main = expression("Histogram of "*-log[10]*"(p-values) in Kasimatis"))
abline(v = SNP_P,col = "red")

plot(c(0,1),c(0,0),type = "l",xlab = "Kasimatis p-value quantile",ylab = "")
points(SNP_quantile,rep(0,length(SNP_quantile)),col = "red",pch = 16)
abline(v = 0.05,col = "blue",lty = "dotted")

Kas_plotdf <- data.frame(gene = c(rep("CNTNAP2",3),
                                  rep("LAMA2",3),
                                  rep("RUNX1",3),
                                  rep("SVEP1",3),
                                  rep("PTPRM",3),
                                  rep("DCC",3),
                                  rep("DLG2",3),
                                  rep("DPEP2",3),
                                  rep("GRID2",3),
                                  rep("ANKRD36",3),
                                  rep("ANKRD36C",3),
                                  rep("DUS2",3)),
                         Pval_Quant = SNP_quantile * 100,
                         Pval = SNP_P,
                         database = rep(c("gnomAD","UKB","AoU"),12))

ggplot(Kas_plotdf,aes(x = Pval_Quant,y = gene)) + geom_point(aes(color = factor(database))) +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") +
  xlim(0,max(Kas_plotdf$Pval_Quant)) + scale_color_manual(values = c("gnomAD" = "navyblue",
                                            "UKB" = "darkgreen",
                                            "AoU" = "purple"),
                                 name = "Lead SNP in current study") +
  theme_classic() + labs(x = "Kasimatis p-value quantile",y = "Gene") +
  ggtitle("Quantiles of Kasimatis BioVU P-values for\nSites Near Lead SNPs in Current Study")

# UKB
  
Kasimatis_tab_UKB <- read.table("Kasimatis_FileS12_best_blatscore_xy_hit_length_filtered_uk_gwas.tsv",
                            header = TRUE,fill = TRUE)

Kasimatis_tab$logP <- -log(Kasimatis_tab$P,base = 10)

getClosestSNPs <- function(chr,pos){
  Kasimatis_tab_i <- Kasimatis_tab[which(Kasimatis_tab$CHR == chr),]
  closestpos <- which.min(abs(Kasimatis_tab_i$BP - pos))
  # print(Kasimatis_tab_i[(closestpos-5):(closestpos+5),])
  
  closestlogP <- Kasimatis_tab_i$logP[(closestpos-10):(closestpos+10)]
  
  return(closestlogP)
}

# getClosestSNPs(7,148372326)

FocalLoci <- read.table("C:/Users/mattj/Desktop/UTA/HumanSperm/LRdups/FocalSNPs_loc_LRdups.txt",
                        header = TRUE)

SNP_P <- c()
SNP_quantile <- c()

for(i in 1:nrow(FocalLoci)){
  for(j in 3:5){
    print(paste0(FocalLoci$Gene[i]," ",FocalLoci$Chr[i],":",FocalLoci[i,j]))
    closesti <- getClosestSNPs(FocalLoci$Chr[i],FocalLoci[i,j])
    print(length(which(Kasimatis_tab$logP >= max(closesti)))/length(Kasimatis_tab$logP))
    SNP_P <- c(SNP_P,max(closesti))
    SNP_quantile <- c(SNP_quantile,
                      length(which(Kasimatis_tab$logP >= max(closesti)))/length(Kasimatis_tab$logP))
  }
}

hist(Kasimatis_tab$logP[which(Kasimatis_tab$logP <= 3)],
     breaks = 20,xlab = expression(-log[10]*"(p-value) in Kasimatis"),
     main = expression("Histogram of "*-log[10]*"(p-values) in Kasimatis"))
abline(v = SNP_P,col = "red")

plot(c(0,1),c(0,0),type = "l",xlab = "Kasimatis p-value quantile",ylab = "")
points(SNP_quantile,rep(0,length(SNP_quantile)),col = "red",pch = 16)
abline(v = 0.05,col = "blue",lty = "dotted")

Kas_plotdf <- data.frame(gene = c(rep("CNTNAP2",3),
                                  rep("LAMA2",3),
                                  rep("RUNX1",3),
                                  rep("SVEP1",3),
                                  rep("PTPRM",3),
                                  rep("DCC",3),
                                  rep("DLG2",3),
                                  rep("DPEP2",3),
                                  rep("GRID2",3),
                                  rep("ANKRD36",3),
                                  rep("ANKRD36C",3),
                                  rep("DUS2",3)),
                         Pval_Quant = SNP_quantile*100,
                         Pval = SNP_P,
                         database = rep(c("gnomAD","UKB","AoU"),12))

ggplot(Kas_plotdf,aes(x = Pval_Quant,y = gene))  +
  geom_vline(xintercept = 5,lty = "dashed",color = "red") +
  geom_point(aes(color = factor(database))) +
  xlim(0,max(Kas_plotdf$Pval_Quant)) + scale_color_manual(values = c("gnomAD" = "navyblue",
                                            "UKB" = "darkgreen",
                                            "AoU" = "purple"),
                                 name = "Lead SNP in current study") +
  theme_classic() + labs(x = "Kasimatis p-value quantile",y = "Gene") +
  ggtitle("Quantiles of Kasimatis UKB P-values for\nSites Near Lead SNPs in Current Study")
