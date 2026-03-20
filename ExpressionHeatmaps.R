# Expression analysis

#### Set up ####

library(vroom)
library(dplyr)
library(ggplot2)

# Get ENSEMBL codes for genes of interest
# UKB_gnomAD overlapping
EnsemblCodes39 <- vroom("Ensembl_List_39.csv")

# All overlapping
EnsemblCodes <- vroom("Ensembl_List.csv")

#### Protein expression comparison ####
proteinexpression <- vroom("Expression/normal_ihc_data.tsv",delim = "\t")

proteinexpression <- proteinexpression[which(proteinexpression$Gene %in% EnsemblCodes$converted_alias),]

proteinexpression <- proteinexpression[-which(proteinexpression$Tissue == "N/A"),]

proteinexpression$Level <- factor(proteinexpression$Level,
                                  levels = c("N/A","Not detected","Low","Medium","High"))
proteinexpression$Tissue <- factor(proteinexpression$Tissue,
                                   levels = c("Skin",
                                              "Nasopharynx","Lung","Bronchus",
                                              "Pancreas",
                                              "Salivary gland","Oral mucosa","Esophagus",
                                              "Stomach","Small intestine","Rectum","Duodenum","Colon",
                                              "Liver","Gallbladder",
                                              "Urinary bladder","Kidney",
                                              "Smooth muscle","Skeletal muscle","Heart muscle",
                                              "Soft tissue","Adipose tissue",
                                              "Tonsil","Spleen","Lymph node","Bone marrow","Appendix",
                                              "Thyroid gland","Parathyroid gland","Adrenal gland",
                                              "Hippocampus","Cerebral cortex","Cerebellum","Caudate",
                                              "Vagina","Placenta","Ovary","Fallopian tube","Endometrium","Cervix","Breast",
                                              "Testis","Seminal vesicle","Prostate","Epididymis"))
proteinexpression$`Gene name` <- factor(proteinexpression$`Gene name`,
                                        levels = c("LNPK","GLDN","WDR91","CMA1","TYRP1",
                                                   "RUNX1","KCNJ18","ADRA1B","UBASH3B","LAMA2","WSB1","RPIA","ZNF37A","GSDMC",
                                                   "GRID2","LPIN1","CPN1","ANKRD36","ANKRD36C","TPTE",
                                                   "BNIP2",
                                                   "RP11-812E19.9","RGPD2","ZNF716"))

protplot <- ggplot(data = proteinexpression,aes(x = `Gene name`,y = Tissue,fill = Level)) +
  geom_tile() + scale_fill_manual(values = c("black","darkblue","violet","red")) +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1))

#### RNA expression ####

RNAexpression <- vroom("Expression/rna_tissue_consensus.tsv",delim = "\t")

RNAexpression <- RNAexpression[which(RNAexpression$Gene %in% EnsemblCodes$converted_alias),]

# RNAexpression <- RNAexpression[-which(RNAexpression$Tissue == "N/A"),]

# RNAexpression$Level <- factor(RNAexpression$Level,
#                                   levels = c("N/A","Not detected","Low","Medium","High"))
RNAexpression$Tissue <- factor(RNAexpression$Tissue,
                                   levels = c("skin",
                                              "lung",
                                              "pancreas",
                                              "tongue","salivary gland","esophagus",
                                              "stomach","small intestine","rectum","duodenum","colon",
                                              "liver","gallbladder",
                                              "urinary bladder","kidney",
                                              "smooth muscle","skeletal muscle","heart muscle",
                                              "adipose tissue",
                                              "tonsil","thymus","spleen","lymph node","bone marrow","appendix",
                                              "thyroid gland","pituitary gland","parathyroid gland","adrenal gland",
                                              "retina",
                                              "spinal cord","midbrain","hypothalamus","hippocampal formation","choroid plexus","cerebral cortex","cerebellum","basal ganglia","amygdala",
                                              "vagina","placenta","ovary","fallopian tube","endometrium","cervix","breast",
                                              "testis","seminal vesicle","prostate","epididymis"))

RNAtissues <- vroom("Expression/rna_tissue_consensus_tissues.tsv")

RNAexpressionOrgan <- data.frame(Gene = rep(NA,23*15),
                                 GeneName = rep(NA,23*15),
                                 Organ = rep(NA,23*15),
                                 TPMavg = rep(NA,23*15))

for(i in 1:23){
  RNAexpressionOrgan$Gene[seq((i-1)*15 + 1,i*15)] <- unique(RNAexpression$Gene)[i]
  RNAexpressionOrgan$GeneName[seq((i-1)*15 + 1,i*15)] <- unique(RNAexpression$`Gene name`)[i]
}

for(i in 1:23){
  RNAexpressionOrgan$Organ[seq((i-1)*15 + 1,i*15)] <- unique(RNAtissues$Organ)
}

for(i in 1:nrow(RNAexpressionOrgan)){
  organ_i <- RNAexpressionOrgan$Organ[i]
  gene_i <- RNAexpressionOrgan$Gene[i]
  
  RNAexpressionOrgan$TPMavg[i] <- mean(RNAexpression$nTPM[which(RNAexpression$Gene == gene_i &
                                                                  RNAexpression$Tissue %in% RNAtissues$Tissue[which(RNAtissues$Organ == organ_i)])])
}

RNAexpression$`Gene name` <- factor(RNAexpression$`Gene name`,
                                        levels = c("LNPK","GLDN","WDR91","CMA1","TYRP1",
                                                   "RUNX1","KCNJ18","ADRA1B","UBASH3B","LAMA2","WSB1","RPIA","ZNF37A","GSDMC",
                                                   "GRID2","LPIN1","CPN1","ANKRD36","ANKRD36C","TPTE",
                                                   "BNIP2",
                                                   "RP11-812E19.9","RGPD2","ZNF716"))

RNAexpression$TPMscaled <- NA

for(i in 1:nrow(RNAexpression)){
  RNAexpression$TPMscaled[i] <- RNAexpression$nTPM[i]/mean(RNAexpression$nTPM[which(RNAexpression$Gene == RNAexpression$Gene[i] &
                                                                                      RNAexpression$Tissue != RNAexpression$Tissue[i])])
}

for(i in 1:nrow(RNAexpression)){
  RNAexpression$TPMscaled[i] <- RNAexpression$TPMscaled[i]/mean(RNAexpression$TPMscaled[which(RNAexpression$Gene == RNAexpression$Gene[i])])
}

RNAexpressionOrgan$TPMscaled <- NA

for(i in 1:nrow(RNAexpressionOrgan)){
  RNAexpressionOrgan$TPMscaled[i] <- RNAexpressionOrgan$TPMavg[i]/mean(RNAexpressionOrgan$TPMavg[which(RNAexpressionOrgan$Gene == RNAexpressionOrgan$Gene[i])])
}

RNAexpressionOrgan$TPMenriched <- NA

for(i in 1:nrow(RNAexpressionOrgan)){
  RNAexpressionOrgan$TPMenriched[i] <- RNAexpressionOrgan$TPMavg[i]/mean(RNAexpressionOrgan$TPMavg[which(RNAexpressionOrgan$Gene == RNAexpressionOrgan$Gene[i] &
                                                                                                               RNAexpressionOrgan$Organ != RNAexpressionOrgan$Organ[i])])
}

for(i in 1:nrow(RNAexpressionOrgan)){
  RNAexpressionOrgan$TPMenriched[i] <- RNAexpressionOrgan$TPMenriched[i]/mean(RNAexpressionOrgan$TPMenriched[which(RNAexpressionOrgan$Gene == RNAexpressionOrgan$Gene[i])])
}

RNAexpression$TPMscaledtis <- NA

for(i in 1:nrow(RNAexpression)){
  RNAexpression$TPMscaledtis[i] <- RNAexpression$nTPM[i]/mean(RNAexpression$nTPM[which(RNAexpression$Tissue == RNAexpression$Tissue[i] &
                                                                                      RNAexpression$Gene != RNAexpression$Gene[i])])
}

# for(i in 1:nrow(RNAexpression)){
#   RNAexpression$TPMscaledtis[i] <- RNAexpression$TPMscaled[i]/mean(RNAexpression$TPMscaled[which(RNAexpression$Gene == RNAexpression$Gene[i])])
# }

RNAexpressionOrgan$TPMscaledtis <- NA

for(i in 1:nrow(RNAexpressionOrgan)){
  RNAexpressionOrgan$TPMscaledtis[i] <- RNAexpressionOrgan$TPMavg[i]/mean(RNAexpressionOrgan$TPMavg[which(RNAexpressionOrgan$Organ == RNAexpressionOrgan$Organ[i])])
}

for(i in 1:nrow(RNAexpressionOrgan)){
  RNAexpressionOrgan$TPMscaleddoub[i] <- RNAexpressionOrgan$TPMscaledtis[i]/mean(RNAexpressionOrgan$TPMscaledtis[which(RNAexpressionOrgan$Gene == RNAexpressionOrgan$Gene[i] &
                                                                                                                        RNAexpressionOrgan$Organ != RNAexpressionOrgan$Organ[i])])
}

for(i in 1:nrow(RNAexpressionOrgan)){
  RNAexpressionOrgan$TPMscaleddoub[i] <- RNAexpressionOrgan$TPMscaleddoub[i]/mean(RNAexpressionOrgan$TPMscaleddoub[which(RNAexpressionOrgan$Gene == RNAexpressionOrgan$Gene[i])])
}

# for(i in 1:nrow(RNAexpressionOrgan)){
#   RNAexpressionOrgan$TPMscaledtis[i] <- RNAexpressionOrgan$TPMscaled[i]/mean(RNAexpressionOrgan$TPMscaled[which(RNAexpressionOrgan$Gene == RNAexpressionOrgan$Gene[i])])
# }



RNAexpressionOrgan$GeneName <- factor(RNAexpressionOrgan$GeneName,
                                      levels = c("GLDN","WDR91","CMA1","TYRP1",
                                                 "RUNX1","KCNJ18","ADRA1B","UBASH3B","LAMA2","WSB1","RPIA","ZNF37A","GSDMC",
                                                 "LNPK","GRID2","LPIN1","CPN1","ANKRD36","ANKRD36C","TPTE",
                                                 "BNIP2",
                                                 "RP11-812E19.9","RGPD2","ZNF716"))


protplot_unscaled <- ggplot(data = RNAexpression,aes(x = `Gene name`,y = Tissue,fill = nTPM)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "TPM"))

protplot_unscaled

protplot <- ggplot(data = RNAexpression,aes(x = `Gene name`,y = Tissue,fill = TPMscaled)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "Scaled Expression Enrichment"))

protplot

protplot_tisscaled <- ggplot(data = RNAexpression,aes(y = `Gene name`,x = Tissue,fill = TPMscaledtis)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "Scaled Expression Enrichment"))

protplot_tisscaled

protplotorgan_unscaled <- ggplot(data = RNAexpressionOrgan,aes(y = GeneName,x = Organ,fill = TPMavg)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "Avg TPM")) +
  geom_vline(xintercept = c(9.5,10.5),
            color = "darkgrey",linewidth = 0.5) +
  geom_hline(yintercept = c(5.5,13.5,20.5,21.5),
            color = "darkgrey",linewidth = 0.5) +
  # annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 0.5,ymax = 1.5,
  #          fill = NA,color = "green",linewidth = 1) +
  annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 13.5,ymax = 20.5,
           fill = NA,color = "black",linewidth = 1) +
  annotate("text",x = 0.5,y = 5.5,hjust = 0,vjust = 1,
           label = "Fetal development and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 13.5,hjust = 0,vjust = 1,
           label = "Post-natal disease and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 20.5,hjust = 0,vjust = 1,
           label = "Spermatogenesis and fertility",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 21.5,hjust = 0,vjust = 1,
           label = "Neurology and behavior",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 23.5,hjust = 0,vjust = 1,
           label = "None",color = "black",
           size = 3) +
  ggtitle("Enrichment of expression across organ systems\nfor genes of interest") +
  ylab("Genes")

protplotorgan_unscaled
ggsave("Expression/RNAplot_organs_unscaled.png",plot = protplotorgan_unscaled,
       width = 6,height = 10,units = "in",dpi = 300)

protplotorgan_scaled <- ggplot(data = RNAexpressionOrgan,aes(y = GeneName,x = Organ,fill = TPMscaled)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "Scaled avg TPM")) +
  geom_vline(xintercept = c(9.5,10.5),
             color = "darkgrey",linewidth = 0.5) +
  geom_hline(yintercept = c(5.5,13.5,20.5,21.5),
             color = "darkgrey",linewidth = 0.5) +
  # annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 0.5,ymax = 1.5,
  #          fill = NA,color = "green",linewidth = 1) +
  annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 13.5,ymax = 20.5,
           fill = NA,color = "black",linewidth = 1) +
  annotate("text",x = 0.5,y = 5.5,hjust = 0,vjust = 1,
           label = "Fetal development and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 13.5,hjust = 0,vjust = 1,
           label = "Post-natal disease and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 20.5,hjust = 0,vjust = 1,
           label = "Spermatogenesis and fertility",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 21.5,hjust = 0,vjust = 1,
           label = "Neurology and behavior",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 23.5,hjust = 0,vjust = 1,
           label = "None",color = "black",
           size = 3) +
  ggtitle("Enrichment of expression across organ systems\nfor genes of interest") +
  ylab("Genes")

protplotorgan_scaled
ggsave("Expression/RNAplot_organs_scaled_gene.png",plot = protplotorgan_scaled,
       width = 6,height = 10,units = "in",dpi = 300)

protplotorgan_enriched <- ggplot(data = RNAexpressionOrgan,aes(y = GeneName,x = Organ,fill = TPMenriched)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "Scaled Expression Enrichment")) +
  geom_vline(xintercept = c(9.5,10.5),
             color = "darkgrey",linewidth = 0.5) +
  geom_hline(yintercept = c(5.5,13.5,20.5,21.5),
             color = "darkgrey",linewidth = 0.5) +
  # annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 0.5,ymax = 1.5,
  #          fill = NA,color = "green",linewidth = 1) +
  annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 13.5,ymax = 20.5,
           fill = NA,color = "black",linewidth = 1) +
  annotate("text",x = 0.5,y = 5.5,hjust = 0,vjust = 1,
           label = "Fetal development and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 13.5,hjust = 0,vjust = 1,
           label = "Post-natal disease and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 20.5,hjust = 0,vjust = 1,
           label = "Spermatogenesis and fertility",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 21.5,hjust = 0,vjust = 1,
           label = "Neurology and behavior",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 23.5,hjust = 0,vjust = 1,
           label = "None",color = "black",
           size = 3) +
  ggtitle("Enrichment of expression across organ systems\nfor genes of interest") +
  ylab("Genes")

protplotorgan_enriched
ggsave("Expression/RNAplot_organs_enriched.png",plot = protplotorgan_enriched,
       width = 6,height = 10,units = "in",dpi = 300)

protplotorgan_scaled_tis <- ggplot(data = RNAexpressionOrgan,aes(y = GeneName,x = Organ,fill = TPMscaledtis)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "Scaled Expression Enrichment")) +
  geom_vline(xintercept = c(9.5,10.5),
             color = "darkgrey",linewidth = 0.5) +
  geom_hline(yintercept = c(5.5,13.5,20.5,21.5),
             color = "darkgrey",linewidth = 0.5) +
  # annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 0.5,ymax = 1.5,
  #          fill = NA,color = "green",linewidth = 1) +
  annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 13.5,ymax = 20.5,
           fill = NA,color = "black",linewidth = 1) +
  annotate("text",x = 0.5,y = 5.5,hjust = 0,vjust = 1,
           label = "Fetal development and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 13.5,hjust = 0,vjust = 1,
           label = "Post-natal disease and viability",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 20.5,hjust = 0,vjust = 1,
           label = "Spermatogenesis and fertility",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 21.5,hjust = 0,vjust = 1,
           label = "Neurology and behavior",color = "black",
           size = 3) +
  annotate("text",x = 0.5,y = 23.5,hjust = 0,vjust = 1,
           label = "None",color = "black",
           size = 3) +
  ggtitle("Enrichment of expression across organ systems\nfor genes of interest") +
  ylab("Genes")

protplotorgan_scaled_tis
ggsave("Expression/RNAplot_organs_scaled_tis.png",plot = protplotorgan_scaled_tis,
       width = 6,height = 10,units = "in",dpi = 300)

protplotorgan_doubscaled <- ggplot(data = RNAexpressionOrgan,aes(y = GeneName,x = Organ,fill = TPMscaleddoub)) +
  geom_tile() +
  theme(axis.text.x = element_text(angle = 90,vjust = 0.5,hjust = 1),
        legend.position = "top") +
  scale_fill_gradient(low = "grey",high = "red") +
  guides(fill = guide_colorbar(title = "Scaled Expression Enrichment")) +
  geom_vline(xintercept = c(9.5,10.5),
             color = "darkgrey",linewidth = 0.5) +
  geom_hline(yintercept = c(5.5,13.5,20.5,21.5),
             color = "darkgrey",linewidth = 0.5) +
  # annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 0.5,ymax = 1.5,
  #          fill = NA,color = "green",linewidth = 1) +
  annotate("rect",xmin = 9.5,xmax = 10.5,ymin = 13.5,ymax = 20.5,
           fill = NA,color = "black",linewidth = 1)

protplotorgan_doubscaled

ggsave("Expression/RNAplot_organs_scaled_double.png",plot = protplotorgan_doubscaled,
       width = 6,height = 10,units = "in",dpi = 300)
