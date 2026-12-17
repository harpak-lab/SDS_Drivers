# Get Disease Enrichment Bar Graphs

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/FINAL/Revision/")

WebG_disgenet <- read.table("./DiseaseEnrichment/enrichment_results_wg_result1779125246.txt",
                            header = TRUE,sep = "\t")
WebG_OMIM <- read.table("./DiseaseEnrichment/enrichment_results_wg_result1779125342.txt",
                        header = TRUE,sep = "\t")

Enrichr_Orphanet <- read.table("./DiseaseEnrichment/Orphanet_Augmented_2021_table.txt",
                               header = TRUE,sep = "\t",quote = "")[1:10,]
Enrichr_OMIM <- read.table("./DiseaseEnrichment/OMIM_Disease_table.txt",
                           header = TRUE,sep = "\t",quote = "")

WebG_disgenet$Disease <- tolower(WebG_disgenet$description)
WebG_disgenet$Disease[which(WebG_disgenet$Disease == "malignant neoplasm of esophagus")] <- "esophageal cancer"
WebG_disgenet$Disease[which(WebG_disgenet$Disease == "precursor b-cell lymphoblastic leukemia-lymphoma")] <- "leukemia"
WebG_disgenet$Disease <- factor(WebG_disgenet$Disease,
                                levels = rev(WebG_disgenet$Disease))

WebG_OMIM$Disease <- c("esophageal cancer","leukemia","colorectal cancer")
WebG_OMIM$Disease <- factor(WebG_OMIM$Disease,
                            levels = rev(WebG_OMIM$Disease))

Enrichr_Orphanet$Disease <- c("muscular dystrophy in females","muscular dystrophy",
                              "brachydactyly-arterial hypertension syndrome",
                              "immunodeficiency with factor H",
                              "craniometaphyseal dysplasia",
                              "familial calcium pyrophosphate deposition",
                              "Ellis Van Creveld syndrome",
                              "age-related macular degeneration",
                              "autism","Joubert syndrome")

Enrichr_OMIM$Disease <- factor(Enrichr_OMIM$Term,levels = rev(Enrichr_OMIM$Term))

Enrichr_Orphanet$Disease <- factor(Enrichr_Orphanet$Disease,
                                   levels = rev(Enrichr_Orphanet$Disease))

library(ggplot2)

ggplot(WebG_disgenet,aes(x = Disease,y = -log(pValue,base = 10))) +
  geom_bar(stat = "identity") + coord_flip()

ggplot(WebG_OMIM,aes(x = Disease,y = -log(pValue,base = 10))) +
  geom_bar(stat = "identity") + coord_flip()

ggplot(Enrichr_Orphanet,aes(x = Disease,y = -log(P.value,base = 10))) +
  geom_bar(stat = "identity") + coord_flip()

ggplot(Enrichr_OMIM,aes(x = Disease,y = -log(P.value,base = 10))) +
  geom_bar(stat = "identity") + coord_flip()

# Combined Final Plot

plotdf <- data.frame(Disease = union(WebG_disgenet$Disease,
                                     union(WebG_OMIM$Disease,
                                           union(Enrichr_Orphanet$Disease,
                                                 Enrichr_OMIM$Disease))),
                     WebG_disgenet = 1,
                     WebG_OMIM = 1,
                     Enrichr_Orphanet = 1,
                     Enrichr_OMIM = 1)

for(d in 1:length(plotdf$Disease)){
  print(plotdf$Disease[d])
  if(plotdf$Disease[d] %in% WebG_disgenet$Disease){
    plotdf[d,2] <- WebG_disgenet$pValue[which(WebG_disgenet$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% WebG_OMIM$Disease){
    plotdf[d,3] <- WebG_OMIM$pValue[which(WebG_OMIM$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% Enrichr_Orphanet$Disease){
    plotdf[d,4] <- Enrichr_Orphanet$P.value[which(Enrichr_Orphanet$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% Enrichr_OMIM$Disease){
    plotdf[d,5] <- Enrichr_OMIM$P.value[which(Enrichr_OMIM$Disease == plotdf$Disease[d])]
  }
}

plotdf$OrderCol <- plotdf[,2]*plotdf[,3]*plotdf[,4]*plotdf[,5]

plotdf <- plotdf[order(plotdf$OrderCol),]

plotdf$Disease <- factor(plotdf$Disease,levels = rev(plotdf$Disease))

ggplot(plotdf) +
  geom_bar(aes(x = Disease,y = -log(WebG_disgenet,base = 10),fill = "WebG disgenet"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(WebG_OMIM,base = 10),fill = "WebG OMIM"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(Enrichr_Orphanet,base = 10),fill = "Enrichr Orphanet"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(Enrichr_OMIM,base = 10),fill = "Enrichr OMIM"),
           stat = "identity",
           alpha = 0.25) +
  coord_flip() + theme_classic() + labs(y = expression(-log[10]*"(p-value)"),
                                        fill = "Analysis Method\nand Database") +
  scale_fill_manual(values = c("green","black","red","blue")) +
  theme(legend.position = "top",legend.justification = "center",
        legend.location = "plot") +
  scale_y_continuous(expand = c(0,0))

# Plot w/ side-by-side bars
plotdf2 <- data.frame(Disease = rep(plotdf$Disease,4),
                      pval = c(plotdf$WebG_disgenet,plotdf$WebG_OMIM,
                               plotdf$Enrichr_Orphanet,plotdf$Enrichr_OMIM),
                      database = c(rep("WebG disgenet",length(plotdf$Disease)),
                                   rep("WebG OMIM",length(plotdf$Disease)),
                                   rep("Enrichr Orphanet",length(plotdf$Disease)),
                                   rep("Enrichr OMIM",length(plotdf$Disease))))

ggplot(plotdf2,aes(x = Disease,y = pval,fill = database)) +
  geom_bar(stat = "identity",width = 1,position = "dodge") +
  coord_flip() + theme_classic() +
  labs(y = expression(-log[10]*"(p-value)"),
       fill = "Analysis Tool\nand Database") +
  scale_fill_manual(values = c("lightgreen","grey","orange","skyblue")) +
  theme(legend.position = "top",legend.justification = "center",
        legend.location = "plot") +
  scale_y_continuous(trans = c("log10","reverse"),expand = c(0,0),guide = "axis_logticks")

# Ordered List Enrichment
# Using gnomAD and UKB

chr <- 1
chisqdf <- read.table(paste0("C:/Users/mattj/Desktop/UTA/HumanSperm/LRdups/NEW_pvals_annotations_LRdups.chr",chr,".txt"),
                      header = TRUE)
for(chr in 2:22){
  chisqdf_i <- read.table(paste0("C:/Users/mattj/Desktop/UTA/HumanSperm/LRdups/NEW_pvals_annotations_LRdups.chr",chr,".txt"),
                          header = TRUE)
  chisqdf <- rbind(chisqdf,chisqdf_i)
}

chisqdf <- chisqdf[-which(is.na(chisqdf$PROMMAX_gnomAD)),]
chisqdf$MAX_Combined <- chisqdf$MAX_gnomAD + chisqdf$MAX_UKB

sorted_gnomAD <- data.frame(name = chisqdf$Gene[order(chisqdf$MAX_gnomAD,decreasing = TRUE)],
                            score = sort(chisqdf$MAX_gnomAD,decreasing = TRUE))
sorted_UKB <- data.frame(name = chisqdf$Gene[order(chisqdf$MAX_UKB,decreasing = TRUE)],
                         score = sort(chisqdf$MAX_UKB,decreasing = TRUE))

sorted_Combined <- data.frame(name = chisqdf$Gene[order(chisqdf$MAX_Combined,decreasing = TRUE)],
                         score = sort(chisqdf$MAX_Combined,decreasing = TRUE))

sorted_gnomAD_enrichr <- sorted_gnomAD
sorted_gnomAD_enrichr$score <- format(sorted_gnomAD_enrichr$score/max(sorted_gnomAD_enrichr$score),scientific = FALSE)
sorted_UKB_enrichr <- sorted_UKB
sorted_UKB_enrichr$score <- format(sorted_UKB_enrichr$score/max(sorted_UKB_enrichr$score),scientific = FALSE)
sorted_Combined_enrichr <- sorted_Combined
sorted_Combined_enrichr$score <- format(sorted_Combined_enrichr$score/max(sorted_Combined_enrichr$score),scientific = FALSE)


write.table(sorted_gnomAD_enrichr,"Sorted_gnomAD_scores_enrichr.txt",
            quote = FALSE,row.names = FALSE,col.names = FALSE,sep = ", ")
write.table(sorted_UKB_enrichr,"Sorted_UKB_scores_enrichr.txt",
            quote = FALSE,row.names = FALSE,col.names = FALSE,sep = ", ")
write.table(sorted_UKB_enrichr,"Sorted_Combined_scores_enrichr.txt",
            quote = FALSE,row.names = FALSE,col.names = FALSE,sep = ", ")

# Include ranked list

WebG_disgenet_sorted <- read.table("./DiseaseEnrichment/enrichment_results_wg_result1779298093.txt",
                                   sep = "\t",header = TRUE)
WebG_disgenet_sorted <- WebG_disgenet_sorted[which(WebG_disgenet_sorted$pValue <= 0.05 &
                                                     WebG_disgenet_sorted$normalizedEnrichmentScore > 0),]
WebG_disgenet_sorted$Disease <- tolower(WebG_disgenet_sorted$description)

WebG_OMIM_sorted <- read.table("./DiseaseEnrichment/enrichment_results_wg_result1779311672.txt",
                                   sep = "\t",header = TRUE)
WebG_OMIM_sorted <- WebG_OMIM_sorted[which(WebG_OMIM_sorted$pValue <= 0.05 &
                                                     WebG_OMIM_sorted$normalizedEnrichmentScore > 0),]
WebG_OMIM_sorted$Disease <- c("lung cancer","liver cancer",
                              "Alzheimer disease",
                              "leukemia","colorectal cancer","prostate cancer",
                              "esophageal cancer")

#### All Final Plot ####

plotdf <- data.frame(Disease = union(WebG_disgenet$Disease,
                                     union(WebG_OMIM$Disease,
                                           union(Enrichr_Orphanet$Disease,
                                                 union(Enrichr_OMIM$Disease,
                                                       union(WebG_disgenet_sorted$Disease,
                                                             WebG_OMIM_sorted$Disease))))),
                     WebG_disgenet = 1,
                     WebG_OMIM = 1,
                     Enrichr_Orphanet = 1,
                     Enrichr_OMIM = 1,
                     WebG_disgenet_sorted = 1,
                     WebG_OMIM_sorted = 1)

for(d in 1:length(plotdf$Disease)){
  print(plotdf$Disease[d])
  if(plotdf$Disease[d] %in% WebG_disgenet$Disease){
    plotdf[d,2] <- WebG_disgenet$pValue[which(WebG_disgenet$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% WebG_OMIM$Disease){
    plotdf[d,3] <- WebG_OMIM$pValue[which(WebG_OMIM$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% Enrichr_Orphanet$Disease){
    plotdf[d,4] <- Enrichr_Orphanet$P.value[which(Enrichr_Orphanet$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% Enrichr_OMIM$Disease){
    plotdf[d,5] <- Enrichr_OMIM$P.value[which(Enrichr_OMIM$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% WebG_disgenet_sorted$Disease){
    plotdf[d,6] <- WebG_disgenet_sorted$pValue[which(WebG_disgenet_sorted$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% WebG_OMIM_sorted$Disease){
    plotdf[d,7] <- WebG_OMIM_sorted$pValue[which(WebG_OMIM_sorted$Disease == plotdf$Disease[d])]
  }
}

for(d in 1:length(plotdf$Disease)){
  print(plotdf$Disease[d])
  if(plotdf$Disease[d] %in% WebG_disgenet$Disease){
    plotdf[d,2] <- WebG_disgenet$enrichmentRatio[which(WebG_disgenet$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% WebG_OMIM$Disease){
    plotdf[d,3] <- WebG_OMIM$enrichmentRatio[which(WebG_OMIM$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% Enrichr_Orphanet$Disease){
    plotdf[d,4] <- Enrichr_Orphanet$P.value[which(Enrichr_Orphanet$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% Enrichr_OMIM$Disease){
    plotdf[d,5] <- Enrichr_OMIM$P.value[which(Enrichr_OMIM$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% WebG_disgenet_sorted$Disease){
    plotdf[d,6] <- WebG_disgenet_sorted$normalizedEnrichmentScore[which(WebG_disgenet_sorted$Disease == plotdf$Disease[d])]
  }
  if(plotdf$Disease[d] %in% WebG_OMIM_sorted$Disease){
    plotdf[d,7] <- WebG_OMIM_sorted$normalizedEnrichmentScore[which(WebG_OMIM_sorted$Disease == plotdf$Disease[d])]
  }
}


plotdf$OrderCol <- plotdf[,2]*plotdf[,3]*plotdf[,4]*plotdf[,5]*plotdf[,6]*plotdf[,7]

plotdf <- plotdf[order(plotdf$OrderCol),]

plotdf$Disease <- factor(plotdf$Disease,levels = rev(plotdf$Disease))

ggplot(plotdf) +
  geom_bar(aes(x = Disease,y = -log(WebG_disgenet,base = 10),fill = "WebG disgenet"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(WebG_OMIM,base = 10),fill = "WebG OMIM"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(Enrichr_Orphanet,base = 10),fill = "Enrichr Orphanet"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(Enrichr_OMIM,base = 10),fill = "Enrichr OMIM"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(WebG_disgenet_sorted,base = 10),fill = "WebG disgenet (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(WebG_OMIM_sorted,base = 10),fill = "WebG OMIM (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  coord_flip() + theme_classic() + labs(y = expression(-log[10]*"(p-value)"),
                                        fill = "Analysis Method\nand Database") +
  scale_fill_manual(values = c("WebG disgenet" = "blue",
                               "WebG OMIM" = "green",
                               "Enrichr Orphanet" = "red",
                               "Enrichr OMIM" = "orange",
                               "WebG disgenet (sorted)" = "purple",
                               "WebG OMIM (sorted)" = "darkgreen")) +
  theme(legend.position = "top",legend.justification = "center",
        legend.location = "plot") +
  scale_y_continuous(expand = c(0,0))

plotdf_noE <- plotdf[-which(plotdf$WebG_disgenet == 1 &
                              plotdf$WebG_OMIM == 1 &
                              plotdf$WebG_disgenet_sorted == 1 &
                              plotdf$WebG_OMIM_sorted == 1),c(1,2,3,6,7)]

plotdf_noE$Disease <- as.character(plotdf_noE$Disease)

plotdf_noE$OrderCol <- plotdf_noE[,2]*plotdf_noE[,3]*plotdf_noE[,4]*plotdf_noE[,5]
plotdf_noE <- plotdf_noE[order(plotdf_noE$OrderCol),]

plotdf_noE$Disease <- factor(plotdf_noE$Disease,levels = rev(plotdf_noE$Disease))

ggplot(plotdf_noE) +
  geom_bar(aes(x = Disease,y = -log(WebG_disgenet,base = 10),fill = "WebG disgenet"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(WebG_OMIM,base = 10),fill = "WebG OMIM"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(WebG_disgenet_sorted,base = 10),fill = "WebG disgenet (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = -log(WebG_OMIM_sorted,base = 10),fill = "WebG OMIM (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  coord_flip() + theme_classic() + labs(y = expression(-log[10]*"(p-value)"),
                                        fill = "Analysis Method\nand Database") +
  scale_fill_manual(values = c("WebG disgenet" = "blue",
                               "WebG OMIM" = "green",
                               "Enrichr Orphanet" = "red",
                               "Enrichr OMIM" = "orange",
                               "WebG disgenet (sorted)" = "purple",
                               "WebG OMIM (sorted)" = "darkgreen")) +
  theme(legend.position = "top",legend.justification = "center",
        legend.location = "plot") +
  scale_y_continuous(expand = c(0,0))

# Log ticks

ggplot(plotdf_noE) +
  geom_bar(aes(x = Disease,y = WebG_disgenet,fill = "WebG disgenet"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = WebG_OMIM,fill = "WebG OMIM"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = WebG_disgenet_sorted,fill = "WebG disgenet (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = WebG_OMIM_sorted,fill = "WebG OMIM (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  coord_flip() + theme_classic() + labs(y = "(p-value)",
                                        fill = "Analysis Method\nand Database") +
  scale_fill_manual(values = c("WebG disgenet" = "blue",
                               "WebG OMIM" = "green",
                               "Enrichr Orphanet" = "red",
                               "Enrichr OMIM" = "orange",
                               "WebG disgenet (sorted)" = "purple",
                               "WebG OMIM (sorted)" = "darkgreen")) +
  theme_classic() +
  theme(legend.position = "top",legend.justification = "center",
        legend.location = "plot") +
  scale_y_continuous(trans = c("log10","reverse"),expand = c(0,0),guide = "axis_logticks",
                     breaks = c(1,0.1,0.01),
                     labels = c(1,0.1,0.01))

plotdf_noE2 <- data.frame(Disease = rep(plotdf_noE$Disease,4),
                      pval = c(plotdf_noE$WebG_disgenet,plotdf_noE$WebG_OMIM,
                               plotdf_noE$WebG_disgenet_sorted,plotdf_noE$WebG_OMIM_sorted),
                      database = c(rep("WebG disgenet",length(plotdf_noE$Disease)),
                                   rep("WebG OMIM",length(plotdf_noE$Disease)),
                                   rep("WebG disgenet (sorted)",length(plotdf_noE$Disease)),
                                   rep("WebG OMIM (sorted)",length(plotdf_noE$Disease))))
plotdf_noE2$pval[which(plotdf_noE2$pval == 1)] <- 0.05

ggplot(plotdf_noE2,aes(x = Disease,y = pval,fill = database)) +
  # geom_bar(stat = "identity",width = 1,position = "dodge") +
  geom_col(width = 0.8,position = position_dodge(0.8)) +
  # geom_vline(xintercept = seq(0.5,24.5,by = 1),lty = "dotted") +
  coord_flip(ylim = c(0.051,0.005)) + theme_classic() +
  labs(y = "p-value",x = "",
       fill = "Analysis Tool\nand Database") +
  scale_fill_manual(values = c("limegreen","forestgreen","steelblue1","royalblue3")) +
  theme(legend.position = "top",legend.justification = "center",
        legend.location = "plot",plot.margin = unit(c(0,0.5,0.2,0),"cm")) +
  scale_y_continuous(trans = c("log10","reverse"),expand = c(0,0),
                     guide = "axis_logticks")

# Enrichment ratio for effect size
plotdf_noE <- plotdf[-which(plotdf$WebG_disgenet == 1 &
                              plotdf$WebG_OMIM == 1 &
                              plotdf$WebG_disgenet_sorted == 1 &
                              plotdf$WebG_OMIM_sorted == 1),c(1,2,3,6,7)]

plotdf_noE$Disease <- as.character(plotdf_noE$Disease)

plotdf_noE$OrderCol <- plotdf_noE[,2]*plotdf_noE[,3]*plotdf_noE[,4]*plotdf_noE[,5]
plotdf_noE <- plotdf_noE[order(plotdf_noE$OrderCol),]

plotdf_noE$Disease <- factor(plotdf_noE$Disease,levels = plotdf_noE$Disease)

ggplot(plotdf_noE) +
  geom_bar(aes(x = Disease,y = WebG_disgenet,fill = "WebG disgenet"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = WebG_OMIM,fill = "WebG OMIM"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = WebG_disgenet_sorted,fill = "WebG disgenet (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  geom_bar(aes(x = Disease,y = WebG_OMIM_sorted,fill = "WebG OMIM (sorted)"),
           stat = "identity",
           alpha = 0.25) +
  coord_flip() + theme_classic() + labs(y = expression(-log[10]*"(p-value)"),
                                        fill = "Analysis Method\nand Database") +
  scale_fill_manual(values = c("WebG disgenet" = "blue",
                               "WebG OMIM" = "green",
                               "Enrichr Orphanet" = "red",
                               "Enrichr OMIM" = "orange",
                               "WebG disgenet (sorted)" = "purple",
                               "WebG OMIM (sorted)" = "darkgreen")) +
  theme(legend.position = "top",legend.justification = "center",
        legend.location = "plot") +
  scale_y_continuous(expand = c(0,0))

