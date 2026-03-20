# Compare genes to Genoinformative Markers (GIM) from Bhutani et al., 2021
# https://www.science.org/doi/10.1126/science.abb1723

library(vroom)
library(dplyr)

GIMlist <- vroom("human_combined_gimness.tsv")

unique(GIMlist$tier_iiam1)

EnsemblCodes <- vroom("Ensembl_List_NEW.csv")



EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% GIMlist$gene[which(GIMlist$gim_in_iiam1)])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% GIMlist$gene[which(GIMlist$gim_in_iiam2)])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% GIMlist$gene[which(!GIMlist$gim_in_iiam1)])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% GIMlist$gene[which(!GIMlist$gim_in_iiam2)])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% GIMlist$gene[which(is.na(GIMlist$gim_in_iiam1))])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% GIMlist$gene[which(is.na(GIMlist$gim_in_iiam2))])]

cbind(EnsemblCodes[which(EnsemblCodes$converted_alias %in% GIMlist$gene),c(1,2)],
      GIMlist[which(GIMlist$gene %in% EnsemblCodes$converted_alias),c("tier_iiam1","tier_iiam2")])

GIMlist[which(GIMlist$gene %in% EnsemblCodes$converted_alias),c("tier_iiam1","tier_iiam2")]
GIMlist[which(GIMlist$gene %in% EnsemblCodes$converted_alias),c("tier_iiam2")]


humGIM <- vroom("table_s9_human_genoinformativity.csv",delim = ",",skip = 1)

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID)]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(humGIM$GIM_status_human_1 == "Confident Non-GIM")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(humGIM$GIM_status_human_2 == "Confident Non-GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(humGIM$GIM_status_human_1 == "Confident GIM")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(humGIM$GIM_status_human_2 == "Confident GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(humGIM$GIM_status_human_1 == "Remaining Genes")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(humGIM$GIM_status_human_2 == "Remaining Genes")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(is.na(humGIM$GIM_status_human_1))])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% humGIM$Ensembl_gene_ID[which(is.na(humGIM$GIM_status_human_2))])]

combGIM <- vroom("table_s11_combined_genoinformativity.csv",delim = ",",skip = 1)

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human)]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_iiam1 == "Confident Non-GIM")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_iiam2 == "Confident Non-GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_iiam1 == "Confident GIM")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_iiam2 == "Confident GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_iiam1 == "Remaining Genes")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_iiam2 == "Remaining Genes")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(is.na(combGIM$gim_label_iiam1))])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(is.na(combGIM$gim_label_iiam2))])]



EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_nhp14 == "Confident Non-GIM")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_nhp42 == "Confident Non-GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_nhp14 == "Confident GIM")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_nhp42 == "Confident GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_nhp14 == "Remaining Genes")])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_nhp42 == "Remaining Genes")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(is.na(combGIM$gim_label_nhp14))])]
EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(is.na(combGIM$gim_label_nhp42))])]



EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_bovine == "Confident Non-GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_bovine == "Confident GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_bovine == "Remaining Genes")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(is.na(combGIM$gim_label_bovine))])]



EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_mouse == "Confident Non-GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_mouse == "Confident GIM")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(combGIM$gim_label_mouse == "Remaining Genes")])]

EnsemblCodes$initial_alias[which(EnsemblCodes$converted_alias %in% combGIM$ensgene_human[which(is.na(combGIM$gim_label_mouse))])]

