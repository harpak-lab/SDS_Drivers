# New Fig 1 genes

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm")

annot <- read.table("gencode.v21.annotation.protein_coding.genenames.all.txt",
                    header = FALSE,sep = "\t")
names(annot) <- c("GeneName","seqname","start","end","strand")

annot$seqname <- paste0("chr",annot$seqname)

genelist <- c("ZAN","TPTE2","NOS1AP","CAPRIN1")
outdf <- data.frame(Gene = genelist,
                    Chr = NA,
                    Start = NA,
                    End = NA,
                    Blocks = NA)

for(i in 1:length(genelist)){
  print(i)
  outdf$Chr[i] <- annot$seqname[which(annot$GeneName == genelist[i])]
  outdf$Start[i] <- floor((annot$start[which(annot$GeneName == genelist[i])] - 20000)/10000)/100
  outdf$End[i] <- ceiling(annot$end[which(annot$GeneName == genelist[i])]/10000)/100
  outdf$Blocks[i] <- floor((outdf$End[i] - outdf$Start[i])/0.02)
}

write.table(outdf,file = "NonSig_AoU_Fig1.txt",
            quote = FALSE,row.names = FALSE,col.names = FALSE,sep = "\t")

genelist <- c("ETV3","ZNF638","STAC","CMSS1","FILIP1L","AC016142.1","RAB28",
              "USP46","LPHN3","DKK2","PITX2","TENM3","PLEKHG4B","PAPD7","BASP1",
              "PIK3R1","UIMC1","HDDC2","BMPER","NKX3-1","CRISPLD1","TUSC1",
              "SPATA31A6","SNX30","PRMT8","GPC5","DNAJC3","BRMS1L","HOMER2",
              "DPEP2","DUS2","RP11-683L23.1","COLEC12","SMAD2","RNF152","MKL1")

outdf <- data.frame(Gene = genelist,
                    Chr = NA,
                    Start = NA,
                    End = NA,
                    Blocks = NA)
# for(i in 1:length(genelist)){
for(i in 1:2){
  print(genelist[i])
  outdf$Chr[i] <- annot$seqname[which(annot$GeneName == genelist[i])]
  outdf$Start[i] <- floor((annot$start[which(annot$GeneName == genelist[i])] - 20000)/10000)/100
  outdf$End[i] <- ceiling(annot$end[which(annot$GeneName == genelist[i])]/10000)/100
  outdf$Blocks[i] <- floor((outdf$End[i] - outdf$Start[i])/0.02)
}

write.table(outdf,file = "NonSig_AoU_Fig1b.txt",
            quote = FALSE,row.names = FALSE,col.names = FALSE,sep = "\t")

# Cole et al Genes

genelist <- c("GALNT14","RBFOX1","PHACTR2","HMGCLL1","MRPL32")

outdf <- data.frame(Gene = genelist,
                    Chr = NA,
                    Start = NA,
                    End = NA,
                    Blocks = NA)
# for(i in 1:length(genelist)){
for(i in 1:length(genelist)){
  print(genelist[i])
  outdf$Chr[i] <- annot$seqname[which(annot$GeneName == genelist[i])]
  outdf$Start[i] <- floor((annot$start[which(annot$GeneName == genelist[i])] - 20000)/10000)/100
  outdf$End[i] <- ceiling(annot$end[which(annot$GeneName == genelist[i])]/10000)/100
  outdf$Blocks[i] <- floor((outdf$End[i] - outdf$Start[i])/0.02)
}

write.table(outdf,file = "NonSig_AoU_Cole.txt",
            quote = FALSE,row.names = FALSE,col.names = FALSE,sep = "\t")

genelist <- c("DUX4","SNX30","BCAR3")

outdf <- data.frame(Gene = genelist,
                    Chr = NA,
                    Start = NA,
                    End = NA,
                    Blocks = NA)
# for(i in 1:length(genelist)){
for(i in 1:length(genelist)){
  print(genelist[i])
  outdf$Chr[i] <- annot$seqname[which(annot$GeneName == genelist[i])]
  outdf$Start[i] <- floor((annot$start[which(annot$GeneName == genelist[i])] - 20000)/10000)/100
  outdf$End[i] <- ceiling(annot$end[which(annot$GeneName == genelist[i])]/10000)/100
  outdf$Blocks[i] <- floor((outdf$End[i] - outdf$Start[i])/0.02)
}

write.table(outdf,file = "NonSig_AoU_Fig1b_more.txt",
            quote = FALSE,row.names = FALSE,col.names = FALSE,sep = "\t")

