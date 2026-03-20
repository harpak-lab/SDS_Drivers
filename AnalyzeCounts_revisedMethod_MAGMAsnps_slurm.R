# Method for use on TACC w/ SLURM

#### Set-up ####

setwd("/scratch/08312/mjm8356/HumanSperm")
# setwd("C:/Users/mattj/Desktop/UTA/HumanSperm")
library(tictoc)
library(vroom)
library(ggplot2)
library(gridExtra)
library(grid)
library(scales)
library(dplyr)

# Set up a vector with the expected number of blocks for each chromosome
chromblocks <- c(12,12,9,9,9,8,7,7,6,6,
                 6,6,5,5,5,4,4,4,2,3,
                 2,2)

# Set up a vector with total chromosome lengths, based on GRCh38 assembly
chromlengths <- c(248956422,242193529,198295559,190214555,181538259,
                  170805979,159345973,145138636,138394717,133797422,
                  135086622,133275309,114364328,107043718,101991189,
                  90338345,83257441,80373285,58617616,64444167,
                  46709983,50818468)

#### Annotation File ####

annot <- read.table("gencode.v21.annotation.protein_coding.txt",
                    header = TRUE,sep = "\t")
annot$GeneName <- gsub(".*gene_name (.+?); .*", "\\1", annot$attribute)

annot$chrnum <- sub("chr(.?)","\\1",annot$seqname)

annot <- annot[,c(10,11,4,5,7)]
annot <- annot[-which(annot$chrnum %in% c("X","Y","M")),]

annot <- annot[which(annot$GeneName %in% c("GRID2","ANKRD36","ANKRD36C","DUS2",
                                           "CNTNAP2","LAMA2","RUNX1",
                                           "ADRA1B","PTPRM","DCC","DLG2","DPEP2")),]

write.table(annot,"gencode.v21.annotation.protein_coding.genenames.txt",
            col.names = FALSE,row.names = FALSE,quote = FALSE,sep = "\t")

annot <- annot[-which(duplicated(annot$GeneName)),]

write.table(annot,"gencode.v21.annotation.protein_coding.genenames.all.txt",
            col.names = FALSE,row.names = FALSE,quote = FALSE,sep = "\t")

# annotfull <- vroom("gencode.v21.annotation.full.txt",
#                    col_names = c("seqid","source","type","start","end","score","strand","phase","attributes"),
#                    delim = "\t",skip = 2)
# 
# annotfull <- annotfull[-pull(problems(annotfull)[,1]),]
# annotfull$GeneName <- gsub(".*gene_name=(.+?);.*", "\\1", annotfull$attributes)

# topgenes0 <- read.table("C:/Users/mattj/Desktop/UTA/Sticklebacks/Scripts/ChengRep/NewAnalysis/TopGenesZeros.txt")[[1]]
# topgenes001 <- read.table("C:/Users/mattj/Desktop/UTA/Sticklebacks/Scripts/ChengRep/NewAnalysis/TopGenes001.txt")[[1]]

#### gnomAD INFO file ####

gnomADINFO <- vroom("gnomAD/NFEchrALL.INFO")

#### Mismapped Sites ####

mismapped <- read.table("All_BLATloci.90.GRCh38.txt",header = FALSE,sep = "-")
names(mismapped) <- c("Site","POS")

mismapped$CHROM <- sub("\\:.*","",mismapped$Site)

print("Getting gnomAD sites")
gnomADINFO$SITE <- paste0(gnomADINFO$CHROM,":",gnomADINFO$POS)
print("Filtering gnomAD")
gnomADINFO <- gnomADINFO[-which(gnomADINFO$SITE %in% mismapped$Site),]

#### Calculate P-vals NEW ####
getUKB_block <- function(block,chr){
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  # block <- 0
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
    
    mfi$SITE <- paste0("chr",chr,":",mfi$SITE)
    ffi$SITE <- paste0("chr",chr,":",ffi$SITE)
    
    if(length(which(mfi$SITE %in% mismapped$Site)) > 0){
      mfi <- mfi[-which(mfi$SITE %in% mismapped$Site),]
      ffi <- ffi[-which(ffi$SITE %in% mismapped$Site),]
    }
    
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
      outdf <- data.frame(CHROM = chr,
                          POS = 0,
                          SITE = paste0("chr",chr,":0"),
                          MALT = 100,
                          MREF = 100,
                          FALT = 100,
                          FREF = 100)
      return(outdf)
    }
    
    # print(length(which(duplicated(mfi$POS))))
    # print(length(which(duplicated(ffi$POS))))
    # 
    # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
    # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
    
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
    
    mfi$SITE <- paste0(mfi$CHROM,":",mfi$POS)
    ffi$SITE <- paste0(ffi$CHROM,":",ffi$POS)
    
    if(length(which(mfi$SITE %in% mismapped$Site)) > 0){
      mfi <- mfi[-which(mfi$SITE %in% mismapped$Site),]
      ffi <- ffi[-which(ffi$SITE %in% mismapped$Site),]
    }
    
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
  
  outdf <- data.frame(POS = mfi$POS,
                      REF = mfi$REF,
                      ALT = mfi$ALT,
                      MAC = mfi$AC,
                      FAC = ffi$AC,
                      MAN = mfi$AN,
                      FAN = ffi$AN,
                      MAF = mfi$AF,
                      FAF = ffi$AF)
  
  return(outdf)
}

getPvalsNew <- function(chr){
  chrstr <- paste0("chr",chr)
  annot_filt <- annot[which(annot$seqname == chrstr),]
  
  gnomADtab_chr <- gnomADINFO[which(gnomADINFO$CHROM == paste0("chr",chr)),]
  if(length(which(duplicated(gnomADtab_chr$POS))) > 0){
    gnomADtab_chr <- gnomADtab_chr[-which(duplicated(gnomADtab_chr$POS)),]
  }
  
  outdf <- data.frame(Gene = annot_filt$GeneName,
                      # PROMMAX_gnomAD = NA,
                      # BODYMAX_gnomAD = NA,
                      MAX_gnomAD = NA,
                      # ANNOT_gnomAD = NA,
                      # PROMMAX_UKB = NA,
                      # BODYMAX_UKB = NA,
                      # ANNOT_UKB = NA,
                      MAX_UKB = NA)
  
  cat("Getting UKB table")
  block <- 0
  UKBtab_chr <- getUKB_block(block,chr)
  
  UKBtab_chr$POS <- as.numeric(UKBtab_chr$POS)
  
  
  # print(head(UKBtab_chr))
  
  
  for(i in 1:nrow(annot_filt)){
  # for(i in c(1,50,100,150,200,250,300,350,400,434,500,550,600,650,700,752)){
  # for(i in 434)
  # for(i in 2){
  # for(i in 1:10){
    
    cat(annot_filt$GeneName[i],": ",i,"/",nrow(annot_filt),
        "                         \r",sep = "")
    
    
    if(i == 1){
      generange <- c(annot_filt$start[i] - 1000,annot_filt$start[i],annot_filt$end[i])
    }else if(abs(annot_filt$start[i] - annot_filt$end[i - 1]) > 1000){
      generange <- c(annot_filt$start[i] - 1000,annot_filt$start[i],annot_filt$end[i])
    }else if(abs(annot_filt$start[i] - annot_filt$end[i - 1]) <= 1000){
      generange <- c(annot_filt$end[i-1],annot_filt$start[i],annot_filt$end[i])
    }
    
    while(generange[1] > max(UKBtab_chr$POS) & block != chromblocks[chr]*1000){
      block <- block + 1000
      UKBtab_chr <- getUKB_block(block,chr)
    }
    
    gnomADtab <- gnomADtab_chr[which(gnomADtab_chr$POS >= generange[1] &
                                       gnomADtab_chr$POS <= generange[3]),]
    UKBtab <- UKBtab_chr[which(UKBtab_chr$POS >= generange[1] &
                                 UKBtab_chr$POS <= generange[3]),]
    
    
    # print(head(UKBtab))
    
    # cat("Getting Chisq P-vals (gnomAD)\n")
    chitab_gnomAD <- data.frame(ALTm = gnomADtab$AC_nfe_XY,
                                REFm = gnomADtab$AN_nfe_XY - gnomADtab$AC_nfe_XY,
                                ALTf = gnomADtab$AC_nfe_XX,
                                REFf = gnomADtab$AN_nfe_XX - gnomADtab$AC_nfe_XX)
    
    # print(head(chitab_gnomAD))
    if(nrow(chitab_gnomAD) < 1){
      pval_gnomAD <- c(0)
    }else{
      pval_gnomAD <- apply(chitab_gnomAD,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
      pval_gnomAD <- log(pval_gnomAD,base = 10)
      pval_gnomAD[which(pval_gnomAD == -Inf)] <- -325
    }
    # cat("Getting Chisq P-vals (UKB)\n")
    chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                             REFm = UKBtab$MAN - UKBtab$MAC,
                             ALTf = UKBtab$FAC,
                             REFf = UKBtab$FAN - UKBtab$FAC)
    
    # print(head(chitab_UKB))
    
    if(generange[3] > max(UKBtab_chr$POS) & block != chromblocks[chr]*1000){
      block <- block + 1000
      UKBtab_chr <- getUKB_block(block,chr)
      
      UKBtab <- UKBtab_chr[which(UKBtab_chr$POS >= generange[1] &
                                   UKBtab_chr$POS <= generange[3]),]
      
      chitab_UKB <- rbind(chitab_UKB,data.frame(ALTm = UKBtab$MAC,
                                                REFm = UKBtab$MAN - UKBtab$MAC,
                                                ALTf = UKBtab$FAC,
                                                REFf = UKBtab$FAN - UKBtab$FAC))
    }
    
    # print(head(UKBtab))
    
    # print(head(chitab_UKB))
    if(nrow(chitab_UKB) < 1){
      pval_UKB <- c(0)
    }else{
      pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
      pval_UKB <- log(pval_UKB,base = 10)
      pval_UKB[which(pval_UKB == -Inf)] <- -325
    }
    
    # zscores_gnomAD <- qnorm(pval_gnomAD,lower.tail = FALSE)
    # if(length(which(zscores_gnomAD == Inf)) > 0){
    #   zscores_gnomAD[which(zscores_gnomAD == Inf)] <- 40
    # }
    # if(length(which(zscores_gnomAD == -Inf)) > 0){
    #   zscores_gnomAD[which(zscores_gnomAD == -Inf)] <- 40
    # }
    # 
    # if(length(which(is.na(zscores_gnomAD))) > 0){
    #   zscores_gnomAD <- zscores_gnomAD[-which(is.na(zscores_gnomAD))]}
    # 
    # chisqstat_gnomAD <- sum(zscores_gnomAD,na.rm = TRUE)
    # 
    # genepval_gnomAD <- pgamma(chisqstat_gnomAD,shape = length(zscores_UKB)/4,scale = 4)
    
    if(length(which(is.na(pval_gnomAD))) > 0){
      pval_gnomAD <- pval_gnomAD[-which(is.na(pval_gnomAD))]
    }
    
    Tstat_gnomAD <- -2*sum(pval_gnomAD)
    
    genepval_gnomAD <- pgamma(Tstat_gnomAD,shape = length(pval_gnomAD)/4,scale = 4,
                              lower.tail = FALSE)
    
    if(length(which(is.na(pval_UKB))) > 0){
      pval_UKB <- pval_UKB[-which(is.na(pval_UKB))]
    }
    
    Tstat_UKB <- -2*sum(pval_UKB)
    
    genepval_UKB <- pgamma(Tstat_UKB,shape = length(pval_UKB)/4,scale = 4,
                           lower.tail = FALSE)
    
    # zscores_UKB <- qnorm(pval_UKB,lower.tail = FALSE)
    # if(length(which(zscores_UKB == Inf)) > 0){
    #   zscores_UKB[which(zscores_UKB == Inf)] <- 40
    # }
    # if(length(which(zscores_UKB == -Inf)) > 0){
    #   zscores_UKB[which(zscores_UKB == -Inf)] <- -40
    # }
    # 
    # if(length(which(is.na(zscores_UKB))) > 0){
    #   zscores_UKB <- zscores_UKB[-which(is.na(zscores_UKB))]}
    # 
    # chisqstat_UKB <- sum(zscores_UKB,na.rm = TRUE)
    # 
    # genepval_UKB <- pgamma(chisqstat_UKB,shape = length(zscores_UKB)/4,scale = 4)
    # 
    # if(length(pval_gnomAD) == 1 & pval_gnomAD[1] == 0){
    #   pval_gnomAD_prom <- 0
    #   pval_gnomAD_body <- 0
    # }else if(length(which(gnomADtab$POS < generange[2])) == 0){
    #   pval_gnomAD_prom <- 0
    #   pval_gnomAD_body <- pval_gnomAD[which(gnomADtab$POS >= generange[2])]
    # }else if(length(which(gnomADtab$POS >= generange[2])) == 0){
    #   pval_gnomAD_prom <- pval_gnomAD[which(gnomADtab$POS < generange[2])]
    #   pval_gnomAD_body <- 0
    # }else{
    #   pval_gnomAD_prom <- pval_gnomAD[which(gnomADtab$POS < generange[2])]
    #   pval_gnomAD_body <- pval_gnomAD[which(gnomADtab$POS >= generange[2])]
    # }
    # 
    # if(length(pval_UKB) == 1 & pval_UKB[1] == 0){
    #   pval_UKB_prom <- 0
    #   pval_UKB_body <- 0
    # }else if(length(which(UKBtab$POS < generange[2])) == 0){
    #   pval_UKB_prom <- 0
    #   pval_UKB_body <- pval_UKB[which(UKBtab$POS >= generange[2])]
    # }else if(length(which(UKBtab$POS >= generange[2])) == 0){
    #   pval_UKB_prom <- pval_UKB[which(UKBtab$POS < generange[2])]
    #   pval_UKB_body <- 0
    # }else{
    #   pval_UKB_prom <- pval_UKB[which(UKBtab$POS < generange[2])]
    #   pval_UKB_body <- pval_UKB[which(UKBtab$POS >= generange[2])]
    # }
    # 
    # outdf$PROMMAX_gnomAD[i] <- max(pval_gnomAD_prom,na.rm = TRUE)
    # outdf$BODYMAX_gnomAD[i] <- max(pval_gnomAD_body,na.rm = TRUE)
    # outdf$PROMMAX_UKB[i] <- max(pval_UKB_prom,na.rm = TRUE)
    # outdf$BODYMAX_UKB[i] <- max(pval_UKB_body,na.rm = TRUE)
    
    outdf$MAX_gnomAD[i] <- -log(genepval_gnomAD,base = 10)
    outdf$MAX_UKB[i] <- -log(genepval_UKB,base = 10)
    
    print(genepval_gnomAD)
    print(genepval_UKB)
    print(outdf[i,])
    
    # print(outdf$PROMMAX_gnomAD[i] > outdf$BODYMAX_gnomAD[i])
    # print(outdf$PROMMAX_gnomAD[i] < outdf$BODYMAX_gnomAD[i])
    # print(outdf$PROMMAX_gnomAD[i] == outdf$BODYMAX_gnomAD[i])
    # 
    # if(outdf$PROMMAX_gnomAD[i] > outdf$BODYMAX_gnomAD[i]){
    #   outdf$ANNOT_gnomAD[i] <- "PROMOTER"
    # }else if(outdf$PROMMAX_gnomAD[i] < outdf$BODYMAX_gnomAD[i]){
    #   outdf$ANNOT_gnomAD[i] <- "BODY"
    # }else if(outdf$PROMMAX_gnomAD[i] == outdf$BODYMAX_gnomAD[i]){outdf$ANNOT_gnomAD[i] <- "BOTH"}
    # 
    # if(outdf$PROMMAX_UKB[i] > outdf$BODYMAX_UKB[i]){
    #   outdf$ANNOT_UKB[i] <- "PROMOTER"
    # }else if(outdf$PROMMAX_UKB[i] < outdf$BODYMAX_UKB[i]){
    #   outdf$ANNOT_UKB[i] <- "BODY"
    # }else if(outdf$PROMMAX_UKB[i] == outdf$BODYMAX_UKB[i]){outdf$ANNOT_UKB[i] <- "BOTH"}
    # 
    # print(outdf[i,])
  }
  
  cat("\n\n")
  cat("Writing Table\n")
  write.table(outdf,paste0("NEWP/NEW_pvals_MAGMA_snps.chr",chr,".txt"),
              sep = "\t",row.names = FALSE,col.names = TRUE)
}

#### Generate MAGMA pval file ####

getPvalsGene <- function(gene){
  chr <- as.numeric(sub("chr","",annot$seqname[which(annot$GeneName == gene)]))
  
  cat("\n")
  cat(gene," on chr",chr,"\n")
  
  cat("Getting gnomAD table\n")
  # gnomADsite <- read.table(paste0("UKB/WGS/chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc_gnomAD.txt"),
  #                          sep = "\t",header = TRUE)
  # gnomADsite <- as.numeric(gnomADsite$LOCATION[which(gnomADsite$GENE == gene)])
  
  gnomADtab <- gnomADINFO[which(gnomADINFO$CHROM == paste0("chr",chr)),]
  if(length(which(duplicated(gnomADtab$POS))) > 0){
    gnomADtab <- gnomADtab[-which(duplicated(gnomADtab$POS)),]
  }
  
  # UKBsite <- read.table(paste0("UKB/WGS/chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc.txt"),
  #                       sep = "\t",header = TRUE)
  # UKBsite <- as.numeric(UKBsite$LOCATION[which(UKBsite$GENE == gene)])
  
  siterange <- c(NA,NA)
  siterange[1] <- annot$start[which(annot$GeneName == gene)] - 1000
  siterange[2] <- annot$end[which(annot$GeneName == gene)]
  
  # print(c(siterange[1],siterange[2],
  #         annot$start[which(annot$GeneName == gene)],
  #         annot$end[which(annot$GeneName == gene)]))
  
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
    
    # print(head(mfi))
    # print(head(ffi))
    # 
    # print(nrow(mfi))
    # print(nrow(ffi))
    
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
    
    # print(length(which(duplicated(mfi$POS))))
    # print(length(which(duplicated(ffi$POS))))
    # 
    # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
    # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
    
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
  
  # UKBHWE <- data.frame(POS = mfi$POS,
  #                      AA_M = mfi$AA,
  #                      Aa_M = mfi$Aa,
  #                      aa_M = mfi$aa,
  #                      AA_F = ffi$AA,
  #                      Aa_F = ffi$Aa,
  #                      aa_F = ffi$aa)
  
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
        
        # print(head(mfi))
        # print(head(ffi))
        # 
        # print(nrow(mfi))
        # print(nrow(ffi))
        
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
        
        # print(length(which(duplicated(mfi$POS))))
        # print(length(which(duplicated(ffi$POS))))
        # 
        # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
        # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
        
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
      
      # UKBHWE_i <- data.frame(POS = mfi$POS,
      #                        AA_M = mfi$AA,
      #                        Aa_M = mfi$Aa,
      #                        aa_M = mfi$aa,
      #                        AA_F = ffi$AA,
      #                        Aa_F = ffi$Aa,
      #                        aa_F = ffi$aa)
      # 
      # UKBHWE <- rbind(UKBHWE,UKBHWE_i)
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
  
  # print(head(mfiAoU))
  # print(head(ffiAoU))
  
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
  
  # print(head(mfiAoU))
  # print(head(ffiAoU))
  # 
  # print(nrow(mfiAoU))
  # print(nrow(ffiAoU))
  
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
  
  # print(length(which(duplicated(mfiAoU$POS))))
  # print(length(which(duplicated(ffiAoU$POS))))
  # 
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
  
  # AoUHWE <- data.frame(POS = mfiAoU$POS,
  #                      AA_M = mfiAoU$AA,
  #                      Aa_M = mfiAoU$Aa,
  #                      aa_M = mfiAoU$aa,
  #                      AA_F = ffiAoU$AA,
  #                      Aa_F = ffiAoU$Aa,
  #                      aa_F = ffiAoU$aa)
  
  AoUtab$POS <- as.numeric(AoUtab$POS)
  
  # AoUHWE$POS <- as.numeric(AoUHWE$POS)
  
  gnomADtab <- gnomADtab[which(gnomADtab$POS > siterange[1] &
                                 gnomADtab$POS < siterange[2]),]
  UKBtab <- UKBtab[which(UKBtab$POS > siterange[1] &
                           UKBtab$POS < siterange[2]),]
  AoUtab <- AoUtab[which(AoUtab$POS > siterange[1] &
                           AoUtab$POS < siterange[2]),]
  
  if(gene == "TPTE"){
    AoUtab$MAC <- as.numeric(AoUtab$MAC)
    AoUtab$FAC <- as.numeric(AoUtab$FAC)
    AoUtab$MAN <- as.numeric(AoUtab$MAN)
    AoUtab$FAN <- as.numeric(AoUtab$FAN)
    AoUtab$MAF <- as.numeric(AoUtab$MAF)
    AoUtab$FAF <- as.numeric(AoUtab$FAF)
  }
  
  cat("Getting Chisq P-vals (gnomAD)\n")
  chitab_gnomAD <- data.frame(ALTm = gnomADtab$AC_nfe_XY,
                              REFm = gnomADtab$AN_nfe_XY - gnomADtab$AC_nfe_XY,
                              ALTf = gnomADtab$AC_nfe_XX,
                              REFf = gnomADtab$AN_nfe_XX - gnomADtab$AC_nfe_XX)
  pval_gnomAD <- apply(chitab_gnomAD,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  # pval_gnomAD <- -log(pval_gnomAD,base = 10)
  # pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  # pval_UKB <- -log(pval_UKB,base = 10)
  # pval_UKB[which(pval_UKB == Inf)] <- 350
  
  cat("Getting Chisq P-vals (AoU)\n")
  chitab_AoU <- data.frame(ALTm = AoUtab$MAC,
                           REFm = AoUtab$MAN - AoUtab$MAC,
                           ALTf = AoUtab$FAC,
                           REFf = AoUtab$FAN - AoUtab$FAC)
  
  if(gene == "TPTE"){
    AoUtab <- AoUtab[-which(is.na(chitab_AoU[,1]) |
                              is.na(chitab_AoU[,2]) |
                              is.na(chitab_AoU[,3]) |
                              is.na(chitab_AoU[,4])),]
    chitab_AoU <- chitab_AoU[-which(is.na(chitab_AoU[,1]) |
                                      is.na(chitab_AoU[,2]) |
                                      is.na(chitab_AoU[,3]) |
                                      is.na(chitab_AoU[,4])),]
  }
  pval_AoU <- apply(chitab_AoU,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  # pval_AoU <- -log(pval_AoU,base = 10)
  # pval_AoU[which(pval_AoU == Inf)] <- 350
  
  print(head(UKBtab))
  print(head(pval_UKB))
  
  outdfgnomAD <- data.frame(CHROM = paste0("chr",rep(chr,nrow(gnomADtab))),
                            REF = gnomADtab$REF,
                            ALT = gnomADtab$ALT,
                         POS = gnomADtab$POS,
                         pval = pval_gnomAD,
                         samps = (gnomADtab$AN_nfe_XY+gnomADtab$AN_nfe_XX)/2)
  
  outdfUKB <- data.frame(CHROM = paste0("chr",rep(chr,nrow(UKBtab))),
                         REF = UKBtab$REF,
                         ALT = UKBtab$ALT,
                         POS = UKBtab$POS,
                         pval = pval_UKB,
                         samps = (UKBtab$MAN+UKBtab$FAN)/2)
  
  outdfAoU <- data.frame(CHROM = paste0("chr",rep(chr,nrow(AoUtab))),
                         REF = AoUtab$REF,
                         ALT = AoUtab$ALT,
                         POS = AoUtab$POS,
                         pval = pval_AoU,
                         samps = (AoUtab$MAN+AoUtab$FAN)/2)
  
  if(length(which(is.na(outdfgnomAD$pval))) > 0){
    outdfgnomAD <- outdfgnomAD[-which(is.na(outdfgnomAD$pval)),]
  }
  if(length(which(is.na(outdfUKB$pval))) > 0){
    outdfUKB <- outdfUKB[-which(is.na(outdfUKB$pval)),]
  }
  if(length(which(is.na(outdfAoU$pval))) > 0){
    outdfAoU <- outdfAoU[-which(is.na(outdfAoU$pval)),]
  }
  
  outdfgnomAD$SITE <- paste0(outdfgnomAD$CHROM,":",outdfgnomAD$POS)
  outdfUKB$SITE <- paste0(outdfUKB$CHROM,":",outdfUKB$POS)
  outdfAoU$SITE <- paste0(outdfAoU$CHROM,":",outdfAoU$POS)
  
  write.table(outdfgnomAD,paste0("MAGMA/pvals_AllSNPs_",gene,"_gnomAD.txt"),
              col.names = TRUE,row.names = FALSE,quote = FALSE,sep = "\t")
  write.table(outdfUKB,paste0("MAGMA/pvals_AllSNPs_",gene,"_UKB.txt"),
              col.names = TRUE,row.names = FALSE,quote = FALSE,sep = "\t")
  write.table(outdfAoU,paste0("MAGMA/pvals_AllSNPs_",gene,"_AoU.txt"),
              col.names = TRUE,row.names = FALSE,quote = FALSE,sep = "\t")
}

#### RUN CODE ####

genelist <- c("GRID2","ANKRD36","ANKRD36C","DUS2","CNTNAP2","LAMA2","RUNX1",
              "ADRA1B","PTPRM","DCC","DLG2","DPEP2")

# getPvalsGene("GRID2")

for(g in genelist){
  getPvalsGene(g)
}

#### Get MAGMA coordinates to RSID ####

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/MAGMA/")

library(biomaRt)

snpcoords <- read.table("pvals_AllSNPs_ADRA1B_UKB.txt",header = TRUE)
snpcoords$CHRNUM <- sub("chr(.?)","\\1",snpcoords$CHROM)

snpMart <- useEnsembl(biomart = "snps", dataset = "hsapiens_snp",mirror = "www")

snpcoords$formatted <- paste(snpcoords$CHRNUM,snpcoords$POS,snpcoords$POS,sep = ":")

rsids_result <- getBM(attributes = c('refsnp_id','chr_name','chrom_start'),
  filters = 'chromosomal_region',
  values = snpcoords$formatted[1:20],
  mart = snpMart
)

makebedfile <- function(gene,db){
  infi <- read.table(paste0("pvals_AllSNPs_",gene,"_",db,".txt"),header = TRUE)
  infi$START <- infi$POS - 1
  outfi <- data.frame(CHROM = infi$CHROM,
                      START = format(infi$START,scientific = FALSE),
                      END = format(infi$POS,scientific = FALSE),
                      REF = infi$REF,
                      ALT = infi$ALT)
  write.table(outfi,file = paste0(gene,"_",db,".bed"),
              col.names = FALSE,row.names = FALSE,quote = FALSE,sep = "\t")
}

for(genei in c("GRID2","ANKRD36","ANKRD36C","DUS2","CNTNAP2","LAMA2","RUNX1",
    "ADRA1B","PTPRM","DCC","DLG2","DPEP2")){
  for(dbi in c("gnomAD","UKB","AoU")){
    print(paste(genei,dbi))
    makebedfile(genei,dbi)
  }
}

mergePvalsRsids <- function(gene,db){
  inpval <- read.table(paste0("pvals_AllSNPs_",gene,"_",db,".txt"),header = TRUE)
  inrsid <- read.table(paste0("rsid_",gene,"_",db,".txt"),header = FALSE)
  names(inrsid) <- c("CHROM","POS","REF","ALT","RSID")
  
  inpval$POSREFALT <- paste0(inpval$POS,":",inpval$REF,":",inpval$ALT)
  inrsid$POSREFALT <- paste0(inrsid$POS,":",inrsid$REF,":",inrsid$ALT)
  
  if(length(which(duplicated(inrsid$POS))) > 0){
    inrsid <- inrsid[-which(duplicated(inrsid$POS)),]
  }
  if(length(which(duplicated(inrsid$rsid))) > 0){
    inrsid <- inrsid[-which(duplicated(inrsid$rsid)),]
  }
  
  inpval <- inpval[which(inpval$POS %in% inrsid$POS),]
  inrsid <- inrsid[which(inrsid$POS %in% inpval$POS),]
  
  if(length(which(inpval$POSREFALT != inrsid$POSREFALT)) > 0){
    removerowspval <- which(inpval$POSREFALT != inrsid$POSREFALT)
    removerowsrsid <- which(inrsid$POSREFALT != inpval$POSREFALT)
    inpval <- inpval[-removerowspval,]
    inrsid <- inrsid[-removerowsrsid,]
  }
  
  outdf <- data.frame(CHROM = inpval$CHROM,
                      POS = inpval$POS,
                      RSID = inrsid$RSID,
                      PVAL = inpval$pval,
                      SAMPS = inpval$samps)
  
  write.table(outdf,file = paste0("pvals_AllSNPs_",gene,"_",db,"_rsid.txt"),
              row.names = FALSE,quote = FALSE,col.names = TRUE,sep = "\t")
}

for(genei in c("GRID2","ANKRD36","ANKRD36C","DUS2","CNTNAP2","LAMA2","RUNX1",
               "ADRA1B","PTPRM","DCC","DLG2","DPEP2")){
  for(dbi in c("gnomAD","UKB","AoU")){
    print(paste(genei,dbi))
    mergePvalsRsids(genei,dbi)
  }
}

df <- read.table("NCBI38.gene.loc",header = FALSE)
names(df) <- c("ID","CHROM","START","END","STRAND","NAME")
dfout <- data.frame(ID = c(),
                    CHROM = c(),
                    START = c(),
                    END = c(),
                    STRAND = c(),
                    NAME = c())
for(genei in c("ANKRD36","ANKRD36C","GRID2","ADRA1B","LAMA2","CNTNAP2","DLG2",
               "DUS2","DPEP2","PTPRM","DCC","RUNX1")){
  dfout <- rbind(dfout,df[which(df$NAME == genei),])
}

write.table(dfout,"GenesofInterest.NCBI38.gene.loc",
            col.names = FALSE,row.names = FALSE,sep = "\t",quote = FALSE)

for(dbi in c("gnomAD","UKB","AoU")){
  print(dbi)
  indf <- read.table(paste0(dbi,"_snploc.txt"))
  outdf <- indf
  outdf[[2]] <- sub("chr(.?)","\\1",outdf[[2]])
  write.table(outdf,paste0(dbi,"_snploc_formatted.txt"),
              col.names = FALSE,row.names = FALSE,sep = "\t",quote = FALSE)
}
