# Method for use on TACC w/ SLURM

#### Set-up ####

setwd("/scratch/08312/mjm8356/HumanSperm")
# setwd("C:/Users/mattj/Desktop/UTA/HumanSperm")
# setwd("/corral-secure/utexas/OTH24018/mjm8356/HumanSperm")
library(tictoc)
library(vroom)
library(ggplot2)
library(gridExtra)
library(grid)
library(scales)
library(dplyr)
library(patchwork)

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

annot <- read.table("gencode.v21.annotation.protein_coding.genenames.all.txt",
                    header = FALSE,sep = "\t")
names(annot) <- c("GeneName","seqname","start","end","strand")

annot$seqname <- paste0("chr",annot$seqname)
# annot$GeneName <- gsub(".*gene_name (.+?); .*", "\\1", annot$attribute)
# 
# annot$chrnum <- sub("chr(.?)","\\1",annot$seqname)
# 
# annot <- annot[,c(10,11,4,5,7)]
# annot <- annot[-which(annot$chrnum %in% c("X","Y","M")),]

# annot <- annot[which(annot$GeneName %in% c("GRID2","ANKRD36","ANKRD36C","DUS2",
#                                            "CNTNAP2","LAMA2","RUNX1",
#                                            "ADRA1B","PTPRM","DCC","DLG2","DPEP2")),]

# write.table(annot,"gencode.v21.annotation.protein_coding.genenames.txt",
#             col.names = FALSE,row.names = FALSE,quote = FALSE,sep = "\t")
# 
# annot <- annot[-which(duplicated(annot$GeneName)),]
# 
# write.table(annot,"gencode.v21.annotation.protein_coding.genenames.all.txt",
#             col.names = FALSE,row.names = FALSE,quote = FALSE,sep = "\t")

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

# print("Getting gnomAD sites")
# gnomADINFO$SITE <- paste0(gnomADINFO$CHROM,":",gnomADINFO$POS)
# print("Filtering gnomAD")
# gnomADINFO <- gnomADINFO[-which(gnomADINFO$SITE %in% mismapped$Site),]

# Set up Long Read Dup sites list for later use

# longread_dup <- read.table("chm13v2.T2T.SDs.bed",header = TRUE)
# longread_dup <- longread_dup[which(longread_dup$chr2 == "chrX" |
#                                      longread_dup$chr2 == "chrY"),]
# 
# longread_dup$SITE <- paste0(longread_dup$chr1,":",
#                             longread_dup$start1,"-",longread_dup$end1)
# 
# longread_dup <- longread_dup[-which(duplicated(longread_dup$SITE)),]
# longread_dup <- longread_dup[-which(longread_dup$chr1 %in% c("chrX","chrY")),]
# 
# write.table(longread_dup$SITE,"chm13v2.T2T.SDs.sites.txt",
#             row.names = FALSE,col.names = FALSE,quote = FALSE)
# 
# longread_dup_38 <- read.table("chm13v2.T2T.SDs.sites_GRCh38.txt",header = FALSE)
# names(longread_dup_38) <- "SITE"
# 
# longread_dup_38$chr1 <- sub(":.*","",longread_dup_38$SITE)
# longread_dup_38$start1 <- as.numeric(gsub(".*[:](.+)[-].*","\\1",longread_dup_38$SITE))
# longread_dup_38$end1 <- as.numeric(sub(".*[-]","",longread_dup_38$SITE))
# 
# LRsites <- c()
# for(i in 1:nrow(longread_dup_38)){
#   print(paste0(i,"/",nrow(longread_dup_38)))
#   sites_i <- seq(longread_dup_38$start1[i],longread_dup_38$end1[i])
#   sites_i <- paste0(longread_dup_38$chr1[i],":",sites_i)
#   LRsites <- c(LRsites,sites_i)
# }
# write.table(LRsites,"chrm13v2.T2T.SDs.LRsites_GRCh38.txt",
#             row.names = FALSE,col.names = FALSE,quote = FALSE)

LRsites <- read.table("chrm13v2.T2T.SDs.LRsites_GRCh38.txt",header = FALSE)[,1]

gnomADINFO$SITE <- paste0(gnomADINFO$CHROM,":",gnomADINFO$POS)

if(length(which(gnomADINFO$SITE %in% LRsites)) > 0){
  gnomADINFO <- gnomADINFO[-which(gnomADINFO$SITE %in% LRsites),]
}

#### Functions ####

getCounts <- function(chr,block,plink = TRUE){
  # Function for getting male and female count files
  
  # Input:  chr = chromosome number
  #         block = block number
  
  # Output: single data frame with chr, pos, chr:pos, M Ref, M Alt, F Ref, F Alt
  # (Ref and Alt are allele counts for Ref and Alt allele in each sex)
  
  # Read in tables
  
  
  if(plink){
    print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    mfi$SITE <- paste0(mfi$CHROM,":",mfi$POS)
    
    print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    ffi$SITE <- paste0(ffi$CHROM,":",ffi$POS)
    
    mfi <- mfi[-which(mfi$SITE %in% mismapped$Site),]
    ffi <- ffi[-which(ffi$SITE %in% mismapped$Site),]
    
    print(head(mfi))
    print(head(ffi))
    
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- sub(".*:","",mfi$SITE)
    ffi$POS <- sub(".*:","",ffi$SITE)
    
    if(nrow(mfi) != nrow(ffi)){
      POSkeep_m <- which(mfi$POS %in% ffi$POS)
      POSkeep_f <- which(ffi$POS %in% mfi$POS)
      mfi <- mfi[POSkeep_m,]
      ffi <- ffi[POSkeep_f,]
    }
    
    print(head(mfi))
    print(head(ffi))
    
    print(nrow(mfi))
    print(nrow(ffi))
    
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
    # 
    print("Filtering tables")
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    if(length(AN0) > 0){
      mfi <- mfi[-AN0,]
      ffi <- ffi[-AN0,]
    }
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    print("Getting output FET table")
    outdf <- data.frame(CHROM = mfi$CHROM,
                        POS = as.numeric(mfi$POS),
                        SITE = mfi$SITE,
                        MALT = mfi$AC,
                        MREF = mfi$AN - mfi$AC,
                        FALT = ffi$AC,
                        FREF = ffi$AN - ffi$AC)
  }else{
    print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    print("Filtering tables")
    mfi <- mfi[-grep(",",mfi$ALT),]
    ffi <- ffi[-grep(",",ffi$ALT),]
    
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    mfi <- mfi[-AN0,]
    ffi <- ffi[-AN0,]
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    print("Getting output FET table")
    outdf <- data.frame(CHROM = mfi$CHROM,
                        POS = as.numeric(mfi$POS),
                        SITE = paste0(mfi$CHROM,":",mfi$POS),
                        MALT = mfi$AC,
                        MREF = mfi$AN - mfi$AC,
                        FALT = ffi$AC,
                        FREF = ffi$AN - ffi$AC)
  }
  
  
  # Filter tables to only keep bi-allelic sites
  
  # Remove population-level singletons (keep sex-level singletons) and non-polymorphic
  # sites
  
  if(length(which(outdf$MALT + outdf$FALT == 1)) > 0){
    outdf <- outdf[-which(outdf$MALT + outdf$FALT == 1),]
  }
  if(length(which(outdf$MALT + outdf$FALT == 0)) > 0){
    outdf <- outdf[-which(outdf$MALT + outdf$FALT == 0),]
  }
  
  
  
  return(outdf)
}

getAFdiff <- function(vecin){
  # Function to get difference of allele freq in males minus allele freq in females
  AFm <- vecin[1]/(vecin[1] + vecin[2])
  AFf <- vecin[3]/(vecin[3] + vecin[4])
  AFdiff <- AFm - AFf
  return(AFdiff)
}

getFETpvals <- function(dfin){
  # Function to take M/F alt/ref allele counts and get Fisher's Exact Test p-values
  
  # Input: dfin = input data frame generated from getCounts()
  
  # Output: data frame with chr, pos, chr:pos, and Fisher p-value
  
  # Run chi.sq test
  
  print("Getting pvals")
  tic()
  FETPval <- apply(dfin[,4:7],1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  AFdiff <- apply(dfin[,4:7],1,function(x) getAFdiff(x))
  toc()
  
  outdf <- data.frame(CHROM = dfin$CHROM,
                      POS  = dfin$POS,
                      SITE = dfin$SITE,
                      PVAL = FETPval,
                      AFDIFF = AFdiff)
  
  # Remove p-vals with a value of "NA"
  
  print("Filtering pvals")
  outdf <- outdf[-which(is.na(outdf$PVAL)),]
  
  print("Getting -log(pvals)")
  outdf$LOGP <- -log(outdf$PVAL,base = 10)
  
  return(outdf)
}

getGenePvals_chr <- function(chr){
  pvaltable <- data.frame(CHROM = c(),
                          POS = c(),
                          SITE = c(),
                          PVAL = c(),
                          LOGP = c(),
                          AFDIFF = c())
  for(i in 0:chromblocks[chr]*1000){
    print(paste0("chr ",chr,", block ",i))
    FETtable_i <- getCounts(chr,i)
    pvaltable_i <- getFETpvals(FETtable_i)
    pvaltable <- rbind(pvaltable,pvaltable_i)
  }
  
  annot_i <- annot[which(annot$seqname == paste0("chr",chr)),]
  
  # print(annot_i)
  
  outdf <- data.frame(GENE = annot_i$GeneName)
  outdf$NEAR <- rep(NA,nrow(outdf))
  outdf$NEARAFd <- rep(NA,nrow(outdf))
  outdf$NEARPOS <- rep(NA,nrow(outdf))
  outdf$CIS <- rep(NA,nrow(outdf))
  outdf$CISAFd <- rep(NA,nrow(outdf))
  outdf$CISPOS <- rep(NA,nrow(outdf))
  outdf$BODY <- rep(NA,nrow(outdf))
  outdf$BODYAFd <- rep(NA,nrow(outdf))
  outdf$BODYPOS <- rep(NA,nrow(outdf))
  
  for(generow in 1:nrow(annot_i)){
    cat("Gene ",generow,"/",nrow(annot_i),": ",outdf$GENE[generow],"         \r",
        sep = "")
    
    # print("Getting Nearest Gene Range")
    if(generow == 1){
      nearest_start <- 0
    }else{
      nearest_start <- (annot_i$start[generow] + annot_i$end[generow - 1])/2
    }
    if(generow == nrow(annot_i)){
      nearest_end <- chromlengths[chr]
    }else{
      nearest_end <- (annot_i$end[generow] + annot_i$start[generow + 1])/2
    }
    
    # print(nearest_start)
    # print(nearest_end)
    
    # print("Getting Cis Gene Range")
    cis_start <- max(nearest_start,annot_i$start[generow] - 1000000)
    cis_end <- min(nearest_end,annot_i$end[generow] + 1000000)
    
    # print(cis_start)
    # print(cis_end)
    
    # print("Getting Gene Body Range")
    body_start <- annot_i$start[generow]
    body_end <- annot_i$end[generow]
    
    # print(body_start)
    # print(body_end)
    
    nearestpvals <- which(pvaltable$POS >= nearest_start &
                            pvaltable$POS <= nearest_end)
    
    # print(length(nearestpvals))
    
    cispvals <- which(pvaltable$POS >= cis_start &
                        pvaltable$POS <= cis_end)
    
    # print(length(cispvals))
    
    bodypvals <- which(pvaltable$POS >= body_start &
                         pvaltable$POS <= body_end)
    
    # print(length(bodypvals))
    
    # print("Getting Nearest Gene max p-val")
    outdf$NEAR[generow] <- max(pvaltable$LOGP[nearestpvals])
    outdf$NEARAFd[generow] <- pvaltable$AFDIFF[nearestpvals][
      which(pvaltable$LOGP[nearestpvals] == max(pvaltable$LOGP[nearestpvals]))[1]
    ]
    outdf$NEARPOS[generow] <- paste(pvaltable$SITE[nearestpvals][
      which(pvaltable$LOGP[nearestpvals] == max(pvaltable$LOGP[nearestpvals]))
    ],
    collapse = ",")
    
    # print("Getting Cis Gene max p-val")
    outdf$CIS[generow] <- max(pvaltable$LOGP[cispvals])
    outdf$CISAFd[generow] <- pvaltable$AFDIFF[cispvals][
      which(pvaltable$LOGP[cispvals] == max(pvaltable$LOGP[cispvals]))[1]
    ]
    outdf$CISPOS[generow] <- paste(pvaltable$SITE[cispvals][
      which(pvaltable$LOGP[cispvals] == max(pvaltable$LOGP[cispvals]))
    ],
    collapse = ",")
    
    # print("Getting Gene Body max p-val")
    outdf$BODY[generow] <- max(pvaltable$LOGP[bodypvals])
    outdf$BODYAFd[generow] <- pvaltable$AFDIFF[bodypvals][
      which(pvaltable$LOGP[bodypvals] == max(pvaltable$LOGP[bodypvals]))[1]
    ]
    outdf$BODYPOS[generow] <- paste(pvaltable$SITE[bodypvals][
      which(pvaltable$LOGP[bodypvals] == max(pvaltable$LOGP[bodypvals]))
    ],
    collapse = ",")
  }
  
  cat("\n")
  print("Returning outdf")
  return(outdf)
}

maxAnnotation <- function(vec){
  maxindex <- which.max(rev(vec))
  if(maxindex == 3){return("NEAREST")}
  if(maxindex == 2){return("CIS")}
  if(maxindex == 1){return("BODY")}
}

maxLocation <- function(vec){
  pvals <- vec[c(1,3,5)]
  sites <- vec[c(2,4,6)]
  maxindex <- which.max(pvals)
  outlocus <- as.numeric(gsub(".*:","",sites[maxindex]))
  return(outlocus)
}

maxAFdiff <- function(vec){
  pvals <- vec[c(1,3,5)]
  sites <- vec[c(2,4,6)]
  maxindex <- which.max(pvals)
  outlocus <- as.numeric(sites[maxindex])
  return(outlocus)
}

#### HWE Analysis ####

# Code to get Hardy-Weinberg equilibrium test statistics from UKB
getGenotypeCounts <- function(chr,block,plink = TRUE){
  # Function for getting male and female count files
  
  # Input:  chr = chromosome number
  #         block = block number
  
  # Output: single data frame with chr, pos, chr:pos, M Ref, M Alt, F Ref, F Alt
  # (Ref and Alt are allele counts for Ref and Alt allele in each sex)
  
  # Read in tables
  
  if(plink){
    print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    print(head(mfi))
    print(head(ffi))
    
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- sub(".*:","",mfi$SITE)
    ffi$POS <- sub(".*:","",ffi$SITE)
    
    if(nrow(mfi) != nrow(ffi)){
      POSkeep_m <- which(mfi$POS %in% ffi$POS)
      POSkeep_f <- which(ffi$POS %in% mfi$POS)
      mfi <- mfi[POSkeep_m,]
      ffi <- ffi[POSkeep_f,]
    }
    
    print(head(mfi))
    print(head(ffi))
    
    print(nrow(mfi))
    print(nrow(ffi))
    
    if(nrow(mfi) == 0 | nrow(ffi) == 0){
      outdf <- data.frame(CHROM = chr,
                          POS = 0,
                          SITE = paste0("chr",chr,":0"),
                          MAA = c(100),
                          MAa = c(200),
                          Maa = c(100),
                          FAA = c(100),
                          FAa = c(200),
                          Faa = c(100))
      return(outdf)
    }
    
    # print(length(which(duplicated(mfi$POS))))
    # print(length(which(duplicated(ffi$POS))))
    # 
    # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
    # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
    
    print("Filtering tables")
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    if(length(AN0) > 0){
      mfi <- mfi[-AN0,]
      ffi <- ffi[-AN0,]
    }
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    
    # print("Getting output FET table")
    # outdf <- data.frame(CHROM = mfi$CHROM,
    #                     POS = mfi$POS,
    #                     SITE = mfi$SITE,
    #                     MAA = mfi$AA,
    #                     MAa = mfi$Aa,
    #                     Maa = mfi$aa,
    #                     FAA = ffi$AA,
    #                     FAa = ffi$Aa,
    #                     Faa = ffi$aa)
  }else{
    print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    print("Filtering tables")
    mfi <- mfi[-grep(",",mfi$ALT),]
    ffi <- ffi[-grep(",",ffi$ALT),]
    
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    mfi <- mfi[-AN0,]
    ffi <- ffi[-AN0,]
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    # print("Getting output FET table")
    # outdf <- data.frame(CHROM = mfi$CHROM,
    #                     POS = mfi$POS,
    #                     SITE = paste0(mfi$CHROM,":",mfi$POS),
    #                     MAA = mfi$AA,
    #                     MAa = mfi$Aa,
    #                     Maa = mfi$aa,
    #                     FAA = ffi$AA,
    #                     FAa = ffi$Aa,
    #                     Faa = ffi$aa)
  }
  
  print("Getting output HWE table")
  hwedf <- data.frame(CHROM = mfi$CHROM,
                      POS = as.numeric(mfi$POS),
                      SITE = paste0(mfi$CHROM,":",mfi$POS),
                      MAA = mfi$AA,
                      MAa = mfi$Aa,
                      Maa = mfi$aa,
                      FAA = ffi$AA,
                      FAa = ffi$Aa,
                      Faa = ffi$aa)
  
  
  # Remove population-level singletons (keep sex-level singletons) and non-polymorphic
  # sites
  
  if(length(which(hwedf$MAa + hwedf$Maa <= 1)) > 0){
    hwedf <- hwedf[-which(hwedf$MAa + hwedf$Maa <= 1),]
  }
  if(length(which(hwedf$FAa + hwedf$Faa <= 1)) > 0){
    hwedf <- hwedf[-which(hwedf$FAa + hwedf$Faa <= 1),]
  }
  
  
  print(head(hwedf))
  
  return(hwedf)
}

chisq_HWE <- function(indf){
  print("Getting HWE values")
  nM <- indf$MAA + indf$MAa + indf$Maa
  nF <- indf$FAA + indf$FAa + indf$Faa
  MA <- 2*indf$MAA + indf$MAa
  Ma <- 2*indf$Maa + indf$MAa
  FA <- 2*indf$FAA + indf$FAa
  Fa <- 2*indf$Faa + indf$FAa
  
  Mt <- 2*nM
  Ft <- 2*nF
  
  fMA <- MA/Mt
  fMa <- Ma/Mt
  
  fFA <- FA/Ft
  fFa <- Fa/Ft
  
  eMAA <- nM * (fMA^2)
  eMAa <- nM * 2 * fMA * fMa
  eMaa <- nM * (fMa^2)
  
  eFAA <- nF * (fFA^2)
  eFAa <- nF * 2 * fFA * fFa
  eFaa <- nF * (fFa^2)
  
  chisqstat_M <- (((indf$MAA - eMAA)^2)/eMAA) +
    (((indf$MAa - eMAa)^2)/eMAa) +
    (((indf$Maa - eMaa)^2)/eMaa)
  
  chisqstat_F <- (((indf$FAA - eFAA)^2)/eFAA) +
    (((indf$FAa - eFAa)^2)/eFAa) +
    (((indf$Faa - eFaa)^2)/eFaa)
  
  outdf <- indf[,1:3]
  
  outdf$chisq_M <- chisqstat_M
  outdf$chisq_F <- chisqstat_F
  
  return(outdf)
}

ramanujan_approx <- function(x){
  outvec <- rep(NA,length(x))
  outvec <- x*log(x) - x +
    (1/6)*(log((8*(x^3)) + (4*(x^2)) + x + (1/30))) +
    (log(pi)/2)
  outvec[which(x < 10)] <- log(factorial(x[which(x < 10)]))
  return(outvec)
}

HWE_exact_p <- function(vec){
  N <- sum(vec)
  
  # print(vec)
  
  nAA <- vec[1]
  nAB <- vec[2]
  nBB <- vec[3]
  
  nA <- 2*nAA + nAB
  nB <- 2*nBB + nAB
  
  # print(nA)
  # print(nB)
  
  ln_p <- nAB*log(2) +
    ramanujan_approx(N) +
    ramanujan_approx(nA) +
    ramanujan_approx(nB) -
    ramanujan_approx(nAA) -
    ramanujan_approx(nAB) -
    ramanujan_approx(nBB) -
    ramanujan_approx(2*N)
  
  p_true <- exp(ln_p)
  
  nA_nB <- c(as.numeric(nA),as.numeric(nB))
  # print(nA_nB)
  nA <- min(nA_nB)
  nB <- max(nA_nB)
  
  nAB_test <- seq(nA,0,by = -2)
  nAA_test <- (nA-nAB_test)/2
  nBB_test <- N-nAB_test-nAA_test
  
  ln_p_test <- nAB_test*log(2) +
    ramanujan_approx(N) +
    ramanujan_approx(nA) +
    ramanujan_approx(nB) -
    ramanujan_approx(nAA_test) -
    ramanujan_approx(nAB_test) -
    ramanujan_approx(nBB_test) -
    ramanujan_approx(2*N)
  
  p_test <- exp(ln_p_test)
  
  return(sum(p_test[which(p_test <= p_true)]))
}


getHWE_exact_chr <- function(chr){
  chisqtable <- data.frame(CHROM = c(),
                           POS = c(),
                           SITE = c(),
                           chisq_M = c(),
                           chisq_F = c())
  for(i in 0:chromblocks[chr]*1000){
    print(paste0("chr ",chr,", block ",i))
    countstable_i <- getGenotypeCounts(chr,i)
    # print(head(countstable_i))
    chisqtable_i <- countstable_i[,1:3]
    chisqtable_i$chisq_M <- NA
    chisqtable_i$chisq_F <- NA
    cat("\n")
    for(row in 1:nrow(chisqtable_i)){
      cat(row,"/",nrow(chisqtable_i),"   \r",sep = "")
      
      chisqtable_i$chisq_M[row] <- HWE_exact_p(countstable_i[row,4:6])
      chisqtable_i$chisq_F[row] <- HWE_exact_p(countstable_i[row,7:9])
    }
    cat("\n")
    # chisqtable_i$chisq_M <- apply(countstable_i[,4:6],1,function(x) HWE_exact_p(x))
    # chisqtable_i$chisq_F<- apply(countstable_i[,7:9],1,function(x) HWE_exact_p(x))
    chisqtable <- rbind(chisqtable,chisqtable_i)
    print(paste0("Writing table for block ",i))
    write.table(chisqtable_i,paste0("chr",chr,"/chr",chr,".HWE_exact.block",i,".txt"),
                sep = "\t",row.names = FALSE,quote = FALSE)
  }
  
  # print(head(chisqtable))
  
  chrgenes <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals.txt"),
                         sep = "\t",header = TRUE)
  
  # print(head(chrgenes))
  
  chrgenes$HWE_M <- NA
  chrgenes$HWE_F <- NA
  
  print(names(chisqtable))
  
  chisqtable$PVAL_M = pchisq(chisqtable$chisq_M,df = 1)
  chisqtable$PVAL_F = pchisq(chisqtable$chisq_F,df = 1)
  
  chisqtable$LOGP_M = -log(chisqtable$PVAL_M,base = 10)
  chisqtable$LOGP_F = -log(chisqtable$PVAL_F,base = 10)
  
  chisqtable$LOGP_M[which(chisqtable$LOGP_M == Inf)] <- 350
  chisqtable$LOGP_F[which(chisqtable$LOGP_F == Inf)] <- 350
  
  for(i in 1:nrow(chrgenes)){
    cat(i,"/",nrow(chrgenes),"\r")
    
    # print(i)
    # print(chrgenes$LOCATION[i])
    # print(which(chisqtable$POS == chrgenes$LOCATION[i]))
    chrgenes$HWE_M[i] <- chisqtable$chisq_M[which(chisqtable$POS == chrgenes$LOCATION[i])]
    chrgenes$HWE_F[i] <- chisqtable$chisq_F[which(chisqtable$POS == chrgenes$LOCATION[i])]
  }
  
  cat("\n")
  
  write.table(chrgenes,file = paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact.txt"),
              row.names = FALSE,quote = FALSE,sep = "\t")
  
  palette(c("black","red","blue"))
  # opar <- par()
  # par(oma = c(5,0,0,0))
  plot(chrgenes$LOCATION,chrgenes$HWE_M,
       pch = 1,col = factor(chrgenes$ANNOTATION),
       main = paste0("Chi-sq test for HWE values by gene for chr",chr,
                     "\n"),
       xlab = "chromosomal location (Mbp)",
       ylab = "HWE Chi-sq Test statistic",
       xaxt = "n")
  points(chrgenes$LOCATION,chrgenes$HWE_F,
         pch = 2,col = factor(chrgenes$ANNOTATION))
  axis(1,at = seq(0,2.5,by = 0.25)*1e8,labels = seq(0,250,25))
  # abline(h = 50)
  legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
         legend = c("In Gene Body","In Cis (within 1Mbp)","In Trans",
                    "Males","Females"),
         col = c("black","red","blue","black","black"),
         pch = c(16,16,16,1,2),
         cex = 0.7,bty = "n")
}

getHWE_chr <- function(chr){
  chisqtable <- data.frame(CHROM = c(),
                           POS = c(),
                           SITE = c(),
                           CHISQ_M = c(),
                           CHISQ_F = c())
  for(i in 0:chromblocks[chr]*1000){
    print(paste0("chr ",chr,", block ",i))
    countstable_i <- getGenotypeCounts(chr,i)
    chisqtable_i <- chisq_HWE(countstable_i)
    chisqtable <- rbind(chisqtable,chisqtable_i)
  }
  
  # print(head(chisqtable))
  
  chrgenes <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals.txt"),
                         sep = "\t",header = TRUE)
  
  # print(head(chrgenes))
  
  chrgenes$HWE_M <- NA
  chrgenes$HWE_F <- NA
  
  print(names(chisqtable))
  
  chisqtable$PVAL_M = pchisq(chisqtable$chisq_M,df = 1)
  chisqtable$PVAL_F = pchisq(chisqtable$chisq_F,df = 1)
  
  chisqtable$LOGP_M = -log(chisqtable$PVAL_M,base = 10)
  chisqtable$LOGP_F = -log(chisqtable$PVAL_F,base = 10)
  
  chisqtable$LOGP_M[which(chisqtable$LOGP_M == Inf)] <- 350
  chisqtable$LOGP_F[which(chisqtable$LOGP_F == Inf)] <- 350
  
  for(i in 1:nrow(chrgenes)){
    cat(i,"/",nrow(chrgenes),"\r")
    
    # print(i)
    # print(chrgenes$LOCATION[i])
    # print(which(chisqtable$POS == chrgenes$LOCATION[i]))
    chrgenes$HWE_M[i] <- chisqtable$chisq_M[which(chisqtable$POS == chrgenes$LOCATION[i])]
    chrgenes$HWE_F[i] <- chisqtable$chisq_F[which(chisqtable$POS == chrgenes$LOCATION[i])]
  }
  
  cat("\n")
  
  write.table(chrgenes,file = paste0("chr",chr,"/chr",chr,".MaxPvals_HWE.txt"),
              row.names = FALSE,quote = FALSE,sep = "\t")
  
  palette(c("black","red","blue"))
  # opar <- par()
  # par(oma = c(5,0,0,0))
  plot(chrgenes$LOCATION,chrgenes$HWE_M,
       pch = 1,col = factor(chrgenes$ANNOTATION),
       main = paste0("Chi-sq test for HWE values by gene for chr",chr,
                     "\n"),
       xlab = "chromosomal location (Mbp)",
       ylab = "HWE Chi-sq Test statistic",
       xaxt = "n")
  points(chrgenes$LOCATION,chrgenes$HWE_F,
         pch = 2,col = factor(chrgenes$ANNOTATION))
  axis(1,at = seq(0,2.5,by = 0.25)*1e8,labels = seq(0,250,25))
  # abline(h = 50)
  legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
         legend = c("In Gene Body","In Cis (within 1Mbp)","In Trans",
                    "Males","Females"),
         col = c("black","red","blue","black","black"),
         pch = c(16,16,16,1,2),
         cex = 0.7,bty = "n")
}

# getHWE_chr(1)
# getHWE_chr(2)

getHWE_site <- function(chr){
  i <- 0
  print(paste0("block",i))
  counttable_i <- getGenotypeCounts(chr,i)
  
  outtab <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals.txt"),
                       sep = "\t",header = TRUE)
  
  outtab$HWE_M <- NA
  outtab$HWE_F <- NA
  
  cat("\n")
  for(rowi in 1:nrow(outtab)){
    pos_i <- outtab$LOCATION[rowi]
    
    # print(paste0(rowi,"/",nrow(outtab)," (",pos_i,")"))
    cat(rowi,"/",nrow(outtab)," (",pos_i,")             \r")
    if(is.na(pos_i)){next}
    if(pos_i > max(counttable_i$POS)){
      i <- i+1000
      cat("\n")
      print(paste0("block",i))
      counttable_i <- getGenotypeCounts(chr,i)
      
      # print(head(counttable_i))
      # cat("\n\n")
      print(max(counttable_i$POS))
    }
    
    if(length(which(counttable_i$POS == pos_i)) == 0){
      next
    }
    outtab$HWE_M[rowi] <- HWE_exact_p(counttable_i[which(counttable_i$POS == pos_i),4:6])
    outtab$HWE_F[rowi] <- HWE_exact_p(counttable_i[which(counttable_i$POS == pos_i),7:9])
  }
  cat("\n")
  
  write.table(outtab,file = paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact.txt"),
              row.names = FALSE,quote = FALSE,sep = "\t")
}

getHW_Gene <- function(){
  
}

ramanujan_approx <- function(x){
  outvec <- rep(NA,length(x))
  outvec <- x*log(x) - x +
    (1/6)*(log((8*(x^3)) + (4*(x^2)) + x + (1/30))) +
    (log(pi)/2)
  outvec[which(x < 10)] <- log(factorial(x[which(x < 10)]))
  return(outvec)
}

getGenotypeCounts <- function(chr,block){
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  # Function for getting male and female count files
  
  # Input:  chr = chromosome number
  #         block = block number
  
  # Output: single data frame with chr, pos, chr:pos, M Ref, M Alt, F Ref, F Alt
  # (Ref and Alt are allele counts for Ref and Alt allele in each sex)
  
  # Read in tables
  
  if(plink){
    print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    print(head(mfi))
    print(head(ffi))
    
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- sub(".*:","",mfi$SITE)
    ffi$POS <- sub(".*:","",ffi$SITE)
    
    if(nrow(mfi) != nrow(ffi)){
      POSkeep_m <- which(mfi$POS %in% ffi$POS)
      POSkeep_f <- which(ffi$POS %in% mfi$POS)
      mfi <- mfi[POSkeep_m,]
      ffi <- ffi[POSkeep_f,]
    }
    
    print(head(mfi))
    print(head(ffi))
    
    print(nrow(mfi))
    print(nrow(ffi))
    
    if(nrow(mfi) == 0 | nrow(ffi) == 0){
      outdf <- data.frame(CHROM = chr,
                          POS = 0,
                          SITE = paste0("chr",chr,":0"),
                          MAA = c(100),
                          MAa = c(200),
                          Maa = c(100),
                          FAA = c(100),
                          FAa = c(200),
                          Faa = c(100))
      return(outdf)
    }
    
    # print(length(which(duplicated(mfi$POS))))
    # print(length(which(duplicated(ffi$POS))))
    # 
    # if(length(which(duplicated(mfi$POS))) > 0){mfi <- mfi[-which(duplicated(mfi$POS)),]}
    # if(length(which(duplicated(ffi$POS))) > 0){ffi <- ffi[-which(duplicated(ffi$POS)),]}
    
    print("Filtering tables")
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    mfi <- mfi[-AN0,]
    ffi <- ffi[-AN0,]
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    
    # print("Getting output FET table")
    # outdf <- data.frame(CHROM = mfi$CHROM,
    #                     POS = mfi$POS,
    #                     SITE = mfi$SITE,
    #                     MAA = mfi$AA,
    #                     MAa = mfi$Aa,
    #                     Maa = mfi$aa,
    #                     FAA = ffi$AA,
    #                     FAa = ffi$Aa,
    #                     Faa = ffi$aa)
  }else{
    print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    print("Filtering tables")
    mfi <- mfi[-grep(",",mfi$ALT),]
    ffi <- ffi[-grep(",",ffi$ALT),]
    
    AN0 <- which(mfi$AN == 0 | ffi$AN == 0)
    mfi <- mfi[-AN0,]
    ffi <- ffi[-AN0,]
    
    mfi$AC <- as.numeric(mfi$AC)
    ffi$AC <- as.numeric(ffi$AC)
    
    # print("Getting output FET table")
    # outdf <- data.frame(CHROM = mfi$CHROM,
    #                     POS = mfi$POS,
    #                     SITE = paste0(mfi$CHROM,":",mfi$POS),
    #                     MAA = mfi$AA,
    #                     MAa = mfi$Aa,
    #                     Maa = mfi$aa,
    #                     FAA = ffi$AA,
    #                     FAa = ffi$Aa,
    #                     Faa = ffi$aa)
  }
  
  print("Getting output HWE table")
  hwedf <- data.frame(CHROM = mfi$CHROM,
                      POS = as.numeric(mfi$POS),
                      SITE = paste0(mfi$CHROM,":",mfi$POS),
                      MAA = mfi$AA,
                      MAa = mfi$Aa,
                      Maa = mfi$aa,
                      FAA = ffi$AA,
                      FAa = ffi$Aa,
                      Faa = ffi$aa)
  
  
  # Remove population-level singletons (keep sex-level singletons) and non-polymorphic
  # sites
  
  hwedf <- hwedf[-which(hwedf$MAa + hwedf$Maa <= 1),]
  hwedf <- hwedf[-which(hwedf$FAa + hwedf$Faa <= 1),]
  
  print(head(hwedf))
  
  return(hwedf)
}

HWE_exact_p_NEW <- function(vec){
  # From equation 1 in Wigginton, Cutler and Abecasis, Am J Hum Genet. 2005
  N <- sum(vec)
  
  # print(vec)
  
  nAA <- vec[1]
  nAB <- vec[2]
  nBB <- vec[3]
  
  nA <- 2*nAA + nAB
  nB <- 2*nBB + nAB
  
  # print(nA)
  # print(nB)
  
  ln_p <- nAB*log(2) +
    ramanujan_approx(N) +
    ramanujan_approx(nA) +
    ramanujan_approx(nB) -
    ramanujan_approx(nAA) -
    ramanujan_approx(nAB) -
    ramanujan_approx(nBB) -
    ramanujan_approx(2*N)
  
  p_true <- exp(ln_p)
  
  nA_nB <- c(as.numeric(nA),as.numeric(nB))
  # print(nA_nB)
  nA <- min(nA_nB)
  nB <- max(nA_nB)
  
  nAB_test <- seq(nA,0,by = -2)
  nAA_test <- (nA-nAB_test)/2
  nBB_test <- N-nAB_test-nAA_test
  
  ln_p_test <- nAB_test*log(2) +
    ramanujan_approx(N) +
    ramanujan_approx(nA) +
    ramanujan_approx(nB) -
    ramanujan_approx(nAA_test) -
    ramanujan_approx(nAB_test) -
    ramanujan_approx(nBB_test) -
    ramanujan_approx(2*N)
  
  p_test <- exp(ln_p_test)
  
  return(sum(p_test[which(p_test <= p_true)]))
  
}

#### AF Concordance ####

getAFconcordance_UKB <- function(chr){
  warningpos <- c()
  warninglens <- c()
  
  print(paste0("chr",chr))
  outtab <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact.txt"),
                       sep = "\t",header = TRUE)
  
  outtab$AFCONC <- NA
  
  gnomADtab <- gnomADINFO[which(gnomADINFO$CHROM == paste0("chr",chr)),]
  if(length(which(duplicated(gnomADtab$POS))) > 0){
    gnomADtab <- gnomADtab[-which(duplicated(gnomADtab$POS)),]
  }
  
  cat("\n")
  
  for(i in 1:nrow(outtab)){
    # print(paste0(i,"/",nrow(outtab),"\r"))
    cat("finished",i,"/",nrow(outtab),"\r")
    if(outtab$LOCATION[i] %in% gnomADtab$POS){
      gnomADtabAF <- gnomADtab$AF_nfe_XY[which(gnomADtab$POS == outtab$LOCATION[i])] -
        gnomADtab$AF_nfe_XX[which(gnomADtab$POS == outtab$LOCATION[i])]
      # print(gnomADtabAF)
    }else{
      gnomADtabAF <- 0
    }
    
    outtab$AFCONC[i] <- sign(outtab$AFDIFF[i]) == sign(gnomADtabAF)
    # print(sign(outtab$AFDIFF[i]) == sign(gnomADtabAF))
    if(length(sign(outtab$AFDIFF[i]) == sign(gnomADtabAF)) > 1){
      cat("\n")
      print(outtab$LOCATION[i])
      print(gnomADtabAF)
      print(outtab$AFDIFF[i])
      print(sign(outtab$AFDIFF[i]) == sign(gnomADtabAF))
      warningpos <- c(warningpos,outtab$LOCATION[i])
      warninglens <- c(warninglens,length(sign(outtab$AFDIFF[i]) == sign(gnomADtabAF)))
      cat("\n")
    }
  }
  
  cat("\n\n")
  
  print(paste0("AF Concordant Sites: ",length(which(outtab$AFCONC)),"/",nrow(outtab)))
  # print(paste0("WARNING POS",warningpos,":len",warninglens))
  
  write.table(outtab,file = paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc.txt"),
              row.names = FALSE,quote = FALSE,sep = "\t")
  
}

getAFconcordance_gnomAD <- function(chr){
  print(paste0("chr",chr))
  outtab <- read.table(paste0("C:/Users/mattj/Desktop/UTA/HumanSperm/gnomAD/MaxPvals/",
                              "chr",chr,".MaxPvals.gnomAD.chisq.txt"),
                       sep = "\t",header = TRUE)
  
  outtab$AFCONC <- NA
  
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  block <- 0
  cat("\n")
  cat("block",block,"\n")
  if(plink){
    # print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print(head(mfi))
    # print(head(ffi))
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- sub(".*:","",mfi$SITE)
    ffi$POS <- sub(".*:","",ffi$SITE)
    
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
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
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
                       MAF = mfi$AF,
                       FAF = ffi$AF,
                       AFDIFF = mfi$AF - ffi$AF)
  
  for(i in 1:chromblocks[chr]){
    block <- i*1000
    cat("block",block,"\n")
    if(plink){
      # print("Reading in male table")
      mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                   delim = "\t",
                   col_types = "ccccddcddd")
      
      # print("Reading in female table")
      ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                   delim = "\t",
                   col_types = "ccccddcddd")
      
      # print(head(mfi))
      # print(head(ffi))
      
      mfi$CHROM <- paste0("chr",mfi$CHROM)
      ffi$CHROM <- paste0("chr",ffi$CHROM)
      
      mfi$POS <- sub(".*:","",mfi$SITE)
      ffi$POS <- sub(".*:","",ffi$SITE)
      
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
      mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                   delim = "\t",show_col_types = FALSE)
      
      # print("Reading in female table")
      ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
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
                           MAF = mfi$AF,
                           FAF = ffi$AF,
                           AFDIFF = mfi$AF - ffi$AF)
    
    UKBtab <- rbind(UKBtab,UKBtab_i)
  }
  
  cat("\n")
  
  for(i in 1:nrow(outtab)){
    cat("finished",i,"/",nrow(outtab),"\r")
    if(outtab$LOCATION[i] %in% UKBtab$POS){
      UKBtabAF <- UKBtab$AFDIFF[which(UKBtab$POS == outtab$LOCATION[i])]
      # print(gnomADtabAF)
    }else{
      UKBtabAF <- 0
    }
    
    outtab$AFCONC[i] <- sign(outtab$AFDIFF[i]) == sign(UKBtabAF)
    # print(sign(outtab$AFDIFF) == sign(gnomADtabAF))
  }
  
  cat("\n\n")
  
  print(paste0("AF Concordant Sites: ",length(which(outtab$AFCONC)),"/",nrow(outtab)))
  
  write.table(outtab,file = paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc_gnomAD.txt"),
              row.names = FALSE,quote = FALSE,sep = "\t")
  
}

getAFconcordance_both <- function(chr){
  # chr <- as.numeric(sub("chr","",annot$seqname[which(annot$GeneName == gene)]))
  
  cat("\n")
  
  cat("Getting gnomAD table for chr",chr,"\n")
  gnomADout <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc_gnomAD.txt"),
                          sep = "\t",header = TRUE)
  
  gnomADtab <- gnomADINFO[which(gnomADINFO$CHROM == paste0("chr",chr)),]
  if(length(which(duplicated(gnomADtab$POS))) > 0){
    gnomADtab <- gnomADtab[-which(duplicated(gnomADtab$POS)),]
  }
  
  UKBout <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc.txt"),
                       sep = "\t",header = TRUE)
  
  cat("Getting UKB table")
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  block <- 0
  cat("\n")
  cat("block",block,"\n")
  if(plink){
    # print("Reading in male table")
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                 delim = "\t",
                 col_types = "ccccddcddd")
    
    # print(head(mfi))
    # print(head(ffi))
    
    mfi$CHROM <- paste0("chr",mfi$CHROM)
    ffi$CHROM <- paste0("chr",ffi$CHROM)
    
    mfi$POS <- sub(".*:","",mfi$SITE)
    ffi$POS <- sub(".*:","",ffi$SITE)
    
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
    mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                 delim = "\t",show_col_types = FALSE)
    
    # print("Reading in female table")
    ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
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
                       MAF = mfi$AF,
                       FAF = ffi$AF,
                       AFDIFF = mfi$AF - ffi$AF)
  UKBtab$POS <- as.numeric(UKBtab$POS)
  
  for(gene in UKBout$GENE){
    cat(gene,"on chr",chr,
        "(gene",which(UKBout$GENE == gene),"/",length(UKBout$GENE),
        ")                        \r")
    gnomADsite <- gnomADout$LOCATION[which(gnomADout$GENE == gene)]
    UKBsite <- UKBout$LOCATION[which(UKBout$GENE == gene)]
    
    if(is.na(UKBsite) | is.na(gnomADsite)){next}
    
    # cat("gnomAD site =",gnomADsite,"\n")
    # cat("UKB site =",UKBsite,"\n")
    
    if(UKBsite > max(UKBtab$POS)){
      block <- block+1000
      cat("\n")
      cat("block",block,"\n")
      if(plink){
        # print("Reading in male table")
        mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.PLINK.",block,".txt"),
                     delim = "\t",
                     col_types = "ccccddcddd")
        
        # print("Reading in female table")
        ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.PLINK.",block,".txt"),
                     delim = "\t",
                     col_types = "ccccddcddd")
        
        # print(head(mfi))
        # print(head(ffi))
        
        mfi$CHROM <- paste0("chr",mfi$CHROM)
        ffi$CHROM <- paste0("chr",ffi$CHROM)
        
        mfi$POS <- sub(".*:","",mfi$SITE)
        ffi$POS <- sub(".*:","",ffi$SITE)
        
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
        mfi <- vroom(paste0("chr",chr,"/chr",chr,".Male.Genotypes.all.",block,".txt"),
                     delim = "\t",show_col_types = FALSE)
        
        # print("Reading in female table")
        ffi <- vroom(paste0("chr",chr,"/chr",chr,".Female.Genotypes.all.",block,".txt"),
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
                           MAF = mfi$AF,
                           FAF = ffi$AF,
                           AFDIFF = mfi$AF - ffi$AF)
      
      UKBtab$POS <- as.numeric(UKBtab$POS)
    }
    
    if(!(UKBsite %in% gnomADtab$POS)){
      UKB_gnomADm <- 0
      UKB_gnomADf <- 0
    }else{
      UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
      UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
    }
    if(!(gnomADsite %in% UKBtab$POS)){
      gnomAD_UKBm <- 0
      gnomAD_UKBf <- 0
    }else{
      gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
      gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
    }
    
    UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
    UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
    gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
    gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
    
    if(length(sign(UKB_UKBm - UKB_UKBf) == sign(UKB_gnomADm - UKB_gnomADf)) == 0){
      UKBout$AFCONC[which(UKBout$GENE == gene)] <- FALSE
    }else{
      UKBout$AFCONC[which(UKBout$GENE == gene)] <- sign(UKB_UKBm - UKB_UKBf) == sign(UKB_gnomADm - UKB_gnomADf)
    }
    if(length(sign(gnomAD_UKBm - gnomAD_UKBf) == sign(gnomAD_gnomADm - gnomAD_gnomADf)) == 0){
      gnomADout$AFCONC[which(gnomADout$GENE == gene)] <- FALSE
    }else{
      gnomADout$AFCONC[which(gnomADout$GENE == gene)] <- sign(gnomAD_UKBm - gnomAD_UKBf) == sign(gnomAD_gnomADm - gnomAD_gnomADf)
    }
    
  }
  
  
  write.table(gnomADout,file = paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc_gnomAD.NEW.txt"),
              row.names = FALSE,quote = FALSE,sep = "\t")
  write.table(UKBout,file = paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc_UKB.NEW.txt"),
              row.names = FALSE,quote = FALSE,sep = "\t")
  
  cat("\n\n")
}

#### GET GENES OF INTEREST ####

getGenesofInterest <- function(chr,
                               threshold_UKB = 15,threshold_gnomAD = 50,
                               threshold_HWE = 125){
  gnomADtab <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc_gnomAD.NEW.txt"),
                          sep = "\t",header = TRUE)
  
  gnomADtab$MAX[which(gnomADtab$MAX == Inf)] <- 350
  
  topgenesthresh_gnomAD <- gnomADtab$GENE[which(gnomADtab$MAX >= threshold_gnomAD)]
  topgenesAFsign_gnomAD <- sign(gnomADtab$AFDIFF[which(gnomADtab$MAX >= threshold_gnomAD)])
  
  UKBtab <- read.table(paste0("chr",chr,"/chr",chr,".MaxPvals_HWE_exact_AFconc_UKB.NEW.txt"),
                       sep = "\t",header = TRUE)
  
  UKBtab$MAX[which(UKBtab$MAX == Inf)] <- 350
  
  logHWEm <- -log(UKBtab$HWE_M,base = 10)
  logHWEm[which(logHWEm == Inf)] <- 350
  logHWEf <- -log(UKBtab$HWE_F,base = 10)
  logHWEf[which(logHWEf == Inf)] <- 350
  
  plottab <- data.frame(GENE = UKBtab$GENE,
                        LOCATION = UKBtab$LOCATION,
                        ANNOTATION = UKBtab$ANNOTATION,
                        p_UKB = UKBtab$MAX,
                        p_gnomAD = gnomADtab$MAX,
                        p_HWEm = logHWEm,
                        p_HWEf = logHWEf,
                        AFdiff_UKB = UKBtab$AFCONC,
                        AFdiff_gnomAD = gnomADtab$AFCONC)
  
  plottab$linecols <- NA
  
  plottab$linecols[which(plottab$p_gnomAD >= threshold_gnomAD)] <- "MISMATCH"
  plottab$linecols[which(plottab$p_gnomAD >= threshold_gnomAD &
                           plottab$p_UKB >= threshold_UKB &
                           !plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)] <- "DISCORDANT"
  plottab$linecols[which(plottab$p_gnomAD >= threshold_gnomAD &
                           plottab$p_UKB >= threshold_UKB &
                           plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)] <- "UKB"
  plottab$linecols[which(plottab$p_gnomAD >= threshold_gnomAD &
                           plottab$p_UKB >= threshold_UKB &
                           !plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)] <- "GNOMAD"
  plottab$linecols[which(plottab$p_gnomAD >= threshold_gnomAD &
                           plottab$p_UKB >= threshold_UKB &
                           plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)] <- "CONCORDANT"
  
  plottab$linecols[which(!is.na(plottab$linecols))] <-
    factor(plottab$linecols[which(!is.na(plottab$linecols))],
           levels = c("CONCORDANT","GNOMAD","UKB","DISCORDANT","MISMATCH"))
  
  # print(head(plottab))
  # 
  # print(unique(plottab$linecols))
  # 
  # print(plottab$LOCATION[which(!is.na(plottab$linecols))])
  
  palette(c("darkred","red","hotpink"))
  # opar <- par()
  # par(oma = c(5,0,0,0))
  plot(plottab$LOCATION,plottab$p_UKB,
       pch = 16,col = factor(plottab$ANNOTATION),
       main = paste0("Chi-sq test p-values by gene for chr",chr,"\n\n"),
       xlab = "chromosomal location (Mbp)",
       ylab = expression(-log[10]*"(chi-sq p-value)"),
       xaxt = "n",yaxt = "n",ylim = c(0,375))
  points(plottab$LOCATION[which(plottab$p_UKB < threshold_UKB)],
         plottab$p_UKB[which(plottab$p_UKB < threshold_UKB)],
         pch = 16,col = "grey")
  palette(c("darkgreen","darkblue","steelblue","orange","grey"))
  axis(1,at = seq(0,2.5,by = 0.25)*1e8,labels = seq(0,250,25))
  axis(2,at = seq(0,350,by = 50),labels = c("0","","100","","200","","300",""))
  # abline(v = plottab$LOCATION[which(!is.na(plottab$linecols))],
  #        lty = "dashed",col = plottab$linecols[which(!is.na(plottab$linecols))],
  #        lwd = 2)
  abline(v = plottab$LOCATION[which(plottab$linecols == 5)],
         lty = "dashed",col = 5,lwd = 2)
  abline(v = plottab$LOCATION[which(plottab$linecols == 4)],
         lty = "dashed",col = 4,lwd = 2)
  abline(v = plottab$LOCATION[which(plottab$linecols == 3)],
         lty = "dashed",col = 3,lwd = 2)
  abline(v = plottab$LOCATION[which(plottab$linecols == 2)],
         lty = "dashed",col = 2,lwd = 2)
  abline(v = plottab$LOCATION[which(plottab$linecols == 1)],
         lty = "dashed",col = 1,lwd = 2)
  text(plottab$LOCATION[which(plottab$p_UKB >= threshold_UKB &
                                plottab$p_gnomAD >= threshold_gnomAD &
                                plottab$p_HWEm >= threshold_HWE &
                                plottab$p_HWEf < threshold_HWE)],375,
       labels = "*",col = "darkorchid",adj = 0.5,cex = 1.5)
  text(plottab$LOCATION[which(plottab$p_UKB >= threshold_UKB &
                                plottab$p_gnomAD >= threshold_gnomAD &
                                plottab$p_HWEm >= threshold_HWE &
                                plottab$p_HWEf < threshold_HWE)],370,
       labels = "m",col = "darkorchid",adj = -0.5,cex = 0.5)
  text(plottab$LOCATION[which(plottab$p_UKB >= threshold_UKB &
                                plottab$p_gnomAD >= threshold_gnomAD &
                                plottab$p_HWEf >= threshold_HWE &
                                plottab$p_HWEm < threshold_HWE)],375,
       labels = "*",col = "darkorchid",adj = 0.5,cex = 1.5)
  text(plottab$LOCATION[which(plottab$p_UKB >= threshold_UKB &
                                plottab$p_gnomAD >= threshold_gnomAD &
                                plottab$p_HWEf >= threshold_HWE &
                                plottab$p_HWEm < threshold_HWE)],370,
       labels = "f",col = "darkorchid",adj = -1.5,cex = 0.5)
  text(plottab$LOCATION[which(plottab$p_UKB >= threshold_UKB &
                                plottab$p_gnomAD >= threshold_gnomAD &
                                plottab$p_HWEm >= threshold_HWE &
                                plottab$p_HWEf >= threshold_HWE)],375,
       labels = "*",col = "darkorchid", adj = 0.5,cex = 1.5)
  # abline(h = 50)
  legendorder <- matrix(1:9,ncol = 3,byrow = TRUE)
  legend("top",xpd = TRUE,inset = c(0,-0.15),
         legend = c("In Gene Body","In Cis (within 1Mbp)","In Trans",
                    "Concordant AF diff","gnomAD Concordant","UKB Concordant",
                    "Discordant","Significant in gnomAD only",NA)[legendorder],
         col = c("brown","red","hotpink",
                 "darkgreen","darkblue","steelblue",
                 "orange","grey",NA)[legendorder],
         pch = c(16,16,16,NA,NA,NA,NA,NA,NA,NA)[legendorder],
         lty = c(NA,NA,NA,"dotted","dotted","dotted","dotted","dotted",NA)[legendorder],
         lwd = c(NA,NA,NA,2,2,2,2,2,NA)[legendorder],
         cex = 0.6,bty = "n",ncol = 3)
  
  # par(opar)
  cat("\n\n ---------------------------------------------------\n\n")
  cat("\nGENES OF INTEREST IN CHR ",chr," (p < 10^-",threshold_gnomAD,";",threshold_UKB,")\n\n",sep = "")
  cat("Significant in UKB and gnomAD, Concordant AF-diff signs\n")
  if(length(which(plottab$p_gnomAD >= threshold_gnomAD &
                  plottab$p_UKB >= threshold_UKB &
                  plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)) == 0){
    cat("\tN/A\n")
  }else{
    cat(paste("\t",plottab$GENE[which(plottab$p_gnomAD >= threshold_gnomAD &
                                        plottab$p_UKB >= threshold_UKB &
                                        plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              plottab$p_HWEm[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              plottab$p_HWEf[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              plottab$LOCATION[which(plottab$p_gnomAD >= threshold_gnomAD &
                                       plottab$p_UKB >= threshold_UKB &
                                       plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              collapse = "\n"))
    cat("\n")
  }
  cat("\nSignificant in UKB and gnomAD, Condordant AF-diff signs for UKB site only\n")
  if(length(which(plottab$p_gnomAD >= threshold_gnomAD &
                  plottab$p_UKB >= threshold_UKB &
                  plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)) == 0){
    cat("\tN/A\n")
  }else{
    cat(paste("\t",plottab$GENE[which(plottab$p_gnomAD >= threshold_gnomAD &
                                        plottab$p_UKB >= threshold_UKB &
                                        plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              plottab$p_HWEm[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              plottab$p_HWEf[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              plottab$LOCATION[which(plottab$p_gnomAD >= threshold_gnomAD &
                                       plottab$p_UKB >= threshold_UKB &
                                       plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              collapse = "\n"))
    cat("\n")
  }
  cat("\nSignificant in UKB and gnomAD, Condordant AF-diff signs for gnomAD site only\n")
  if(length(which(plottab$p_gnomAD >= threshold_gnomAD &
                  plottab$p_UKB >= threshold_UKB &
                  !plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)) == 0){
    cat("\tN/A\n")
  }else{
    cat(paste("\t",plottab$GENE[which(plottab$p_gnomAD >= threshold_gnomAD &
                                        plottab$p_UKB >= threshold_UKB &
                                        !plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              plottab$p_HWEm[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     !plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              plottab$p_HWEf[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     !plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              plottab$LOCATION[which(plottab$p_gnomAD >= threshold_gnomAD &
                                       plottab$p_UKB >= threshold_UKB &
                                       !plottab$AFdiff_UKB & plottab$AFdiff_gnomAD)],
              collapse = "\n"))
    cat("\n")
  }
  cat("\nSignificant in UKB and gnomAD, Discordant AF-diff signs\n")
  if(length(which(plottab$p_gnomAD >= threshold_gnomAD &
                  plottab$p_UKB >= threshold_UKB &
                  !plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)) == 0){
    cat("\tN/A\n")
  }else{
    cat(paste("\t",plottab$GENE[which(plottab$p_gnomAD >= threshold_gnomAD &
                                        plottab$p_UKB >= threshold_UKB &
                                        !plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              plottab$p_HWEm[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     !plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              plottab$p_HWEf[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB &
                                     !plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              plottab$LOCATION[which(plottab$p_gnomAD >= threshold_gnomAD &
                                       plottab$p_UKB >= threshold_UKB &
                                       !plottab$AFdiff_UKB & !plottab$AFdiff_gnomAD)],
              collapse = "\n"))
    cat("\n")
  }
  cat("\nSignificant in UKB only\n")
  if(length(which(plottab$p_gnomAD < threshold_gnomAD &
                  plottab$p_UKB >= threshold_UKB)) == 0){
    cat("\tN/A\n")
  }else{
    cat(paste("\t",plottab$GENE[which(plottab$p_gnomAD < threshold_gnomAD &
                                        plottab$p_UKB >= threshold_UKB)],
              plottab$p_HWEm[which(plottab$p_gnomAD < threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB)],
              plottab$p_HWEf[which(plottab$p_gnomAD < threshold_gnomAD &
                                     plottab$p_UKB >= threshold_UKB)],
              plottab$LOCATION[which(plottab$p_gnomAD < threshold_gnomAD &
                                       plottab$p_UKB >= threshold_UKB)],
              collapse = "\n"))
    cat("\n")
  }
  cat("\n\nSignificant in gnomAD only\n")
  if(length(which(plottab$p_gnomAD >= threshold_gnomAD &
                  plottab$p_UKB < threshold_UKB)) == 0){
    cat("\tN/A\n")
  }else{
    cat(paste("\t",plottab$GENE[which(plottab$p_gnomAD >= threshold_gnomAD &
                                        plottab$p_UKB < threshold_UKB)],
              plottab$p_HWEm[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB < threshold_UKB)],
              plottab$p_HWEf[which(plottab$p_gnomAD >= threshold_gnomAD &
                                     plottab$p_UKB < threshold_UKB)],
              plottab$LOCATION[which(plottab$p_gnomAD >= threshold_gnomAD &
                                       plottab$p_UKB < threshold_UKB)],
              collapse = "\n"))
    cat("\n")
  }
  
  
}

get_legend <- function(my_plot){
  tmp <- ggplot_gtable(ggplot_build(my_plot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}

signcat <- function(inval){
  if(inval == 1){return("+")}
  if(inval == -1){return("-")}
  if(inval == 0){return("0")}
}

getAFPlot <- function(gene,threshold_UKB = 15,threshold_gnomAD = 47){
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
  if(annot$seqname[which(annot$GeneName == gene)] == annot$seqname[which(annot$GeneName == gene) - 1]){
    siterange[1] <- round(median(c(annot$start[which(annot$GeneName == gene)],annot$end[which(annot$GeneName == gene) - 1])))
  }else{siterange[1] <- 0}
  if(annot$seqname[which(annot$GeneName == gene)] == annot$seqname[which(annot$GeneName == gene) + 1]){
    siterange[2] <- round(median(c(annot$end[which(annot$GeneName == gene)],annot$start[which(annot$GeneName == gene) + 1])))
  }else{siterange[2] <- chromlengths[as.numeric(sub("chr","",annot$seqname[which(annot$GeneName == gene)]))]}
  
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
    }
  }
  
  UKBtab$POS <- as.numeric(UKBtab$POS)
  
  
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
  # if(length(which(duplicated(mfiAoU$POS))) > 0){mfiAoU <- mfiAoU[-which(duplicated(mfiAoU$POS)),]}
  # if(length(which(duplicated(ffiAoU$POS))) > 0){ffiAoU <- ffiAoU[-which(duplicated(ffiAoU$POS)),]}
  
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
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  print(max(UKBcol,na.rm = TRUE))
  print(max(gnomADcol,na.rm = TRUE))
  print(max(AoUcol,na.rm = TRUE))
  
  print(summary(UKBcol))
  print(summary(gnomADcol))
  print(summary(AoUcol))
  print(summary(UKBcol/5))
  print(summary(gnomADcol/5))
  print(summary(AoUcol/5))
  
  cat("Allele Freq Diff Concordance\n")
  cat("database\tgnomAD\tUKB\tAoU\n")
  cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  gnomADplot <- ggplot() + 
    geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
                  xmax = annot$end[which(annot$GeneName == gene)]/1000000,
                  ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
    annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
             y = max(plotdf$gnomADy),label = gene,
             color = "darkgrey",hjust = 0) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkturquoise") +
    geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol/5),
               color = rgb(0,0,0,0.25),shape = 16) +
    theme_light() + theme(panel.grid = element_blank()) +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          legend.position = "none") +
    labs(y = "gnomAD") +scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.05,0.134,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(1,2))
  
  UKBplot <- ggplot() + 
    geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
                  xmax = annot$end[which(annot$GeneName == gene)]/1000000,
                  ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkturquoise") +
    geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),
               color = rgb(0,0,0,0.25),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "bottom") +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank()) +
    labs(y = "UKB") + scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    guides(size = guide_legend()) +
    scale_size_continuous(range = c(1,2),
                          labels = c("1","","","",expression(10^-350)),
                          name = "Chi-squared test p-value")
  
  
  x_breaks <- seq(siterange[1],siterange[2],length.out = 10)/1000000
  
  AoUplot <- ggplot() + 
    geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
                  xmax = annot$end[which(annot$GeneName == gene)]/1000000,
                  ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkturquoise") +
    geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol/5),
               color = rgb(0,0,0,0.25),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "none") +
    labs(x = paste0("Position on chr",chr," (Mbp)"),y = "AoU") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_x_continuous(labels = label_number(accuracy = 0.01),
                       breaks = x_breaks) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.012,0.038,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(1,2)) +
    coord_cartesian(ylim = c(-0.4,0.3))
  
  
  cbardf <- data.frame(xvals = allSites/1000000,
                       yvals = UKBy,
                       UKBcol = UKBcol/350)
  
  # legendplot <- ggplot() + 
  #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  #                 ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  #              shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank()) +
  #   labs(y = "UKB",
  #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #   #                       values = c(0,0.33,0.66,1),
  #   #                       rescaler = function(x,...) rescale(x,...),
  #   #                       limits = c(0,1),
  #   #                       breaks = c(0,0.33,0.66,1),
  #   #                       labels = c(0,90,99,1)) +
  #   scale_size_continuous(range = c(0,2),
  #                         breaks = c(0,0.5,1,1.5,2),
  #                         labels = c("1","","","","0"),
  #                         name = "Chi-square P-value")
  
  common_legend <- get_legend(UKBplot)
  
  # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  #                               "indicates genes putatively under SAS"),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  
  main_title <- textGrob(paste0("Signals of LD around sites putatively under sex-differential selection"),
                         gp = gpar(fontsize = 14, fontface = "bold"))
  
  y_title <- textGrob("Allele Freq Difference (Male - Female)",
                      rot = 90, gp = gpar(fontsize = 12))
  
  fullplot <- grid.arrange(gnomADplot,UKBplot + theme(legend.position = "none"),AoUplot,common_legend,
                           ncol = 1,heights = c(3.1,3.1,3.1,0.7),
                           top = main_title,left = y_title)
  
  # print(fullplot)
  
  ggsave(paste0("Figs/",gene,"_AFdiff.png"),
         plot = fullplot, width = 8, height = 8, units = "in", dpi = 300)
  
  gc(verbose = FALSE)
  
}

getAFPlot_NEW <- function(gene,threshold_UKB = 15,threshold_gnomAD = 47){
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
    }
  }
  
  UKBtab$POS <- as.numeric(UKBtab$POS)
  
  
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
  # if(length(which(duplicated(mfiAoU$POS))) > 0){mfiAoU <- mfiAoU[-which(duplicated(mfiAoU$POS)),]}
  # if(length(which(duplicated(ffiAoU$POS))) > 0){ffiAoU <- ffiAoU[-which(duplicated(ffiAoU$POS)),]}
  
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
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  print(max(UKBcol,na.rm = TRUE))
  print(max(gnomADcol,na.rm = TRUE))
  print(max(AoUcol,na.rm = TRUE))
  
  print(summary(UKBcol))
  print(summary(gnomADcol))
  print(summary(AoUcol))
  print(summary(UKBcol/5))
  print(summary(gnomADcol/5))
  print(summary(AoUcol/5))
  
  cat("Allele Freq Diff Concordance\n")
  cat("database\tgnomAD\tUKB\tAoU\n")
  cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  gnomADplot <- ggplot() + 
    geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
                  xmax = annot$end[which(annot$GeneName == gene)]/1000000,
                  ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
    annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
             y = max(plotdf$gnomADy),label = gene,
             color = "darkgrey",hjust = 0) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "darkturquoise") +
    geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank()) +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          legend.position = "none") +
    labs(y = "gnomAD") +scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.05,0.134,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2))
  
  UKBplot <- ggplot() + 
    geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
                  xmax = annot$end[which(annot$GeneName == gene)]/1000000,
                  ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "darkturquoise") +
    geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "bottom") +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank()) +
    labs(y = "UKB") + scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    guides(size = guide_legend()) +
    scale_size_continuous(range = c(0,2),
                          labels = c("1","","","",expression(10^-350)),
                          name = "Chi-squared test p-value")
  
  
  x_breaks <- seq(siterange[1],siterange[2],length.out = 10)/1000000
  
  AoUplot <- ggplot() + 
    geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
                  xmax = annot$end[which(annot$GeneName == gene)]/1000000,
                  ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "darkturquoise") +
    geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "none") +
    labs(x = paste0("Position on chr",chr," (Mbp)"),y = "AoU") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_x_continuous(labels = label_number(accuracy = 0.01),
                       breaks = x_breaks) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.012,0.038,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2)) +
    coord_cartesian(ylim = c(-0.4,0.3))
  
  
  cbardf <- data.frame(xvals = allSites/1000000,
                       yvals = UKBy,
                       UKBcol = UKBcol/350)
  
  # legendplot <- ggplot() + 
  #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  #                 ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  #              shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank()) +
  #   labs(y = "UKB",
  #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #   #                       values = c(0,0.33,0.66,1),
  #   #                       rescaler = function(x,...) rescale(x,...),
  #   #                       limits = c(0,1),
  #   #                       breaks = c(0,0.33,0.66,1),
  #   #                       labels = c(0,90,99,1)) +
  #   scale_size_continuous(range = c(0,2),
  #                         breaks = c(0,0.5,1,1.5,2),
  #                         labels = c("1","","","","0"),
  #                         name = "Chi-square P-value")
  
  common_legend <- get_legend(UKBplot)
  
  # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  #                               "indicates genes putatively under SAS"),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  
  main_title <- textGrob(paste0("Signals of LD around sites putatively under sex-differential selection"),
                         gp = gpar(fontsize = 14, fontface = "bold"))
  
  y_title <- textGrob("Allele Freq Difference (Male - Female)",
                      rot = 90, gp = gpar(fontsize = 12))
  
  fullplot <- grid.arrange(gnomADplot,UKBplot + theme(legend.position = "none"),AoUplot,common_legend,
                           ncol = 1,heights = c(3.1,3.1,3.1,0.7),
                           top = main_title,left = y_title)
  
  print(fullplot)
  
  ggsave(paste0("FigsNew/",gene,"_AFdiff.png"),
         plot = fullplot, width = 8, height = 8, units = "in", dpi = 300)
  
  gc(verbose = FALSE)
  
}

getAFPlot_PEQG <- function(gene){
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
      #                      AA_M = mfi$AA,
      #                      Aa_M = mfi$Aa,
      #                      aa_M = mfi$aa,
      #                      AA_F = ffi$AA,
      #                      Aa_F = ffi$Aa,
      #                      aa_F = ffi$aa)
      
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
  # if(length(which(duplicated(mfiAoU$POS))) > 0){mfiAoU <- mfiAoU[-which(duplicated(mfiAoU$POS)),]}
  # if(length(which(duplicated(ffiAoU$POS))) > 0){ffiAoU <- ffiAoU[-which(duplicated(ffiAoU$POS)),]}
  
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
  
  gnomADtab$SITE <- paste0(chr,":",gnomADtab$POS)
  UKBtab$SITE <- paste0(chr,":",UKBtab$POS)
  AoUtab$SITE <- paste0(chr,":",AoUtab$POS)
  
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% LRsites)),]
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% mismapped$site)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% LRsites)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% mismapped$site)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% LRsites)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% mismapped$site)),]
  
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
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  print(max(UKBcol,na.rm = TRUE))
  print(max(gnomADcol,na.rm = TRUE))
  print(max(AoUcol,na.rm = TRUE))
  
  print(summary(UKBcol))
  print(summary(gnomADcol))
  print(summary(AoUcol))
  print(summary(UKBcol/5))
  print(summary(gnomADcol/5))
  print(summary(AoUcol/5))
  
  cat("Allele Freq Diff Concordance\n")
  cat("database\tgnomAD\tUKB\tAoU\n")
  cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  gnomADplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C1E5F5",alpha = 0.8,color = NA) +
    # annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
    #          y = max(plotdf$gnomADy),label = gene,
    #          color = "darkgrey",hjust = 0) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
    geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank()) +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          # axis.text.y = element_blank(),
          # axis.ticks.y = element_blank(),
          legend.position = "none",
          axis.title.y = element_text(size = 2)) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.05,0.134,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(1,2))
  
  UKBplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C2F1C8",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
    geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "bottom") +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.title.y = element_text(size = 2)) +
    # axis.ticks.y=element_blank()) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    guides(size = guide_legend()) +
    scale_size_continuous(range = c(1,2),
                          labels = c("1","","","",expression(10^-350)),
                          name = "Chi-squared test p-value")
  
  
  x_breaks <- seq(min(plotdf$xvals),max(plotdf$xvals),length.out = 6)
  print(x_breaks)
  
  AoUplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#F2CFEE",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
    geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "none",
                          axis.title.y = element_text(size = 2),
                          # axis.ticks.y = element_blank(),
                          # axis.text.y = element_blank(),
                          # axis.ticks.x = element_blank(),
                          # axis.text.x = element_blank(),
                          axis.title.x = element_text(size = 20)) +
    labs(x = paste0("Position on chr",chr),y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.001)) +
    scale_x_continuous(labels = label_number(accuracy = 0.001),
                       breaks = x_breaks) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.012,0.038,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(1,2))
  # coord_cartesian(ylim = c(-0.4,0.3))
  
  
  cbardf <- data.frame(xvals = allSites/1000000,
                       yvals = UKBy,
                       UKBcol = UKBcol/350)
  
  # legendplot <- ggplot() + 
  #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  #                 ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  #              shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank()) +
  #   labs(y = "UKB",
  #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #   #                       values = c(0,0.33,0.66,1),
  #   #                       rescaler = function(x,...) rescale(x,...),
  #   #                       limits = c(0,1),
  #   #                       breaks = c(0,0.33,0.66,1),
  #   #                       labels = c(0,90,99,1)) +
  #   scale_size_continuous(range = c(0,2),
  #                         breaks = c(0,0.5,1,1.5,2),
  #                         labels = c("1","","","","0"),
  #                         name = "Chi-square P-value")
  
  common_legend <- get_legend(UKBplot)
  
  # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  #                               "indicates genes putatively under SAS"),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  
  main_title <- textGrob(paste0(""),
                         gp = gpar(fontsize = 2, fontface = "bold"))
  
  y_title <- textGrob("Allele Freq Difference (Male - Female)",
                      rot = 90, gp = gpar(fontsize = 24))
  
  fullplot <- grid.arrange(gnomADplot,UKBplot + theme(legend.position = "none"),AoUplot,
                           ncol = 1,heights = c(3.1,3.1,3.1,0.7),
                           top = main_title,left = y_title)
  
  print(fullplot)
  
  ggsave(paste0("FigsPEQG/",gene,"_AFdiff.png"),
         plot = fullplot, width = 8, height = 8, units = "in", dpi = 300)
  
  gc(verbose = FALSE)
  
}

getAFPlot_NEW_HWE <- function(gene){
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
  
  UKBHWE <- data.frame(POS = mfi$POS,
                       AA_M = mfi$AA,
                       Aa_M = mfi$Aa,
                       aa_M = mfi$aa,
                       AA_F = ffi$AA,
                       Aa_F = ffi$Aa,
                       aa_F = ffi$aa)
  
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
      
      UKBHWE_i <- data.frame(POS = mfi$POS,
                             AA_M = mfi$AA,
                             Aa_M = mfi$Aa,
                             aa_M = mfi$aa,
                             AA_F = ffi$AA,
                             Aa_F = ffi$Aa,
                             aa_F = ffi$aa)
      
      UKBHWE <- rbind(UKBHWE,UKBHWE_i)
    }
  }
  
  UKBtab$POS <- as.numeric(UKBtab$POS)
  
  UKBHWE$POS <- as.numeric(UKBHWE$POS)
  
  
  cat("Getting AoU table\n")
  # print("Reading in male table")
  mfiAoU <- vroom(paste0("AoU/",gene,"_fromVDS_WB_M_MergeCounts.txt"),
                  delim = "\t",
                  col_types = "ccccddcddd")
  
  # print("Reading in female table")
  ffiAoU <- vroom(paste0("AoU/",gene,"_fromVDS_WB_F_MergeCounts.txt"),
                  delim = "\t",
                  col_types = "ccccddcddd")
  
  names(mfiAoU) <- c("CHROM","POS","REF","ALT","AC","AN","CHROMGT","AA","Aa","aa")
  names(ffiAoU) <- c("CHROM","POS","REF","ALT","AC","AN","CHROMGT","AA","Aa","aa")
  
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
  # if(length(which(duplicated(mfiAoU$POS))) > 0){mfiAoU <- mfiAoU[-which(duplicated(mfiAoU$POS)),]}
  # if(length(which(duplicated(ffiAoU$POS))) > 0){ffiAoU <- ffiAoU[-which(duplicated(ffiAoU$POS)),]}
  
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
  
  AoUHWE <- data.frame(POS = mfiAoU$POS,
                       AA_M = mfiAoU$AA,
                       Aa_M = mfiAoU$Aa,
                       aa_M = mfiAoU$aa,
                       AA_F = ffiAoU$AA,
                       Aa_F = ffiAoU$Aa,
                       aa_F = ffiAoU$aa)
  
  AoUtab$POS <- as.numeric(AoUtab$POS)
  
  AoUHWE$POS <- as.numeric(AoUHWE$POS)
  
  gnomADtab <- gnomADtab[which(gnomADtab$POS > siterange[1] &
                                 gnomADtab$POS < siterange[2]),]
  UKBtab <- UKBtab[which(UKBtab$POS > siterange[1] &
                           UKBtab$POS < siterange[2]),]
  AoUtab <- AoUtab[which(AoUtab$POS > siterange[1] &
                           AoUtab$POS < siterange[2]),]
  
  UKBHWE <- UKBHWE[which(UKBHWE$POS > siterange[1] &
                           UKBHWE$POS < siterange[2]),]
  AoUHWE <- AoUHWE[which(AoUHWE$POS > siterange[1] &
                           AoUHWE$POS < siterange[2]),]
  
  gnomADtab$SITE <- paste0(chr,":",gnomADtab$POS)
  UKBtab$SITE <- paste0(chr,":",UKBtab$POS)
  AoUtab$SITE <- paste0(chr,":",AoUtab$POS)
  
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% LRsites)),]
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% mismapped$site)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% LRsites)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% mismapped$site)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% LRsites)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% mismapped$site)),]
  
  # gnomADHWE$SITE <- paste0(chr,":",gnomADHWE$POS)
  UKBHWE$SITE <- paste0(chr,":",UKBHWE$POS)
  AoUHWE$SITE <- paste0(chr,":",AoUHWE$POS)
  
  # gnomADHWE <- gnomADHWE[which(!(gnomADHWE$SITE %in% LRsites)),]
  # gnomADHWE <- gnomADHWE[which(!(gnomADHWE$SITE %in% mismapped$site)),]
  UKBHWE <- UKBHWE[which(!(UKBHWE$SITE %in% LRsites)),]
  UKBHWE <- UKBHWE[which(!(UKBHWE$SITE %in% mismapped$site)),]
  AoUHWE <- AoUHWE[which(!(AoUHWE$SITE %in% LRsites)),]
  AoUHWE <- AoUHWE[which(!(AoUHWE$SITE %in% mismapped$site)),]
  
  
  # if(gene == "TPTE"){
  #   AoUtab$MAC <- as.numeric(AoUtab$MAC)
  #   AoUtab$FAC <- as.numeric(AoUtab$FAC)
  #   AoUtab$MAN <- as.numeric(AoUtab$MAN)
  #   AoUtab$FAN <- as.numeric(AoUtab$FAN)
  #   AoUtab$MAF <- as.numeric(AoUtab$MAF)
  #   AoUtab$FAF <- as.numeric(AoUtab$FAF)
  # }
  
  cat("Getting Chisq P-vals (gnomAD)\n")
  chitab_gnomAD <- data.frame(ALTm = gnomADtab$AC_nfe_XY,
                              REFm = gnomADtab$AN_nfe_XY - gnomADtab$AC_nfe_XY,
                              ALTf = gnomADtab$AC_nfe_XX,
                              REFf = gnomADtab$AN_nfe_XX - gnomADtab$AC_nfe_XX)
  pval_gnomAD <- apply(chitab_gnomAD,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  # print(max(UKBcol,na.rm = TRUE))
  # print(max(gnomADcol,na.rm = TRUE))
  # print(max(AoUcol,na.rm = TRUE))
  # 
  # print(summary(UKBcol))
  # print(summary(gnomADcol))
  # print(summary(AoUcol))
  # print(summary(UKBcol/5))
  # print(summary(gnomADcol/5))
  # print(summary(AoUcol/5))
  # 
  # cat("Allele Freq Diff Concordance\n")
  # cat("database\tgnomAD\tUKB\tAoU\n")
  # cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
  #     signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
  #     signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  # cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
  #     signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
  #     signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  # cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
  #     signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
  #     signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  # 
  HWEvec_UKB_m <- as.numeric(UKBHWE[which(UKBHWE$POS == UKBsite),2:4])
  HWEvec_UKB_f <- as.numeric(UKBHWE[which(UKBHWE$POS == UKBsite),5:7])
  HWEvec_AoU_m <- as.numeric(AoUHWE[which(AoUHWE$POS == AoUsite),2:4])
  HWEvec_AoU_f <- as.numeric(AoUHWE[which(AoUHWE$POS == AoUsite),5:7])
  
  # print(head(UKBHWE))
  # print(head(AoUHWE))
  # 
  # print(HWEvec_UKB_m)
  # print(HWEvec_UKB_f)
  # print(HWEvec_AoU_m)
  # print(HWEvec_AoU_f)
  # 
  HWEp_UKB_m <- -log(HWE_exact_p(HWEvec_UKB_m),base = 10)
  HWEp_UKB_f <- -log(HWE_exact_p(HWEvec_UKB_f),base = 10)
  HWEp_AoU_m <- -log(HWE_exact_p(HWEvec_AoU_m),base = 10)
  HWEp_AoU_f <- -log(HWE_exact_p(HWEvec_AoU_f),base = 10)
  
  UKB_hetM_E <- 2*UKBtab$MAF[which(UKBtab$POS == UKBsite)]*(1-UKBtab$MAF[which(UKBtab$POS == UKBsite)])*UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  UKB_hetF_E <- 2*UKBtab$FAF[which(UKBtab$POS == UKBsite)]*(1-UKBtab$FAF[which(UKBtab$POS == UKBsite)])*UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  
  AoU_hetM_E <- 2*AoUtab$MAF[which(AoUtab$POS == AoUsite)]*(1-AoUtab$MAF[which(AoUtab$POS == AoUsite)])*AoUtab$MAN[which(AoUtab$POS == AoUsite)]
  AoU_hetF_E <- 2*AoUtab$FAF[which(AoUtab$POS == AoUsite)]*(1-AoUtab$FAF[which(AoUtab$POS == AoUsite)])*AoUtab$FAN[which(AoUtab$POS == AoUsite)]
  
  UKB_OE_signM <- sign(UKBHWE$Aa_M[which(UKBHWE$POS == UKBsite)] - UKB_hetM_E)
  UKB_OE_signF <- sign(UKBHWE$Aa_F[which(UKBHWE$POS == UKBsite)] - UKB_hetF_E)
  AoU_OE_signM <- sign(AoUHWE$Aa_M[which(AoUHWE$POS == AoUsite)] - AoU_hetM_E)
  AoU_OE_signF <- sign(AoUHWE$Aa_F[which(AoUHWE$POS == AoUsite)] - AoU_hetF_E)
  
  cat("\n")
  cat("UKB HWE -log(pval) Males:",HWEp_UKB_m*UKB_OE_signM,"\n")
  cat("UKB HWE -log(pval) Females:",HWEp_UKB_f*UKB_OE_signF,"\n")
  cat("AoU HWE -log(pval) Males:",HWEp_AoU_m*AoU_OE_signM,"\n")
  cat("AoU HWE -log(pval) Females:",HWEp_AoU_f*AoU_OE_signF,"\n")
  cat("\n")
  
  # gnomADplot <- ggplot() + 
  #   geom_rect(aes(xmin = -Inf,
  #                 xmax = Inf,
  #                 ymin = -Inf,ymax = Inf),fill = "#C1E5F5",alpha = 0.8,color = NA) +
  #   # annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
  #   #          y = max(plotdf$gnomADy),label = gene,
  #   #          color = "darkgrey",hjust = 0) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
  #   geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
  #   geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol/5),
  #              color = rgb(0,0,0,1),shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank()) +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank(),
  #         # axis.text.y = element_blank(),
  #         # axis.ticks.y = element_blank(),
  #         legend.position = "none",
  #         axis.title.y = element_text(size = 2)) +
  #   labs(y = "") +
  #   scale_y_continuous(labels = label_number(accuracy = 0.01)) +
  #   scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #                         values = c(0,0.05,0.134,1),
  #                         rescaler = function(x,...) rescale(x,...),
  #                         limits = c(0,350)) +
  #   scale_size_continuous(range = c(0,2))
  # 
  # UKBplot <- ggplot() + 
  #   geom_rect(aes(xmin = -Inf,
  #                 xmax = Inf,
  #                 ymin = -Inf,ymax = Inf),fill = "#C2F1C8",alpha = 0.8,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
  #   geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),
  #              color = rgb(0,0,0,1),shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank(),
  #         axis.title.y = element_text(size = 2)) +
  #   # axis.ticks.y=element_blank()) +
  #   labs(y = "") +
  #   scale_y_continuous(labels = label_number(accuracy = 0.01)) +
  #   guides(size = guide_legend()) +
  #   scale_size_continuous(range = c(0,2),
  #                         labels = c("1","","","",expression(10^-350)),
  #                         name = "Chi-squared test p-value")
  # 
  # 
  # x_breaks <- seq(min(plotdf$xvals),max(plotdf$xvals),length.out = 6)
  # # print(x_breaks)
  # 
  # AoUplot <- ggplot() + 
  #   geom_rect(aes(xmin = -Inf,
  #                 xmax = Inf,
  #                 ymin = -Inf,ymax = Inf),fill = "#F2CFEE",alpha = 0.8,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
  #   geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
  #   geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol/5),
  #              color = rgb(0,0,0,1),shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "none",
  #                         axis.title.y = element_text(size = 2),
  #                         # axis.ticks.y = element_blank(),
  #                         # axis.text.y = element_blank(),
  #                         # axis.ticks.x = element_blank(),
  #                         # axis.text.x = element_blank(),
  #                         axis.title.x = element_text(size = 20)) +
  #   labs(x = paste0("Position on chr",chr),y = "") +
  #   scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   scale_x_continuous(labels = label_number(accuracy = 0.001),
  #                      breaks = x_breaks) +
  #   scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #                         values = c(0,0.012,0.038,1),
  #                         rescaler = function(x,...) rescale(x,...),
  #                         limits = c(0,350)) +
  #   scale_size_continuous(range = c(0,2))
  # # coord_cartesian(ylim = c(-0.4,0.3))
  # 
  # 
  # cbardf <- data.frame(xvals = allSites/1000000,
  #                      yvals = UKBy,
  #                      UKBcol = UKBcol/350)
  # 
  # # legendplot <- ggplot() + 
  # #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  # #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  # #                 ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
  # #   geom_hline(yintercept = 0,color = "black") +
  # #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  # #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  # #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  # #              shape = 16) +
  # #   theme_light() + theme(panel.grid = element_blank(),
  # #                         legend.position = "bottom") +
  # #   theme(axis.title.x=element_blank(),
  # #         axis.text.x=element_blank(),
  # #         axis.ticks.x=element_blank()) +
  # #   labs(y = "UKB",
  # #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  # #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  # #   #                       values = c(0,0.33,0.66,1),
  # #   #                       rescaler = function(x,...) rescale(x,...),
  # #   #                       limits = c(0,1),
  # #   #                       breaks = c(0,0.33,0.66,1),
  # #   #                       labels = c(0,90,99,1)) +
  # #   scale_size_continuous(range = c(0,2),
  # #                         breaks = c(0,0.5,1,1.5,2),
  # #                         labels = c("1","","","","0"),
  # #                         name = "Chi-square P-value")
  # 
  # common_legend <- get_legend(UKBplot)
  # 
  # # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  # #                               "indicates genes putatively under SAS"),
  # #                        gp = gpar(fontsize = 14, fontface = "bold"))
  # 
  # main_title <- textGrob(paste0(""),
  #                        gp = gpar(fontsize = 2, fontface = "bold"))
  # 
  # y_title <- textGrob("Allele Freq Difference (Male - Female)",
  #                     rot = 90, gp = gpar(fontsize = 24))
  # 
  # fullplot <- grid.arrange(gnomADplot,UKBplot + theme(legend.position = "none"),AoUplot,
  #                          ncol = 1,heights = c(3.1,3.1,3.1,0.7),
  #                          top = main_title,left = y_title)
  # 
  # # print(fullplot)
  # 
  # ggsave(paste0("Figs/",gene,"_AFdiff_HWE.png"),
  #        plot = fullplot, width = 8, height = 8, units = "in", dpi = 300)
  
  gc(verbose = FALSE)
  
  return(c(HWEp_UKB_m*UKB_OE_signM,HWEp_UKB_f*UKB_OE_signF,
           HWEp_AoU_m*AoU_OE_signM,HWEp_AoU_f*AoU_OE_signF))
  
}

getAFPlot_Figs <- function(gene,textstring){
  # gene <- "GRID2"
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
  
  
  gnomADtab$SITE <- paste0(chr,":",gnomADtab$POS)
  UKBtab$SITE <- paste0(chr,":",UKBtab$POS)
  AoUtab$SITE <- paste0(chr,":",AoUtab$POS)
  
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% LRsites)),]
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% mismapped$site)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% LRsites)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% mismapped$site)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% LRsites)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% mismapped$site)),]
  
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
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  maxindex_gnomAD <- which(plotdf$xvals == gnomADsite/1000000)
  maxindex_UKB <- which(plotdf$xvals == UKBsite/1000000)
  maxindex_AoU <- which(plotdf$xvals == AoUsite/1000000)
  
  print("Sites")
  print(maxindex_gnomAD)
  print(maxindex_UKB)
  print(maxindex_AoU)
  print(gnomADsite)
  print(UKBsite)
  print(AoUsite)
  
  gnomADmax <- c(plotdf$gnomADy[maxindex_gnomAD],plotdf$UKBy[maxindex_gnomAD],plotdf$AoUy[maxindex_gnomAD])
  UKBmax <- c(plotdf$gnomADy[maxindex_UKB],plotdf$UKBy[maxindex_UKB],plotdf$AoUy[maxindex_UKB])
  AoUmax <- c(plotdf$gnomADy[maxindex_AoU],plotdf$UKBy[maxindex_AoU],plotdf$AoUy[maxindex_AoU])
  
  gnomADmax_col <- c(plotdf$gnomADcol[maxindex_gnomAD],plotdf$UKBcol[maxindex_gnomAD],plotdf$AoUcol[maxindex_gnomAD])
  UKBmax_col <- c(plotdf$gnomADcol[maxindex_UKB],plotdf$UKBcol[maxindex_UKB],plotdf$AoUcol[maxindex_UKB])
  AoUmax_col <- c(plotdf$gnomADcol[maxindex_AoU],plotdf$UKBcol[maxindex_AoU],plotdf$AoUcol[maxindex_AoU])
  
  pointsdf <- data.frame(xvals = c(gnomADsite,UKBsite,AoUsite)/1000000,
                         gnomADvals = c(gnomADmax[1],UKBmax[1],AoUmax[1]),
                         UKBvals = c(gnomADmax[2],UKBmax[2],AoUmax[2]),
                         AoUvals = c(gnomADmax[3],UKBmax[3],AoUmax[3]),
                         gnomADcols = c(gnomADmax_col[1],UKBmax_col[1],AoUmax_col[1]),
                         UKBcols = c(gnomADmax_col[2],UKBmax_col[2],AoUmax_col[2]),
                         AoUcols = c(gnomADmax_col[3],UKBmax_col[3],AoUmax_col[3]))
  
  print("PointsDF")
  print(pointsdf)
  
  print(max(UKBcol,na.rm = TRUE))
  print(max(gnomADcol,na.rm = TRUE))
  print(max(AoUcol,na.rm = TRUE))
  
  print(summary(UKBcol))
  print(summary(gnomADcol))
  print(summary(AoUcol))
  print(summary(UKBcol/5))
  print(summary(gnomADcol/5))
  print(summary(AoUcol/5))
  
  cat("Allele Freq Diff Concordance\n")
  cat("database\tgnomAD\tUKB\tAoU\n")
  cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  taglab <- "A"
  
  if(gene == "ANKRD36C"){taglab <- "B"}
  if(gene %in% c("ZAN","TPTE2","NOS1AP","CAPRIN1")){taglab <- "B"}
  
  if(gene == "ANKRD36"){taglab <- "A"}
  if(gene == "SVEP1"){taglab <- "K"}
  if(gene == "GRID2"){taglab <- "B"}
  if(gene == "DUS2"){taglab <- "J"}
  if(gene == "CNTNAP2"){taglab <- "C"}
  if(gene == "LAMA2"){taglab <- "D"}
  if(gene == "RUNX1"){taglab <- "E"}
  if(gene == "PTPRM"){taglab <- "F"}
  if(gene == "DCC"){taglab <- "G"}
  if(gene == "DLG2"){taglab <- "H"}
  if(gene == "DPEP2"){taglab <- "I"}
  
  gnomADplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C1E5F5",alpha = 0.8,color = NA) +
    # annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
    #          y = max(plotdf$gnomADy),label = gene,
    #          color = "darkgrey",hjust = 0) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank()) +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          # axis.text.y = element_blank(),
          # axis.ticks.y = element_blank(),
          legend.position = "none",
          axis.text.y = element_text(size = 24),
          axis.title.y = element_text(size = 2),
          plot.title = element_text(size = 30),
          plot.tag = element_text(size = 24)) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.05,0.134,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2)) +
    geom_point(data = pointsdf[c(3,2,1),],
               aes(x = xvals,y = gnomADvals,size = (gnomADcols+1)*2),
               color = c("blue","darkgreen","purple")[c(3,2,1)],shape = c(15,15,15)[c(3,2,1)]) +
    labs(title = paste0(gene,"\n",textstring),
         tag = taglab)
  
  # if(gene == "ADRA1B"){
  #   gnomADplot <- gnomADplot +
  #     scale_y_continuous(breaks = c(0,0.02,0.04,0.06,0.08),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # if(gene == "GRID2"){
  #   gnomADplot <- gnomADplot + geom_point(data = pointsdf[1,],
  #              aes(x = xvals,y = gnomADvals,size = gnomADcols*2),
  #              color = c("blue","darkgreen","purple")[1],shape = c(15,15,15)[1])
  # }else{
  #   gnomADplot <- gnomADplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = gnomADvals,size = gnomADcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  UKBplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C2F1C8",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "bottom") +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y = element_text(size = 24),
          axis.title.y = element_text(size = 2)) +
    # axis.ticks.y=element_blank()) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    guides(size = guide_legend()) +
    scale_size_continuous(range = c(0,2),
                          labels = c("1","",expression(10^-175),"",expression(10^-350)),
                          name = "Chi-squared test p-value") +
    geom_point(data = pointsdf[c(1,3,2),],
               aes(x = xvals,y = UKBvals,size = (UKBcols+1)*2),
               color = c("blue","darkgreen","purple")[c(1,3,2)],shape = c(15,15,15)[c(1,3,2)])
  
  # if(gene == "GRID2"){
  #   UKBplot <- UKBplot + geom_point(data = pointsdf[2,],
  #              aes(x = xvals,y = UKBvals,size = UKBcols*2),
  #              color = c("blue","darkgreen","purple")[2],shape = c(15,15,15)[2])
  # }else{
  #   UKBplot <- UKBplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = UKBvals,size = UKBcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  x_breaks <- seq(quantile(plotdf$xvals,0.1),quantile(plotdf$xvals,0.9),length.out = 4)
  print(x_breaks)
  
  AoUplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#F2CFEE",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "none",
                          axis.title.y = element_text(size = 2),
                          # axis.ticks.y = element_blank(),
                          # axis.text.y = element_blank(),
                          # axis.ticks.x = element_blank(),
                          # axis.text.x = element_blank(),
                          axis.text.y = element_text(size = 24),
                          axis.text.x = element_text(size = 24),
                          axis.title.x = element_text(size = 30)) +
    labs(x = paste0("Position (Mbp) on chr",chr),y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_x_continuous(labels = label_number(accuracy = 0.001),
                       breaks = x_breaks) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.012,0.038,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2)) +
    geom_point(data = pointsdf[c(1,2,3),],
               aes(x = xvals,y = AoUvals,size = (AoUcols+1)*2),
               color = c("blue","darkgreen","purple")[c(1,2,3)],shape = c(15,15,15)[c(1,2,3)])
  
  # if(gene == "ANKRD36C"){
  #   AoUplot <- AoUplot +
  #     scale_y_continuous(breaks = c(0,0.20,0.40),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # if(gene == "ADRA1B"){
  #   AoUplot <- AoUplot +
  #     scale_y_continuous(breaks = c(0,0.02,0.04,0.06),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # coord_cartesian(ylim = c(-0.4,0.3))
  
  # if(gene == "GRID2"){
  #   AoUplot <- AoUplot + geom_point(data = pointsdf[3,],
  #              aes(x = xvals,y = AoUvals,size = AoUcols*2),
  #              color = c("blue","darkgreen","purple")[3],shape = c(15,15,15)[3])
  # }else{
  #   AoUplot <- AoUplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = AoUvals,size = AoUcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  cbardf <- data.frame(xvals = allSites/1000000,
                       yvals = UKBy,
                       UKBcol = UKBcol/350)
  
  # legendplot <- ggplot() +
  #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  #                 ymin = -Inf,ymax = Inf),fill = "lightgrey",alpha = 0.2,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  #              shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank()) +
  #   labs(y = "UKB",
  #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #   #                       values = c(0,0.33,0.66,1),
  #   #                       rescaler = function(x,...) rescale(x,...),
  #   #                       limits = c(0,1),
  #   #                       breaks = c(0,0.33,0.66,1),
  #   #                       labels = c(0,90,99,1)) +
  #   scale_size_continuous(range = c(0,2),
  #                         breaks = c(0,0.5,1,1.5,2),
  #                         labels = c("1","","","","0"),
  #                         name = "Chi-square P-value")
  
  common_legend <- get_legend(UKBplot)
  
  # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  #                               "indicates genes putatively under SAS"),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  # 
  # main_title <- textGrob(paste0(""),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  # 
  # y_title <- textGrob("Allele Frequency Difference (Male - Female)",
  #                     rot = 90, gp = gpar(fontsize = 24))
  
  if(gene != "ANKRD36C"){
    gnomADplot <- gnomADplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$gnomADy)*0.9,label = "gnomAD",
               color = "blue",hjust = 0,size = 9)
    UKBplot <- UKBplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$UKBy)*0.9,label = "UKB",
               color = "darkgreen",hjust = 0,size = 9)
    AoUplot <- AoUplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$AoUy)*0.9,label = "AoU",
               color = "purple",hjust = 0,size = 9)
  }
  
  UKBplot <- UKBplot + theme(legend.position = "none")
  
  y_label <- ggplot() + 
    annotate(geom = "text", x = 1, y = 1, label = "Allele Frequency Difference (Male - Female)", angle = 90, size = 9) +
    coord_cartesian(clip = "off") +
    theme_void()
  
  if(gene != "ANKRD36C"){
    fullplot <- wrap_plots(y_label,(gnomADplot / UKBplot / AoUplot),widths = c(0.05,1))
  }else{
    fullplot <- gnomADplot / UKBplot / AoUplot
  }
  
  
  # print(fullplot)
  
  ggsave(paste0("FigsFINAL_G3/",gene,"_AFdiff_LRdups.pdf"),
         plot = fullplot, width = 10, height = 12, units = "in", dpi = 300)

  return(fullplot)
  
  # gc(verbose = FALSE)
  # 
}

getAFPlot_Kas <- function(gene){
  KasSite <- data.frame(GeneName = c("KasVU1","KasVU2","KasVU3","KasVU4","KasVU5",
                                     "KasUK1","KasUK2","KasUK3","KasUK4","KasUK5",
                                     "KasUK6","KasUK7","KasUK8"),
                        seqname = c("chr3","chr7","chr7","chr13","chr14",
                                    "chr1","chr4","chr10","chr11","chr11",
                                    "chr12","chr19","chr21"),
                        start = c(16610733,100753973,121507804,19545196,35292469,
                                  162105894,87535947,38713067,4493794,34082666,
                                  118488880,53031995,16696256))
  
  KasPos <- KasSite$start[which(KasSite$GeneName == gene)]
  
  KasSite$end <- KasSite$start + 1000
  KasSite$strand <- rep("+",nrow(KasSite))
  
  annot <- rbind(annot,KasSite)
  
  # gene <- "GRID2"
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
  
  print("Nrow")
  print(nrow(gnomADtab))
  print(nrow(UKBtab))
  print(nrow(AoUtab))
  
  gnomADtab$SITE <- paste0(chr,":",gnomADtab$POS)
  UKBtab$SITE <- paste0(chr,":",UKBtab$POS)
  AoUtab$SITE <- paste0(chr,":",AoUtab$POS)
  
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% LRsites)),]
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% mismapped$site)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% LRsites)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% mismapped$site)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% LRsites)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% mismapped$site)),]
  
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
  pval_gnomAD_og <- apply(chitab_gnomAD,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_gnomAD <- -log(pval_gnomAD_og,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB_og <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB_og,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU_og <- apply(chitab_AoU,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_AoU <- -log(pval_AoU_og,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  print("Pval Summaries")
  print(summary(pval_gnomAD_og))
  print(summary(pval_UKB_og))
  print(summary(pval_AoU_og))
  
  print("log(Pval) Summaries")
  print(summary(pval_gnomAD))
  print(summary(pval_UKB))
  print(summary(pval_AoU))
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  if(KasPos %in% gnomADx){
    gnomADindex <- which(gnomADx == KasPos)[1]
  }else{
    gnomADindex <- which.min(abs(gnomADx - KasPos))[1]
  }
  if(KasPos %in% UKBx){
    UKBindex <- which(UKBx == KasPos)[1]
  }else{
    UKBindex <- which.min(abs(UKBx - KasPos))[1]
  }
  if(KasPos %in% AoUx){
    AoUindex <- which(AoUx == KasPos)[1]
  }else{
    AoUindex <- which.min(abs(AoUx - KasPos))[1]
  }

  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  print("Sites")
  print(gnomADsite)
  print(UKBsite)
  print(AoUsite)
  
  print("Ref")
  print(gnomADtab$REF[gnomADindex])
  print(UKBtab$REF[UKBindex])
  print(AoUtab$REF[AoUindex])
  
  print("Alt")
  print(gnomADtab$ALT[gnomADindex])
  print(UKBtab$ALT[UKBindex])
  print(AoUtab$ALT[AoUindex])
  
  print("Raw counts")
  print(chitab_gnomAD[gnomADindex,])
  print(chitab_UKB[UKBindex,])
  print(chitab_AoU[AoUindex,])
  
  print("Pvals")
  print(pval_gnomAD_og[gnomADindex])
  print(pval_UKB_og[UKBindex])
  print(pval_AoU_og[AoUindex])
  
  print("Log Pvals")
  print(pval_gnomAD[gnomADindex])
  print(pval_UKB[UKBindex])
  print(pval_AoU[AoUindex])
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  maxindex_gnomAD <- which(plotdf$xvals == gnomADsite/1000000)
  maxindex_UKB <- which(plotdf$xvals == UKBsite/1000000)
  maxindex_AoU <- which(plotdf$xvals == AoUsite/1000000)
  
  # print("Sites")
  # print(maxindex_gnomAD)
  # print(maxindex_UKB)
  # print(maxindex_AoU)
  # print(gnomADsite)
  # print(UKBsite)
  # print(AoUsite)
  
  gnomADmax <- c(plotdf$gnomADy[maxindex_gnomAD],plotdf$UKBy[maxindex_gnomAD],plotdf$AoUy[maxindex_gnomAD])
  UKBmax <- c(plotdf$gnomADy[maxindex_UKB],plotdf$UKBy[maxindex_UKB],plotdf$AoUy[maxindex_UKB])
  AoUmax <- c(plotdf$gnomADy[maxindex_AoU],plotdf$UKBy[maxindex_AoU],plotdf$AoUy[maxindex_AoU])
  
  gnomADmax_col <- c(plotdf$gnomADcol[maxindex_gnomAD],plotdf$UKBcol[maxindex_gnomAD],plotdf$AoUcol[maxindex_gnomAD])
  UKBmax_col <- c(plotdf$gnomADcol[maxindex_UKB],plotdf$UKBcol[maxindex_UKB],plotdf$AoUcol[maxindex_UKB])
  AoUmax_col <- c(plotdf$gnomADcol[maxindex_AoU],plotdf$UKBcol[maxindex_AoU],plotdf$AoUcol[maxindex_AoU])
  
  pointsdf <- data.frame(xvals = c(gnomADsite,UKBsite,AoUsite)/1000000,
                         gnomADvals = c(gnomADmax[1],UKBmax[1],AoUmax[1]),
                         UKBvals = c(gnomADmax[2],UKBmax[2],AoUmax[2]),
                         AoUvals = c(gnomADmax[3],UKBmax[3],AoUmax[3]),
                         gnomADcols = c(gnomADmax_col[1],UKBmax_col[1],AoUmax_col[1]),
                         UKBcols = c(gnomADmax_col[2],UKBmax_col[2],AoUmax_col[2]),
                         AoUcols = c(gnomADmax_col[3],UKBmax_col[3],AoUmax_col[3]))
  
  # print("PointsDF")
  # print(pointsdf)
  # 
  # print(max(UKBcol,na.rm = TRUE))
  # print(max(gnomADcol,na.rm = TRUE))
  # print(max(AoUcol,na.rm = TRUE))
  # 
  # print(summary(UKBcol))
  # print(summary(gnomADcol))
  # print(summary(AoUcol))
  # print(summary(UKBcol/5))
  # print(summary(gnomADcol/5))
  # print(summary(AoUcol/5))
  
  cat("Allele Freq Diff Concordance\n")
  cat("database\tgnomAD\tUKB\tAoU\n")
  cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  taglab <- ""
  
  if(gene == "ANKRD36C"){taglab <- "B"}
  if(gene %in% c("ZAN","TPTE2","NOS1AP","CAPRIN1")){taglab <- "B"}
  
  if(gene == "ANKRD36"){taglab <- "A"}
  if(gene == "SVEP1"){taglab <- "K"}
  if(gene == "GRID2"){taglab <- "B"}
  if(gene == "DUS2"){taglab <- "J"}
  if(gene == "CNTNAP2"){taglab <- "C"}
  if(gene == "LAMA2"){taglab <- "D"}
  if(gene == "RUNX1"){taglab <- "E"}
  if(gene == "PTPRM"){taglab <- "F"}
  if(gene == "DCC"){taglab <- "G"}
  if(gene == "DLG2"){taglab <- "H"}
  if(gene == "DPEP2"){taglab <- "I"}
  
  gnomADplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C1E5F5",alpha = 0.8,color = NA) +
    # annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
    #          y = max(plotdf$gnomADy),label = gene,
    #          color = "darkgrey",hjust = 0) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank()) +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          # axis.text.y = element_blank(),
          # axis.ticks.y = element_blank(),
          legend.position = "none",
          axis.text.y = element_text(size = 24),
          axis.title.y = element_text(size = 2),
          plot.title = element_text(size = 30),
          plot.tag = element_text(size = 24)) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.05,0.134,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2)) +
    geom_point(data = pointsdf[c(3,2,1),],
               aes(x = xvals,y = gnomADvals,size = (gnomADcols+1)*2),
               color = c("blue","darkgreen","purple")[c(3,2,1)],shape = c(15,15,15)[c(3,2,1)]) +
    labs(title = paste0(gene,"\nCandidate with only single study support"),
         tag = taglab)
  
  # if(gene == "ADRA1B"){
  #   gnomADplot <- gnomADplot +
  #     scale_y_continuous(breaks = c(0,0.02,0.04,0.06,0.08),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # if(gene == "GRID2"){
  #   gnomADplot <- gnomADplot + geom_point(data = pointsdf[1,],
  #              aes(x = xvals,y = gnomADvals,size = gnomADcols*2),
  #              color = c("blue","darkgreen","purple")[1],shape = c(15,15,15)[1])
  # }else{
  #   gnomADplot <- gnomADplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = gnomADvals,size = gnomADcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  UKBplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C2F1C8",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "bottom") +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y = element_text(size = 24),
          axis.title.y = element_text(size = 2)) +
    # axis.ticks.y=element_blank()) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    guides(size = guide_legend()) +
    scale_size_continuous(range = c(0,2),
                          labels = c("1","",expression(10^-175),"",expression(10^-350)),
                          name = "Chi-squared test p-value") +
    geom_point(data = pointsdf[c(1,3,2),],
               aes(x = xvals,y = UKBvals,size = (UKBcols+1)*2),
               color = c("blue","darkgreen","purple")[c(1,3,2)],shape = c(15,15,15)[c(1,3,2)])
  
  # if(gene == "GRID2"){
  #   UKBplot <- UKBplot + geom_point(data = pointsdf[2,],
  #              aes(x = xvals,y = UKBvals,size = UKBcols*2),
  #              color = c("blue","darkgreen","purple")[2],shape = c(15,15,15)[2])
  # }else{
  #   UKBplot <- UKBplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = UKBvals,size = UKBcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  x_breaks <- seq(quantile(plotdf$xvals,0.1),quantile(plotdf$xvals,0.9),length.out = 4)
  # print(x_breaks)
  
  AoUplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#F2CFEE",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "none",
                          axis.title.y = element_text(size = 2),
                          # axis.ticks.y = element_blank(),
                          # axis.text.y = element_blank(),
                          # axis.ticks.x = element_blank(),
                          # axis.text.x = element_blank(),
                          axis.text.y = element_text(size = 24),
                          axis.text.x = element_text(size = 24),
                          axis.title.x = element_text(size = 30)) +
    labs(x = paste0("Position (Mbp) on chr",chr),y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_x_continuous(labels = label_number(accuracy = 0.001),
                       breaks = x_breaks) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.012,0.038,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2)) +
    geom_point(data = pointsdf[c(1,2,3),],
               aes(x = xvals,y = AoUvals,size = (AoUcols+1)*2),
               color = c("blue","darkgreen","purple")[c(1,2,3)],shape = c(15,15,15)[c(1,2,3)])
  
  # if(gene == "ANKRD36C"){
  #   AoUplot <- AoUplot +
  #     scale_y_continuous(breaks = c(0,0.20,0.40),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # if(gene == "ADRA1B"){
  #   AoUplot <- AoUplot +
  #     scale_y_continuous(breaks = c(0,0.02,0.04,0.06),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # coord_cartesian(ylim = c(-0.4,0.3))
  
  # if(gene == "GRID2"){
  #   AoUplot <- AoUplot + geom_point(data = pointsdf[3,],
  #              aes(x = xvals,y = AoUvals,size = AoUcols*2),
  #              color = c("blue","darkgreen","purple")[3],shape = c(15,15,15)[3])
  # }else{
  #   AoUplot <- AoUplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = AoUvals,size = AoUcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  cbardf <- data.frame(xvals = allSites/1000000,
                       yvals = UKBy,
                       UKBcol = UKBcol/350)
  
  # legendplot <- ggplot() +
  #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  #                 ymin = -Inf,ymax = Inf),fill = "lightgrey",alpha = 0.2,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  #              shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank()) +
  #   labs(y = "UKB",
  #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #   #                       values = c(0,0.33,0.66,1),
  #   #                       rescaler = function(x,...) rescale(x,...),
  #   #                       limits = c(0,1),
  #   #                       breaks = c(0,0.33,0.66,1),
  #   #                       labels = c(0,90,99,1)) +
  #   scale_size_continuous(range = c(0,2),
  #                         breaks = c(0,0.5,1,1.5,2),
  #                         labels = c("1","","","","0"),
  #                         name = "Chi-square P-value")
  
  common_legend <- get_legend(UKBplot)
  
  # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  #                               "indicates genes putatively under SAS"),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  # 
  # main_title <- textGrob(paste0(""),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  # 
  # y_title <- textGrob("Allele Frequency Difference (Male - Female)",
  #                     rot = 90, gp = gpar(fontsize = 24))
  
  if(gene == "ANKRD36" | gene == "ANKRD36C"){
    gnomADplot <- gnomADplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$gnomADy)*0.9,label = "gnomAD",
               color = "blue",hjust = 0,size = 9)
    UKBplot <- UKBplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$UKBy)*0.9,label = "UKB",
               color = "darkgreen",hjust = 0,size = 9)
    AoUplot <- AoUplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$AoUy)*0.9,label = "AoU",
               color = "purple",hjust = 0,size = 9)
  }
  
  UKBplot <- UKBplot + theme(legend.position = "none")
  
  fullplot <- gnomADplot / UKBplot / AoUplot
  
  # print(fullplot)
  
  ggsave(paste0("FigsFINAL_G3/",gene,"_AFdiff_LRdups.pdf"),
         plot = fullplot, width = 10, height = 12, units = "in", dpi = 300)
  
  return(fullplot)
  
  # gc(verbose = FALSE)
  # 
}


getFocalSNPs <- function(gene){
  # gene <- "GRID2"
  chr <- as.numeric(sub("chr","",annot$seqname[which(annot$GeneName == gene)]))
  
  cat("\n")
  cat(gene," on chr",chr,"\n")

  # cat("Getting gnomAD table\n")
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
  
  # cat("Getting UKB table")
  if(chr < 5){plink <- FALSE}else{plink <- TRUE}
  blocks <- seq(floor(siterange[1]/20000000),floor(siterange[2]/20000000))*1000
  block <- blocks[1]
  # cat("\n")
  # cat("block",block,"\n")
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
      # cat("\n")
      # cat("block",block,"\n")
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
  
  
  # cat("Getting AoU table\n")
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
  
  # cat("Getting Chisq P-vals (gnomAD)\n")
  chitab_gnomAD <- data.frame(ALTm = gnomADtab$AC_nfe_XY,
                              REFm = gnomADtab$AN_nfe_XY - gnomADtab$AC_nfe_XY,
                              ALTf = gnomADtab$AC_nfe_XX,
                              REFf = gnomADtab$AN_nfe_XX - gnomADtab$AC_nfe_XX)
  pval_gnomAD <- apply(chitab_gnomAD,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  # cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
  # cat("Getting Chisq P-vals (AoU)\n")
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  maxindex_gnomAD <- which(plotdf$xvals == gnomADsite/1000000)
  maxindex_UKB <- which(plotdf$xvals == UKBsite/1000000)
  maxindex_AoU <- which(plotdf$xvals == AoUsite/1000000)
  
  # print"Sites")
  # printmaxindex_gnomAD)
  # printmaxindex_UKB)
  # printmaxindex_AoU)
  # printgnomADsite)
  # printUKBsite)
  # printAoUsite)
  
  gnomADmax <- c(plotdf$gnomADy[maxindex_gnomAD],plotdf$UKBy[maxindex_gnomAD],plotdf$AoUy[maxindex_gnomAD])
  UKBmax <- c(plotdf$gnomADy[maxindex_UKB],plotdf$UKBy[maxindex_UKB],plotdf$AoUy[maxindex_UKB])
  AoUmax <- c(plotdf$gnomADy[maxindex_AoU],plotdf$UKBy[maxindex_AoU],plotdf$AoUy[maxindex_AoU])
  
  gnomADmax_col <- c(plotdf$gnomADcol[maxindex_gnomAD],plotdf$UKBcol[maxindex_gnomAD],plotdf$AoUcol[maxindex_gnomAD])
  UKBmax_col <- c(plotdf$gnomADcol[maxindex_UKB],plotdf$UKBcol[maxindex_UKB],plotdf$AoUcol[maxindex_UKB])
  AoUmax_col <- c(plotdf$gnomADcol[maxindex_AoU],plotdf$UKBcol[maxindex_AoU],plotdf$AoUcol[maxindex_AoU])
  
  pointsdf <- data.frame(xvals = c(gnomADsite,UKBsite,AoUsite)/1000000,
                         gnomADvals = c(gnomADmax[1],UKBmax[1],AoUmax[1]),
                         UKBvals = c(gnomADmax[2],UKBmax[2],AoUmax[2]),
                         AoUvals = c(gnomADmax[3],UKBmax[3],AoUmax[3]),
                         gnomADcols = c(gnomADmax_col[1],UKBmax_col[1],AoUmax_col[1]),
                         UKBcols = c(gnomADmax_col[2],UKBmax_col[2],AoUmax_col[2]),
                         AoUcols = c(gnomADmax_col[3],UKBmax_col[3],AoUmax_col[3]))
  
  # print"PointsDF")
  # printpointsdf)
  
  # printmax(UKBcol,na.rm = TRUE))
  # printmax(gnomADcol,na.rm = TRUE))
  # printmax(AoUcol,na.rm = TRUE))
  
  # printsummary(UKBcol))
  # printsummary(gnomADcol))
  # printsummary(AoUcol))
  # printsummary(UKBcol/5))
  # printsummary(gnomADcol/5))
  # print(summary(AoUcol/5))
  
  # cat("Allele Freq Diff Concordance\n")
  # cat("database\tgnomAD\tUKB\tAoU\n")
  # cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      # signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      # signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  # cat"UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      # signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      # signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  # cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      # signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      # signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  if(gene == "ANKRD36"){taglab <- ""}
  if(gene == "ANKRD36C"){taglab <- "A"}
  if(gene == "SVEP1"){taglab <- "B"}
  if(gene == "GRID2"){taglab <- "J"}
  if(gene == "DUS2"){taglab <- "K"}
  if(gene == "CNTNAP2"){taglab <- "C"}
  if(gene == "LAMA2"){taglab <- "D"}
  if(gene == "RUNX1"){taglab <- "E"}
  if(gene == "PTPRM"){taglab <- "F"}
  if(gene == "DCC"){taglab <- "G"}
  if(gene == "DLG2"){taglab <- "H"}
  if(gene == "DPEP2"){taglab <- "I"}
  
  outvec <- c(chr,gnomADsite,UKBsite,AoUsite)
  
  return(outvec)
}

# for(g in c("ANKRD36","ANKRD36C","GRID2","DUS2","CNTNAP2","LAMA2","RUNX1","PTPRM","DCC","DLG2","DPEP2","SVEP1")){print(getFocalSNPs(g))}

#### MAKE FIGS ####

ANKRD36fig <- ANKRD36C

getAFPlot_Figs("ANKRD36")

getAFPlot_Figs("ANKRD36C")

for(g in c("ANKRD36","GRID2","DUS2","CNTNAP2","LAMA2","RUNX1","PTPRM","DCC","DLG2","DPEP2","SVEP1")){getAFPlot_Figs(g)}

for(g in c("ZAN","TPTE2","NOS1AP","CAPRIN1")[3:4]){
  getAFPlot_Figs(g)
}

# To get Fig 1
for(g in c("ANKRD36C","CAPRIN1")){getAFPlot_Figs(g)}

for(g in c("ANKRD36C","BCAR3")){getAFPlot_Figs(g)}

ANKRD36Cplot <- getAFPlot_Figs("ANKRD36C","Candidate based on cross-study support")
BCAR3plot <- getAFPlot_Figs("BCAR3","Candidate with only single study support")

FIG1 <- BCAR3plot | ANKRD36Cplot

ggsave(paste0("FigsFINAL_G3/FIG1.pdf"),
       plot = FIG1, width = 20, height = 12, units = "in", dpi = 300)

ggsave(paste0("FigsFINAL_G3/FIG1.jpg"),
       plot = FIG1, width = 20, height = 12, units = "in", dpi = 300)


getAFPlot_Figs("ETV3")
getAFPlot_Figs("ZNF638")

for(g in c("ETV3","ZNF638","STAC","CMSS1","FILIP1L","AC016142.1","RAB28")){
  getAFPlot_Figs(g)
}

for(g in c("ETV3","ZNF638","STAC","CMSS1","FILIP1L","AC016142.1","RAB28","USP46",
           "LPHN3","DKK2","PITX2","TENM3","PLEKHG4B","PAPD7","BASP1","PIK3R1",
           "UIMC1","HDDC2","BMPER","NKX3-1","CRISPLD1","TUSC1","SPATA31A6",
           "SNX30","PRMT8","GPC5","DNAJC3","BRMS1L","HOMER2","DPEP2","DUS2",
           "RP11-683L23.1","COLEC12","SMAD2","RNF152","MKL1")[24:36]){
  getAFPlot_Figs(g)
}

getAFPlot_Figs("MKL1")
getAFPlot_Figs("PRMT8")
getAFPlot_Figs("GALNT14")
getAFPlot_Figs("DUX4")
getAFPlot_Figs("BCAR3")

for(g in c("KasVU1","KasVU2","KasVU3","KasVU4","KasVU5",
           "KasUK1","KasUK2","KasUK3","KasUK4","KasUK5",
           "KasUK6","KasUK7","KasUK8")[c(2,9,11)]){
  getAFPlot_Kas(g)
}

#### HWE Heatmap ####

siggenes <- c("CNTNAP2","LAMA2","RUNX1","SVEP1","PTPRM","DCC","DLG2","DPEP2",
              "GRID2","ANKRD36","ANKRD36C","DUS2")

HWE_heatmap_df <- data.frame(gene = siggenes,
                             UKB_M = NA,
                             UKB_F = NA,
                             AoU_M = NA,
                             AoU_F = NA)

for(g in 1:length(siggenes)){HWE_heatmap_df[g,2:5] <- getAFPlot_NEW_HWE(siggenes[g])}

write.table(HWE_heatmap_df,"HWE_heatmap_df_polarized_LRdups.txt",col.names = TRUE,row.names = FALSE,quote = FALSE)

# Using Table
HWE_heatmap_df <- read.table("HWE_heatmap_df_polarized_LRdups.txt",header = TRUE)

HWE_heatmap_df$UKB_M[which(HWE_heatmap_df$UKB_M == Inf)] <- 325
HWE_heatmap_df$UKB_F[which(HWE_heatmap_df$UKB_F == Inf)] <- 325
HWE_heatmap_df$AoU_M[which(HWE_heatmap_df$AoU_M == Inf)] <- 325
HWE_heatmap_df$AoU_F[which(HWE_heatmap_df$AoU_F == Inf)] <- 325

HWE_heatmap_df$UKB_M[which(HWE_heatmap_df$UKB_M == -Inf)] <- -325
HWE_heatmap_df$UKB_F[which(HWE_heatmap_df$UKB_F == -Inf)] <- -325
HWE_heatmap_df$AoU_M[which(HWE_heatmap_df$AoU_M == -Inf)] <- -325
HWE_heatmap_df$AoU_F[which(HWE_heatmap_df$AoU_F == -Inf)] <- -325

HWE_heatmap_df$pvalsum <- HWE_heatmap_df$UKB_M +
  HWE_heatmap_df$UKB_F +
  HWE_heatmap_df$AoU_M +
  HWE_heatmap_df$AoU_F

HWE_heatmap_df <- HWE_heatmap_df[order(HWE_heatmap_df$pvalsum),]
HWE_heatmap_df$gene <- factor(HWE_heatmap_df$gene,levels = rev(HWE_heatmap_df$gene))

HWE_heatmap_df_LONG <- data.frame(gene = rep(HWE_heatmap_df$gene),
                                  pval = c(HWE_heatmap_df$UKB_M,
                                           HWE_heatmap_df$UKB_F,
                                           HWE_heatmap_df$AoU_M,
                                           HWE_heatmap_df$AoU_F),
                                  cohort = c(rep("UKB Males",12),
                                             rep("UKB Females",12),
                                             rep("AoU Males",12),
                                             rep("AoU Females",12)))

HWE_heatmap_df_LONG <- HWE_heatmap_df_LONG[nrow(HWE_heatmap_df_LONG):1,]

# HWE_heatmap_df_LONG$gene <- factor(levels = HWE_heatmap_df$gene)

HWE_heatmap_df_LONG$pval_round <- HWE_heatmap_df_LONG$pval

HWE_heatmap_df_LONG$pval_round[which(HWE_heatmap_df_LONG$pval > 5)] <- 5
HWE_heatmap_df_LONG$pval_round[which(HWE_heatmap_df_LONG$pval < -5)] <- -5

HWE_heatmap_df_LONG$pval_sign <- sign(HWE_heatmap_df_LONG$pval)

HWE_heatmap_df_LONG$pval_log <- abs(HWE_heatmap_df_LONG$pval)
HWE_heatmap_df_LONG$pval_log <- log(HWE_heatmap_df_LONG$pval_log,base = 10)
HWE_heatmap_df_LONG$pval_log[which(HWE_heatmap_df_LONG$pval_log < 0)] <- 0
HWE_heatmap_df_LONG$pval_log <- HWE_heatmap_df_LONG$pval_log*HWE_heatmap_df_LONG$pval_sign

# HWE_heatmap_df_LONG$pval <- abs(HWE_heatmap_df_LONG$pval)

HWEplot <- ggplot(data = HWE_heatmap_df_LONG,aes(x = cohort,y = gene,fill = pval_round)) +
  geom_tile() +
  geom_text(aes(label = round(abs(pval),2)),color = "black") +
  scale_fill_gradient2(low = "blue",mid = "white",high = "red",midpoint = 0,
                       breaks = c(-5,-4,-3,-2,-1,0,1,2,3,4,5),
                       labels = c(expression("Heterozygote underabundance ">=5),"4","3","2","1",
                                  "0","1","2","3","4",expression("Heterozygote overabundance ">=5)),
                       limits = c(-5,5),
                       guide = guide_colorbar(label.position = "left")) +
  # guides(fill = guide_colorbar(title=expression(-log[10]*"(p-value)"),
  #                               breaks = c(0,1,2,3,4,5),
  #                               labels = c("A","B","C","D","E",expression("">=5)))) +
  scale_x_discrete(position = "top") +
  labs(fill = expression(-log[10]*"(p-value)")) +
  theme(legend.title = element_text(hjust = 1))
# theme(plot.subtitle = element_text(hjust = 0.5),
#   plot.caption = element_text(hjust = 0.5))
ggsave(paste0("FigsFINAL/HWE_heatmap_LRdups.png"),
       plot = HWEplot, width = 8, height = 8, units = "in", dpi = 300)

HWEplot_uncapped <- ggplot(data = HWE_heatmap_df_LONG,aes(x = cohort,y = gene,fill = pval)) +
  geom_tile() +
  geom_text(aes(label = round(abs(pval),2)),color = "black") +
  scale_fill_gradient2(low = "blue",mid = "white",high = "red",midpoint = 0,
                       breaks = c(-325,-200,-100,0,100,200,325),
                       labels = c(expression("Heterozygote underabundance ">=325),"200","100",
                                  "0","100","200",expression("Heterozygote overabundance ">=325)),
                       limits = c(-325,325),
                       guide = guide_colorbar(label.position = "left")) +
  # guides(fill = guide_colorbar(title=expression(-log[10]*"(p-value)"),
  #                               breaks = c(0,1,2,3,4,5),
  #                               labels = c("A","B","C","D","E",expression("">=5)))) +
  scale_x_discrete(position = "top") +
  labs(fill = expression(-log[10]*"(p-value)")) +
  theme(legend.title = element_text(hjust = 1))
# theme(plot.subtitle = element_text(hjust = 0.5),
#   plot.caption = element_text(hjust = 0.5))
ggsave(paste0("FigsFINAL/HWE_heatmap_uncapped_LRdups.png"),
       plot = HWEplot_uncapped, width = 8, height = 8, units = "in", dpi = 300)

HWE_heatmap_df_LONG

HWEplot_logscale <- ggplot(data = HWE_heatmap_df_LONG,aes(x = cohort,y = gene,fill = pval_log)) +
  geom_tile() +
  geom_text(aes(label = round(abs(pval),2)),color = "black") +
  scale_fill_gradient2(low = "blue",mid = "white",high = "red",midpoint = 0,
                       breaks = c(-2.52,-2,-1,0,1,2,2.52),
                       labels = c(expression("Heterozygote underabundance ">=325),"100","10",
                                  "0","10","100",expression("Heterozygote overabundance ">=325)),
                       limits = c(-2.52,2.52),
                       guide = guide_colorbar(label.position = "left")) +
  # guides(fill = guide_colorbar(title=expression(-log[10]*"(p-value)"),
  #                               breaks = c(0,1,2,3,4,5),
  #                               labels = c("A","B","C","D","E",expression("">=5)))) +
  scale_x_discrete(position = "top") +
  labs(fill = expression(-log[10]*"(p-value)")) +
  theme(legend.title = element_text(hjust = 1))
# theme(plot.subtitle = element_text(hjust = 0.5),
#   plot.caption = element_text(hjust = 0.5))
ggsave(paste0("FigsFINAL/HWE_heatmap_logscale_LRdups.png"),
       plot = HWEplot_logscale, width = 8, height = 8, units = "in", dpi = 300)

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
  
  # print(nrow(annot_filt))
  
  gnomADtab_chr <- gnomADINFO[which(gnomADINFO$CHROM == chrstr),]
  if(length(which(duplicated(gnomADtab_chr$POS))) > 0){
    gnomADtab_chr <- gnomADtab_chr[-which(duplicated(gnomADtab_chr$POS)),]
  }
  
  outdf <- data.frame(Gene = annot_filt$GeneName,
                      PROMMAX_gnomAD = NA,
                      BODYMAX_gnomAD = NA,
                      MAX_gnomAD = NA,
                      ANNOT_gnomAD = NA,
                      PROMMAX_UKB = NA,
                      BODYMAX_UKB = NA,
                      ANNOT_UKB = NA,
                      MAX_UKB = NA)
  
  cat("Getting UKB table")
  block <- 0
  UKBtab_chr <- getUKB_block(block,chr)
  
  UKBtab_chr$POS <- as.numeric(UKBtab_chr$POS)
  
  UKBtab_chr$SITE <- paste0(chrstr,":",UKBtab_chr$POS)
  UKBtab_chr <- UKBtab_chr[which(!(UKBtab_chr$SITE %in% LRsites)),]
  # print(nrow(UKBtab_chr))
  # print(head(UKBtab_chr))
  
  # print(head(UKBtab_chr))
  
  cat("\n")
  for(i in 1:nrow(annot_filt)){
    # for(i in c(1,50,100,150,200,250,300,350,400,434,500,550,600,650,700,752)){
    # for(i in 434)
    # for(i in 1:10){

    cat(annot_filt$GeneName[i],": ",i,"/",nrow(annot_filt),
        "                         \r",sep = "")
    # print(paste0(annot_filt$GeneName[i],": ",i,"/",nrow(annot_filt)))
    
    
    if(i == 1){
      generange <- c(annot_filt$start[i] - 1000,annot_filt$start[i],annot_filt$end[i])
    }else if(abs(annot_filt$start[i] - annot_filt$end[i - 1]) > 1000){
      generange <- c(annot_filt$start[i] - 1000,annot_filt$start[i],annot_filt$end[i])
    }else if(abs(annot_filt$start[i] - annot_filt$end[i - 1]) <= 1000){
      generange <- c(annot_filt$end[i-1],annot_filt$start[i],annot_filt$end[i])
    }
    
    # print(generange)
    # print(generange[1] > max(UKBtab_chr$POS))
    
    while(generange[1] > max(UKBtab_chr$POS) & block != chromblocks[chr]*1000){
      block <- block + 1000
      UKBtab_chr <- getUKB_block(block,chr)
      UKBtab_chr$SITE <- paste0(chrstr,":",UKBtab_chr$POS)
      UKBtab_chr <- UKBtab_chr[which(!(UKBtab_chr$SITE %in% LRsites)),]
      # print(nrow(UKBtab_chr))
    }
    
    # print(length(UKBtab_chr$POS))
    # print(length(which(UKBtab_chr$POS >= generange[1] &
    #                      UKBtab_chr$POS <= generange[3])))
    # print(length(gnomADtab_chr$POS))
    # print(length(which(gnomADtab_chr$POS >= generange[1] &
    #                      gnomADtab_chr$POS <= generange[3])))
    
    if((length(which(UKBtab_chr$POS >= generange[1] &
                    UKBtab_chr$POS <= generange[3])) <= 0) &
       (length(which(gnomADtab_chr$POS >= generange[1] &
                    gnomADtab_chr$POS <= generange[3])) <= 0)){next}
    
    # print(nrow(UKBtab_chr))
    # print(head(UKBtab_chr))
    
    
    
    gnomADtab <- gnomADtab_chr[which(gnomADtab_chr$POS >= generange[1] &
                                       gnomADtab_chr$POS <= generange[3]),]
    UKBtab <- UKBtab_chr[which(UKBtab_chr$POS >= generange[1] &
                                 UKBtab_chr$POS <= generange[3]),]
    
    # print(nrow(UKBtab))
    # print(head(UKBtab))
    
    
    # print(length(UKBtab$SITE))
    # print(length(which(!(UKBtab$SITE %in% LRsites))))
    
    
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
      pval_gnomAD <- -log(pval_gnomAD,base = 10)
      pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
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
      pval_UKB <- -log(pval_UKB,base = 10)
      pval_UKB[which(pval_UKB == Inf)] <- 350
    }
    
    if(length(pval_gnomAD) == 1 & pval_gnomAD[1] == 0){
      pval_gnomAD_prom <- 0
      pval_gnomAD_body <- 0
    }else if(length(which(gnomADtab$POS < generange[2])) == 0){
      pval_gnomAD_prom <- 0
      pval_gnomAD_body <- pval_gnomAD[which(gnomADtab$POS >= generange[2])]
    }else if(length(which(gnomADtab$POS >= generange[2])) == 0){
      pval_gnomAD_prom <- pval_gnomAD[which(gnomADtab$POS < generange[2])]
      pval_gnomAD_body <- 0
    }else{
      pval_gnomAD_prom <- pval_gnomAD[which(gnomADtab$POS < generange[2])]
      pval_gnomAD_body <- pval_gnomAD[which(gnomADtab$POS >= generange[2])]
    }
    
    if(length(pval_UKB) == 1 & pval_UKB[1] == 0){
      pval_UKB_prom <- 0
      pval_UKB_body <- 0
    }else if(length(which(UKBtab$POS < generange[2])) == 0){
      pval_UKB_prom <- 0
      pval_UKB_body <- pval_UKB[which(UKBtab$POS >= generange[2])]
    }else if(length(which(UKBtab$POS >= generange[2])) == 0){
      pval_UKB_prom <- pval_UKB[which(UKBtab$POS < generange[2])]
      pval_UKB_body <- 0
    }else{
      pval_UKB_prom <- pval_UKB[which(UKBtab$POS < generange[2])]
      pval_UKB_body <- pval_UKB[which(UKBtab$POS >= generange[2])]
    }
    
    outdf$PROMMAX_gnomAD[i] <- max(pval_gnomAD_prom,na.rm = TRUE)
    outdf$BODYMAX_gnomAD[i] <- max(pval_gnomAD_body,na.rm = TRUE)
    outdf$PROMMAX_UKB[i] <- max(pval_UKB_prom,na.rm = TRUE)
    outdf$BODYMAX_UKB[i] <- max(pval_UKB_body,na.rm = TRUE)
    
    outdf$MAX_gnomAD[i] <- max(c(outdf$PROMMAX_gnomAD[i],outdf$BODYMAX_gnomAD[i]))
    outdf$MAX_UKB[i] <- max(c(outdf$PROMMAX_UKB[i],outdf$BODYMAX_UKB[i]))
    
    
    
    # print(outdf$PROMMAX_gnomAD[i] > outdf$BODYMAX_gnomAD[i])
    # print(outdf$PROMMAX_gnomAD[i] < outdf$BODYMAX_gnomAD[i])
    # print(outdf$PROMMAX_gnomAD[i] == outdf$BODYMAX_gnomAD[i])
    # 
    if(outdf$PROMMAX_gnomAD[i] > outdf$BODYMAX_gnomAD[i]){
      outdf$ANNOT_gnomAD[i] <- "PROMOTER"
    }else if(outdf$PROMMAX_gnomAD[i] < outdf$BODYMAX_gnomAD[i]){
      outdf$ANNOT_gnomAD[i] <- "BODY"
    }else if(outdf$PROMMAX_gnomAD[i] == outdf$BODYMAX_gnomAD[i]){outdf$ANNOT_gnomAD[i] <- "BOTH"}
    
    if(outdf$PROMMAX_UKB[i] > outdf$BODYMAX_UKB[i]){
      outdf$ANNOT_UKB[i] <- "PROMOTER"
    }else if(outdf$PROMMAX_UKB[i] < outdf$BODYMAX_UKB[i]){
      outdf$ANNOT_UKB[i] <- "BODY"
    }else if(outdf$PROMMAX_UKB[i] == outdf$BODYMAX_UKB[i]){outdf$ANNOT_UKB[i] <- "BOTH"}
    
    # print(outdf[i,])
  }
  
  cat("\n\n")
  cat("Writing Table\n")
  write.table(outdf,paste0("LRdups/NEW_pvals_annotations_LRdups.chr",chr,".txt"),
              sep = "\t",row.names = FALSE,col.names = TRUE)
}

#### Get AoU significance ####
getAoUNull <- function(){
  nonSigList <- read.table("AoU/NonsigGenes_AoU.txt",header = FALSE)
  
  outdf_full <- data.frame(Gene = nonSigList[[1]],
                           Max = NA)
  # print(head(outdf_full))
  
  for(i in 2:nrow(nonSigList)){
    gene <- nonSigList$V1[i]
    
    # print(paste0("Gene = ",gene," (",i,"/",nrow(nonSigList),")"))
    # print("Getting AoU table")
    cat("Gene =",gene,"(",i,"/",nrow(nonSigList),"): Getting AoU table                      \r")
    # print("Reading in male table")
    mfiAoU <- vroom(paste0("AoU/NonSig/",gene,"_fromVDS_WB_M_MergeCounts.txt"),
                    delim = "\t",
                    col_types = "ccccddcddd")
    
    # print("Reading in female table")
    ffiAoU <- vroom(paste0("AoU/NonSig/",gene,"_fromVDS_WB_F_MergeCounts.txt"),
                    delim = "\t",
                    col_types = "ccccddcddd")
    
    # print(head(mfiAoU))
    # print(head(ffiAoU))
    
    mfiAoU$CHROM <- paste0("chr",mfiAoU$CHROM)
    ffiAoU$CHROM <- paste0("chr",ffiAoU$CHROM)
    
    mfiAoU$SITE <- paste0("chr",mfiAoU$POS)
    ffiAoU$SITE <- paste0("chr",ffiAoU$POS)
    
    mfiAoU$POS <- as.numeric(sub(".*:","",mfiAoU$POS))
    ffiAoU$POS <- as.numeric(sub(".*:","",ffiAoU$POS))
    
    # print(head(mfiAoU$SITE))
    # print(head(ffiAoU$SITE))
    # 
    mfiAoU <- mfiAoU[which(!(mfiAoU$SITE %in% LRsites)),]
    ffiAoU <- ffiAoU[which(!(ffiAoU$SITE %in% LRsites)),]
    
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
      next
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
    
    # print(paste0("Gene = ",gene," (",i,"/",nrow(nonSigList),")"))
    # print("Getting Chisq P-vals (AoU)")
    cat("Gene =",gene,"(",i,"/",nrow(nonSigList),"): Getting Chisq P-vals (AoU)             \r")
    chitab_AoU <- data.frame(ALTm = AoUtab$MAC,
                             REFm = AoUtab$MAN - AoUtab$MAC,
                             ALTf = AoUtab$FAC,
                             REFf = AoUtab$FAN - AoUtab$FAC)
    
    pval_AoU <- apply(chitab_AoU,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
    
    log_AoU <- -log(pval_AoU,base = 10)
    
    log_AoU <- log_AoU[which(!(is.na(log_AoU)))]
    
    # print(head(log_AoU))
    
    if(length(which(log_AoU == Inf)) > 0){
      log_AoU[which(log_AoU == Inf)] <- 350
    }
    
    # print(max(log_AoU))
    outdf_full$Max[i] <- max(log_AoU)
    # print(outdf_full$Max[i])
    # print(outdf_full[i,])
  }
  
  # print("outdf_full")
  # print(head(outdf_full))
  
  write.table(outdf_full,"AoU_NullGenes_maxLogP.txt",
              col.names = TRUE,row.names = FALSE,quote = FALSE)
  
  return(outdf_full)
}

library(vroom)

AoUNull <- getAoUNull()

SigGenes <- read.table("SigGenes_LRdup.txt",header = FALSE)[[1]]

bootstrapped_99Quantile <- function(iterations = 1000000){
  AoUNullMax <- AoUNull$Max[which(!(is.na(AoUNull$Max)))]
  outvec <- rep(NA,iterations)
  for(i in 1:iterations){
    cat(i,"/",iterations,"\r")
    AoUNullMax_i <- sample(AoUNullMax,replace = TRUE)
    outvec[i] <- quantile(AoUNullMax_i,0.99)
  }
  cat("\n")
  return(outvec)
}

AoUNull_Quant99 <- bootstrapped_99Quantile()

compareWithNull_AoU <- function(gene){
  # print(paste0("Gene = ",gene," (",i,"/",nrow(nonSigList),")"))
  # print("Getting AoU table")
  cat("Gene =",gene,": Getting AoU table                      \r")
  # print("Reading in male table")
  mfiAoU <- vroom(paste0("AoU/NonSig/",gene,"_fromVDS_WB_M_MergeCounts.txt"),
                  delim = "\t",
                  col_types = "ccccddcddd")
  
  # print("Reading in female table")
  ffiAoU <- vroom(paste0("AoU/NonSig/",gene,"_fromVDS_WB_F_MergeCounts.txt"),
                  delim = "\t",
                  col_types = "ccccddcddd")
  
  # print(head(mfiAoU))
  # print(head(ffiAoU))
  
  mfiAoU$CHROM <- paste0("chr",mfiAoU$CHROM)
  ffiAoU$CHROM <- paste0("chr",ffiAoU$CHROM)
  
  mfiAoU$SITE <- mfiAoU$POS
  ffiAoU$SITE <- ffiAoU$POS
  
  mfiAoU$POS <- as.numeric(sub(".*:","",mfiAoU$POS))
  ffiAoU$POS <- as.numeric(sub(".*:","",ffiAoU$POS))
  
  # print(head(mfiAoU$SITE))
  # print(head(ffiAoU$SITE))
  
  mfiAoU <- mfiAoU[which(!(mfiAoU$SITE %in% LRsites)),]
  ffiAoU <- ffiAoU[which(!(ffiAoU$SITE %in% LRsites)),]
  
  # print(nrow(mfiAoU))
  # print(nrow(ffiAoU))
  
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
    print("No polymorphic sites")
    return(NA)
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
  
  # print(paste0("Gene = ",gene," (",i,"/",nrow(nonSigList),")"))
  # print("Getting Chisq P-vals (AoU)")
  cat("Gene =",gene,"(",i,"/",nrow(nonSigList),"): Getting Chisq P-vals (AoU)             \r")
  chitab_AoU <- data.frame(ALTm = AoUtab$MAC,
                           REFm = AoUtab$MAN - AoUtab$MAC,
                           ALTf = AoUtab$FAC,
                           REFf = AoUtab$FAN - AoUtab$FAC)
  
  pval_AoU <- apply(chitab_AoU,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  
  log_AoU <- -log(pval_AoU,base = 10)
  
  log_AoU <- log_AoU[which(!(is.na(log_AoU)))]
  
  # print(head(log_AoU))
  
  if(length(which(log_AoU == Inf)) > 0){
    log_AoU[which(log_AoU == Inf)] <- 350
  }
  
  if(max(log_AoU) >= quantile(AoUNull$Max,0.95,na.rm = TRUE)){
    cat(gene,"is significant in AoU (",max(log_AoU),")                         ")
  }else{cat(gene,"is not significant in AoU (",max(log_AoU),")                         ")}
  cat("\n")
}

compareWithNull_AoU("SVEP1")

for(i in SigGenes){
  compareWithNull_AoU(i)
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
  
  outdfgnomAD <- outdfgnomAD[which(!(outdfgnomAD$SITE %in% LRsites)),]
  outdfgnomAD <- outdfgnomAD[which(!(outdfgnomAD$SITE %in% mismapped$site)),]
  outdfUKB <- outdfUKB[which(!(outdfUKB$SITE %in% LRsites)),]
  outdfUKB <- outdfUKB[which(!(outdfUKB$SITE %in% mismapped$site)),]
  outdfAoU <- outdfAoU[which(!(outdfAoU$SITE %in% LRsites)),]
  outdfAoU <- outdfAoU[which(!(outdfAoU$SITE %in% mismapped$site)),]
  
  write.table(outdfgnomAD,paste0("LRdups/pvals_AllSNPs_",gene,"_gnomAD_LRdups.txt"),
              col.names = TRUE,row.names = FALSE,quote = FALSE,sep = "\t")
  write.table(outdfUKB,paste0("LRdups/pvals_AllSNPs_",gene,"_UKB_LRdups.txt"),
              col.names = TRUE,row.names = FALSE,quote = FALSE,sep = "\t")
  write.table(outdfAoU,paste0("LRdups/pvals_AllSNPs_",gene,"_AoU_LRdups.txt"),
              col.names = TRUE,row.names = FALSE,quote = FALSE,sep = "\t")
}

#### RUN CODE ####

genelist <- c("GRID2","ANKRD36","ANKRD36C","DUS2","CNTNAP2","LAMA2","RUNX1",
              "PTPRM","DCC","DLG2","DPEP2","SVEP1")

# getPvalsGene("GRID2")

# inval <- commandArgs(trailingOnly = TRUE)[1]
# 
# inval <- as.numeric(inval)

for(g in genelist){
  getPvalsGene(g)
}

getPvalsGene("SVEP1")

# getPvalsNew(inval)

#### Get MAGMA coordinates to RSID ####

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/LRdups/")

library(biomaRt)

snpcoords <- read.table("pvals_AllSNPs_SVEP1_UKB_LRdups.txt",header = TRUE)
snpcoords$CHRNUM <- sub("chr(.?)","\\1",snpcoords$CHROM)

snpMart <- useEnsembl(biomart = "snps", dataset = "hsapiens_snp",mirror = "www")

snpcoords$formatted <- paste(snpcoords$CHRNUM,snpcoords$POS,snpcoords$POS,sep = ":")

rsids_result <- getBM(attributes = c('refsnp_id','chr_name','chrom_start'),
  filters = 'chromosomal_region',
  values = snpcoords$formatted[1:20],
  mart = snpMart
)

makebedfile <- function(gene,db){
  infi <- read.table(paste0("pvals_AllSNPs_",gene,"_",db,"_LRdups.txt"),header = TRUE)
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
    "SVEP1","PTPRM","DCC","DLG2","DPEP2")){
  for(dbi in c("gnomAD","UKB","AoU")){
    print(paste(genei,dbi))
    makebedfile(genei,dbi)
  }
}

# To get rsid from sites

mergePvalsRsids <- function(gene,db){
  inpval <- read.table(paste0("pvals_AllSNPs_",gene,"_",db,"_LRdups.txt"),header = TRUE)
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
               "SVEP1","PTPRM","DCC","DLG2","DPEP2")){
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
for(genei in c("ANKRD36","ANKRD36C","GRID2","SVEP1","LAMA2","CNTNAP2","DLG2",
               "DUS2","DPEP2","PTPRM","DCC","RUNX1")){
  dfout <- rbind(dfout,df[which(df$NAME == genei),])
}

dfout <- df[which(df$NAME %in% c("ANKRD36","ANKRD36C","GRID2","SVEP1",
                                  "LAMA2","CNTNAP2","DLG2",
                                  "DUS2","DPEP2","PTPRM","DCC","RUNX1")),]

write.table(dfout,"GenesofInterest_LRdups.NCBI38.gene.loc",
            col.names = FALSE,row.names = FALSE,sep = "\t",quote = FALSE)

for(dbi in c("gnomAD","UKB","AoU")){
  print(dbi)
  indf <- read.table(paste0(dbi,"_snploc.txt"))
  outdf <- indf
  outdf[[2]] <- sub("chr(.?)","\\1",outdf[[2]])
  write.table(outdf,paste0(dbi,"_snploc_formatted.txt"),
              col.names = FALSE,row.names = FALSE,sep = "\t",quote = FALSE)
}

getMAGMAtab <- function(){
  gnomADdf <- read.table("magma_gnomAD.db_loc.genes.out",header = TRUE)
  UKBdf <- read.table("magma_UKB.db_loc.genes.out",header = TRUE)
  AoUdf <- read.table("magma_AoU.db_loc.genes.out",header = TRUE)
  
  outdf <- data.frame(GENE = union(gnomADdf$GENE,union(UKBdf$GENE,AoUdf$GENE)),
                      gnomAD = NA,
                      UKB = NA,
                      AoU = NA)
  
  for(g in outdf$GENE){
    if(g %in% gnomADdf$GENE){
      outdf$gnomAD[which(outdf$GENE == g)] <- gnomADdf$P[which(gnomADdf$GENE == g)]
    }
    if(g %in% UKBdf$GENE){
      outdf$UKB[which(outdf$GENE == g)] <- UKBdf$P[which(UKBdf$GENE == g)]
    }
    if(g %in% AoUdf$GENE){
      outdf$AoU[which(outdf$GENE == g)] <- AoUdf$P[which(AoUdf$GENE == g)]
    }
  }
  
  return(outdf)
}

MAGMAtab <- getMAGMAtab()
MAGMAtabSUM = MAGMAtab$gnomAD * MAGMAtab$UKB * MAGMAtab$AoU
MAGMAtab <- MAGMAtab[order(MAGMAtabSUM),]

#### Get Top Genes ####

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/LRdups/")

pvaldf <- read.table("NEW_pvals_annotations_LRdups.chr1.txt",header = TRUE)

for(i in 2:22){
  chr <- paste0("chr",i)
  pvaldf_i <- read.table(paste0("NEW_pvals_annotations_LRdups.",chr,".txt"),
                         header = TRUE)
  pvaldf <- rbind(pvaldf,pvaldf_i)
}

summary(pvaldf$MAX_gnomAD)
summary(pvaldf$MAX_UKB)

pvaldf <- pvaldf[-which(is.na(pvaldf$MAX_gnomAD)),]

SigGenes <- sort(pvaldf$Gene[which(pvaldf$MAX_gnomAD >= quantile(pvaldf$MAX_gnomAD,0.99) &
                                     pvaldf$MAX_UKB >= quantile(pvaldf$MAX_UKB,0.99))])

write.table(SigGenes,"SigGenes_LRdup.txt",
            col.names = FALSE,row.names = FALSE,quote = FALSE)

#### Get AF Diff Figs ####

getAFPlot_Figs <- function(gene){
  # gene <- "GRID2"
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
  
  gnomADtab$SITE <- paste0(chr,":",gnomADtab$POS)
  UKBtab$SITE <- paste0(chr,":",UKBtab$POS)
  AoUtab$SITE <- paste0(chr,":",AoUtab$POS)
  
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% LRsites)),]
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% mismapped$site)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% LRsites)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% mismapped$site)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% LRsites)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% mismapped$site)),]
  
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
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  maxindex_gnomAD <- which(plotdf$xvals == gnomADsite/1000000)
  maxindex_UKB <- which(plotdf$xvals == UKBsite/1000000)
  maxindex_AoU <- which(plotdf$xvals == AoUsite/1000000)
  
  print("Sites")
  print(maxindex_gnomAD)
  print(maxindex_UKB)
  print(maxindex_AoU)
  print(gnomADsite)
  print(UKBsite)
  print(AoUsite)
  
  gnomADmax <- c(plotdf$gnomADy[maxindex_gnomAD],plotdf$UKBy[maxindex_gnomAD],plotdf$AoUy[maxindex_gnomAD])
  UKBmax <- c(plotdf$gnomADy[maxindex_UKB],plotdf$UKBy[maxindex_UKB],plotdf$AoUy[maxindex_UKB])
  AoUmax <- c(plotdf$gnomADy[maxindex_AoU],plotdf$UKBy[maxindex_AoU],plotdf$AoUy[maxindex_AoU])
  
  gnomADmax_col <- c(plotdf$gnomADcol[maxindex_gnomAD],plotdf$UKBcol[maxindex_gnomAD],plotdf$AoUcol[maxindex_gnomAD])
  UKBmax_col <- c(plotdf$gnomADcol[maxindex_UKB],plotdf$UKBcol[maxindex_UKB],plotdf$AoUcol[maxindex_UKB])
  AoUmax_col <- c(plotdf$gnomADcol[maxindex_AoU],plotdf$UKBcol[maxindex_AoU],plotdf$AoUcol[maxindex_AoU])
  
  pointsdf <- data.frame(xvals = c(gnomADsite,UKBsite,AoUsite)/1000000,
                         gnomADvals = c(gnomADmax[1],UKBmax[1],AoUmax[1]),
                         UKBvals = c(gnomADmax[2],UKBmax[2],AoUmax[2]),
                         AoUvals = c(gnomADmax[3],UKBmax[3],AoUmax[3]),
                         gnomADcols = c(gnomADmax_col[1],UKBmax_col[1],AoUmax_col[1]),
                         UKBcols = c(gnomADmax_col[2],UKBmax_col[2],AoUmax_col[2]),
                         AoUcols = c(gnomADmax_col[3],UKBmax_col[3],AoUmax_col[3]))
  
  print("PointsDF")
  print(pointsdf)
  
  print(max(UKBcol,na.rm = TRUE))
  print(max(gnomADcol,na.rm = TRUE))
  print(max(AoUcol,na.rm = TRUE))
  
  print(summary(UKBcol))
  print(summary(gnomADcol))
  print(summary(AoUcol))
  print(summary(UKBcol/5))
  print(summary(gnomADcol/5))
  print(summary(AoUcol/5))
  
  cat("Allele Freq Diff Concordance\n")
  cat("database\tgnomAD\tUKB\tAoU\n")
  cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  # if(gene == "ANKRD36"){taglab <- "A"}
  # if(gene == "ANKRD36C"){taglab <- "B"}
  # if(gene == "ADRA1B"){taglab <- "C"}
  # if(gene == "GRID2"){taglab <- "A"}
  # if(gene == "DUS2"){taglab <- "B"}
  # if(gene == "CNTNAP2"){taglab <- "C"}
  # if(gene == "LAMA2"){taglab <- "D"}
  # if(gene == "RUNX1"){taglab <- "E"}
  # if(gene == "PTPRM"){taglab <- "F"}
  # if(gene == "DCC"){taglab <- "G"}
  # if(gene == "DLG2"){taglab <- "H"}
  # if(gene == "DPEP2"){taglab <- "I"}
  taglab = ""
  
  gnomADplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C1E5F5",alpha = 0.8,color = NA) +
    # annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
    #          y = max(plotdf$gnomADy),label = gene,
    #          color = "darkgrey",hjust = 0) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank()) +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          # axis.text.y = element_blank(),
          # axis.ticks.y = element_blank(),
          legend.position = "none",
          axis.text.y = element_text(size = 24),
          axis.title.y = element_text(size = 2),
          plot.title = element_text(size = 30),
          plot.tag = element_text(size = 24)) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.05,0.134,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2)) +
    geom_point(data = pointsdf[c(3,2,1),],
               aes(x = xvals,y = gnomADvals,size = gnomADcols*2),
               color = c("blue","darkgreen","purple")[c(3,2,1)],shape = c(15,15,15)[c(3,2,1)]) +
    labs(title = gene,
         tag = taglab)
  
  # if(gene == "ADRA1B"){
  #   gnomADplot <- gnomADplot +
  #     scale_y_continuous(breaks = c(0,0.02,0.04,0.06,0.08),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # if(gene == "GRID2"){
  #   gnomADplot <- gnomADplot + geom_point(data = pointsdf[1,],
  #              aes(x = xvals,y = gnomADvals,size = gnomADcols*2),
  #              color = c("blue","darkgreen","purple")[1],shape = c(15,15,15)[1])
  # }else{
  #   gnomADplot <- gnomADplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = gnomADvals,size = gnomADcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  UKBplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C2F1C8",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "bottom") +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y = element_text(size = 24),
          axis.title.y = element_text(size = 2)) +
    # axis.ticks.y=element_blank()) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    guides(size = guide_legend()) +
    scale_size_continuous(range = c(0,2),
                          labels = c("1","",expression(10^-175),"",expression(10^-350)),
                          name = "Chi-squared test p-value") +
    geom_point(data = pointsdf[c(1,3,2),],
               aes(x = xvals,y = UKBvals,size = UKBcols*2),
               color = c("blue","darkgreen","purple")[c(1,3,2)],shape = c(15,15,15)[c(1,3,2)])
  
  # if(gene == "GRID2"){
  #   UKBplot <- UKBplot + geom_point(data = pointsdf[2,],
  #              aes(x = xvals,y = UKBvals,size = UKBcols*2),
  #              color = c("blue","darkgreen","purple")[2],shape = c(15,15,15)[2])
  # }else{
  #   UKBplot <- UKBplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = UKBvals,size = UKBcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  x_breaks <- seq(quantile(plotdf$xvals,0.1),quantile(plotdf$xvals,0.9),length.out = 4)
  print(x_breaks)
  
  AoUplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#F2CFEE",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "purple") +
    geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol*2),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "none",
                          axis.title.y = element_text(size = 2),
                          # axis.ticks.y = element_blank(),
                          # axis.text.y = element_blank(),
                          # axis.ticks.x = element_blank(),
                          # axis.text.x = element_blank(),
                          axis.text.y = element_text(size = 24),
                          axis.text.x = element_text(size = 24),
                          axis.title.x = element_text(size = 30)) +
    labs(x = paste0("Position (Mbp) on chr",chr),y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_x_continuous(labels = label_number(accuracy = 0.001),
                       breaks = x_breaks) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.012,0.038,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2)) +
    geom_point(data = pointsdf[c(1,2,3),],
               aes(x = xvals,y = AoUvals,size = AoUcols*2),
               color = c("blue","darkgreen","purple")[c(1,2,3)],shape = c(15,15,15)[c(1,2,3)])
  
  # if(gene == "ANKRD36C"){
  #   AoUplot <- AoUplot +
  #     scale_y_continuous(breaks = c(0,0.20,0.40),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # if(gene == "ADRA1B"){
  #   AoUplot <- AoUplot +
  #     scale_y_continuous(breaks = c(0,0.02,0.04,0.06),
  #                        labels = label_number(accuracy = 0.01))
  # }
  # coord_cartesian(ylim = c(-0.4,0.3))
  
  # if(gene == "GRID2"){
  #   AoUplot <- AoUplot + geom_point(data = pointsdf[3,],
  #              aes(x = xvals,y = AoUvals,size = AoUcols*2),
  #              color = c("blue","darkgreen","purple")[3],shape = c(15,15,15)[3])
  # }else{
  #   AoUplot <- AoUplot + geom_point(data = pointsdf[1:3,],
  #              aes(x = xvals,y = AoUvals,size = AoUcols*2),
  #              color = c("blue","darkgreen","purple")[1:3],shape = c(15,15,15)[1:3])
  # }
  
  cbardf <- data.frame(xvals = allSites/1000000,
                       yvals = UKBy,
                       UKBcol = UKBcol/350)
  
  # legendplot <- ggplot() +
  #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  #                 ymin = -Inf,ymax = Inf),fill = "lightgrey",alpha = 0.2,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  #              shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank()) +
  #   labs(y = "UKB",
  #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #   #                       values = c(0,0.33,0.66,1),
  #   #                       rescaler = function(x,...) rescale(x,...),
  #   #                       limits = c(0,1),
  #   #                       breaks = c(0,0.33,0.66,1),
  #   #                       labels = c(0,90,99,1)) +
  #   scale_size_continuous(range = c(0,2),
  #                         breaks = c(0,0.5,1,1.5,2),
  #                         labels = c("1","","","","0"),
  #                         name = "Chi-square P-value")
  
  common_legend <- get_legend(UKBplot)
  
  # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  #                               "indicates genes putatively under SAS"),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  # 
  # main_title <- textGrob(paste0(""),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  # 
  # y_title <- textGrob("Allele Frequency Difference (Male - Female)",
  #                     rot = 90, gp = gpar(fontsize = 24))
  
  if(gene == "ANKRD36" | gene == "GRID2"){
    gnomADplot <- gnomADplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$gnomADy),label = "gnomAD",
               color = "blue",hjust = 0,size = 11)
    UKBplot <- UKBplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$UKBy),label = "UKB",
               color = "darkgreen",hjust = 0,size = 11)
    AoUplot <- AoUplot +
      annotate(geom = "text",x = plotdf$xvals[1],
               y = max(plotdf$AoUy),label = "AoU",
               color = "purple",hjust = 0,size = 11)
  }
  
  UKBplot <- UKBplot + theme(legend.position = "none")
  
  fullplot <- gnomADplot / UKBplot / AoUplot
  
  # print(fullplot)
  
  # ggsave(paste0("FigsFINAL/",gene,"_AFdiff.png"),
  #        plot = fullplot, width = 8, height = 8, units = "in", dpi = 300)
  
  return(fullplot)
  
  # gc(verbose = FALSE)
  # 
}

getAFPlot_PEQG <- function(gene){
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
      #                      AA_M = mfi$AA,
      #                      Aa_M = mfi$Aa,
      #                      aa_M = mfi$aa,
      #                      AA_F = ffi$AA,
      #                      Aa_F = ffi$Aa,
      #                      aa_F = ffi$aa)
      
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
  # if(length(which(duplicated(mfiAoU$POS))) > 0){mfiAoU <- mfiAoU[-which(duplicated(mfiAoU$POS)),]}
  # if(length(which(duplicated(ffiAoU$POS))) > 0){ffiAoU <- ffiAoU[-which(duplicated(ffiAoU$POS)),]}
  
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
  
  AoUHWE <- data.frame(POS = mfiAoU$POS,
                       AA_M = mfiAoU$AA,
                       Aa_M = mfiAoU$Aa,
                       aa_M = mfiAoU$aa,
                       AA_F = ffiAoU$AA,
                       Aa_F = ffiAoU$Aa,
                       aa_F = ffiAoU$aa)
  
  AoUtab$POS <- as.numeric(AoUtab$POS)
  
  AoUHWE$POS <- as.numeric(AoUHWE$POS)
  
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
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  print(max(UKBcol,na.rm = TRUE))
  print(max(gnomADcol,na.rm = TRUE))
  print(max(AoUcol,na.rm = TRUE))
  
  print(summary(UKBcol))
  print(summary(gnomADcol))
  print(summary(AoUcol))
  print(summary(UKBcol/5))
  print(summary(gnomADcol/5))
  print(summary(AoUcol/5))
  
  cat("Allele Freq Diff Concordance\n")
  cat("database\tgnomAD\tUKB\tAoU\n")
  cat("gnomAD\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == gnomADsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == gnomADsite/1000000)])),"\n")
  cat("UKB\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == UKBsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == UKBsite/1000000)])),"\n")
  cat("AoU\t\t",signcat(sign(plotdf$gnomADy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$UKBy[which(plotdf$xvals == AoUsite/1000000)])),"\t",
      signcat(sign(plotdf$AoUy[which(plotdf$xvals == AoUsite/1000000)])),"\n")
  
  gnomADplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C1E5F5",alpha = 0.8,color = NA) +
    # annotate(geom = "text",x = annot$start[which(annot$GeneName == gene)]/1000000,
    #          y = max(plotdf$gnomADy),label = gene,
    #          color = "darkgrey",hjust = 0) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
    geom_point(data = plotdf,aes(x = xvals,y = gnomADy,size = gnomADcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank()) +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          # axis.text.y = element_blank(),
          # axis.ticks.y = element_blank(),
          legend.position = "none",
          axis.title.y = element_text(size = 2)) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.05,0.134,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2))
  
  UKBplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#C2F1C8",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
    geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "bottom") +
    theme(axis.title.x=element_blank(),
          axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.title.y = element_text(size = 2)) +
    # axis.ticks.y=element_blank()) +
    labs(y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    guides(size = guide_legend()) +
    scale_size_continuous(range = c(0,2),
                          labels = c("1","","","",expression(10^-350)),
                          name = "Chi-squared test p-value")
  
  
  x_breaks <- seq(min(plotdf$xvals),max(plotdf$xvals),length.out = 6)
  print(x_breaks)
  
  AoUplot <- ggplot() + 
    geom_rect(aes(xmin = -Inf,
                  xmax = Inf,
                  ymin = -Inf,ymax = Inf),fill = "#F2CFEE",alpha = 0.8,color = NA) +
    geom_hline(yintercept = 0,color = "black") +
    geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "darkred") +
    geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "red") +
    geom_vline(xintercept = AoUsite/1000000,linetype = "solid",color = "orange") +
    geom_point(data = plotdf,aes(x = xvals,y = AoUy,size = AoUcol/5),
               color = rgb(0,0,0,1),shape = 16) +
    theme_light() + theme(panel.grid = element_blank(),
                          legend.position = "none",
                          axis.title.y = element_text(size = 2),
                          # axis.ticks.y = element_blank(),
                          # axis.text.y = element_blank(),
                          # axis.ticks.x = element_blank(),
                          # axis.text.x = element_blank(),
                          axis.title.x = element_text(size = 20)) +
    labs(x = paste0("Position on chr",chr),y = "") +
    scale_y_continuous(labels = label_number(accuracy = 0.001)) +
    scale_x_continuous(labels = label_number(accuracy = 0.001),
                       breaks = x_breaks) +
    scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
                          values = c(0,0.012,0.038,1),
                          rescaler = function(x,...) rescale(x,...),
                          limits = c(0,350)) +
    scale_size_continuous(range = c(0,2))
  # coord_cartesian(ylim = c(-0.4,0.3))
  
  
  cbardf <- data.frame(xvals = allSites/1000000,
                       yvals = UKBy,
                       UKBcol = UKBcol/350)
  
  # legendplot <- ggplot() + 
  #   geom_rect(aes(xmin = annot$start[which(annot$GeneName == gene)]/1000000,
  #                 xmax = annot$end[which(annot$GeneName == gene)]/1000000,
  #                 ymin = -Inf,ymax = Inf),fill = "grey",alpha = 0.2,color = NA) +
  #   geom_hline(yintercept = 0,color = "black") +
  #   geom_vline(xintercept = gnomADsite/1000000,linetype = "solid",color = "blue") +
  #   geom_vline(xintercept = UKBsite/1000000,linetype = "solid",color = "darkgreen") +
  #   geom_point(data = plotdf,aes(x = xvals,y = UKBy,size = UKBcol/5),color = rgb(0,0,0),
  #              shape = 16) +
  #   theme_light() + theme(panel.grid = element_blank(),
  #                         legend.position = "bottom") +
  #   theme(axis.title.x=element_blank(),
  #         axis.text.x=element_blank(),
  #         axis.ticks.x=element_blank()) +
  #   labs(y = "UKB",
  #        color = "p-value percentile") + scale_y_continuous(labels = label_number(accuracy = 0.001)) +
  #   # scale_color_gradientn(colors = c(alpha("lightgrey",0),alpha("orange",0.5),"red","darkred"),
  #   #                       values = c(0,0.33,0.66,1),
  #   #                       rescaler = function(x,...) rescale(x,...),
  #   #                       limits = c(0,1),
  #   #                       breaks = c(0,0.33,0.66,1),
  #   #                       labels = c(0,90,99,1)) +
  #   scale_size_continuous(range = c(0,2),
  #                         breaks = c(0,0.5,1,1.5,2),
  #                         labels = c("1","","","","0"),
  #                         name = "Chi-square P-value")
  
  common_legend <- get_legend(UKBplot)
  
  # main_title <- textGrob(paste0("Significant allele frequency differentiation and concordant sign across biobanks\n",
  #                               "indicates genes putatively under SAS"),
  #                        gp = gpar(fontsize = 14, fontface = "bold"))
  
  main_title <- textGrob(paste0(""),
                         gp = gpar(fontsize = 2, fontface = "bold"))
  
  y_title <- textGrob("Allele Freq Difference (Male - Female)",
                      rot = 90, gp = gpar(fontsize = 24))
  
  fullplot <- grid.arrange(gnomADplot,UKBplot + theme(legend.position = "none"),AoUplot,
                           ncol = 1,heights = c(3.1,3.1,3.1,0.7),
                           top = main_title,left = y_title)
  
  print(fullplot)
  
  ggsave(paste0("FigsPEQG/",gene,"_AFdiff.png"),
         plot = fullplot, width = 8, height = 8, units = "in", dpi = 300)
  
  gc(verbose = FALSE)
  
}

genelist <- c("GRID2","ANKRD36","ANKRD36C","DUS2","CNTNAP2","LAMA2","RUNX1",
              "PTPRM","DCC","DLG2","DPEP2","SVEP1")

for(g in genelist[9:12]){
  Fig1a <- getAFPlot_Figs(g)
  
  ggsave(paste0("LRdups/",g,"_AFPlot.png"),
         plot = Fig1a, width = 8, height = 16, units = "in", dpi = 300)
  
}

for(g in genelist){
  getAFPlot_PEQG(g)
}

for(g in genelist){
  assign(paste0(g,"_HWE"),getAFPlot_NEW_HWE(g))
}

siggenes <- genelist

HWE_heatmap_df <- data.frame(gene = siggenes,
                             UKB_M = NA,
                             UKB_F = NA,
                             AoU_M = NA,
                             AoU_F = NA)

for(g in 1:length(siggenes)){HWE_heatmap_df[g,2:5] <- getAFPlot_NEW_HWE(siggenes[g])}

write.table(HWE_heatmap_df,"LRdups/HWE_heatmap_df_polarized.txt",col.names = TRUE,row.names = FALSE,quote = FALSE)

# Using Table
HWE_heatmap_df <- read.table("LRdups/HWE_heatmap_df_polarized.txt",header = TRUE)

HWE_heatmap_df$UKB_M[which(HWE_heatmap_df$UKB_M == Inf)] <- 325
HWE_heatmap_df$UKB_F[which(HWE_heatmap_df$UKB_F == Inf)] <- 325
HWE_heatmap_df$AoU_M[which(HWE_heatmap_df$AoU_M == Inf)] <- 325
HWE_heatmap_df$AoU_F[which(HWE_heatmap_df$AoU_F == Inf)] <- 325

HWE_heatmap_df$UKB_M[which(HWE_heatmap_df$UKB_M == -Inf)] <- -325
HWE_heatmap_df$UKB_F[which(HWE_heatmap_df$UKB_F == -Inf)] <- -325
HWE_heatmap_df$AoU_M[which(HWE_heatmap_df$AoU_M == -Inf)] <- -325
HWE_heatmap_df$AoU_F[which(HWE_heatmap_df$AoU_F == -Inf)] <- -325

HWE_heatmap_df$pvalsum <- HWE_heatmap_df$UKB_M +
  HWE_heatmap_df$UKB_F +
  HWE_heatmap_df$AoU_M +
  HWE_heatmap_df$AoU_F

HWE_heatmap_df <- HWE_heatmap_df[order(HWE_heatmap_df$pvalsum),]

HWE_heatmap_df_LONG <- data.frame(gene = rep(HWE_heatmap_df$gene),
                                  pval = c(HWE_heatmap_df$UKB_M,
                                           HWE_heatmap_df$UKB_F,
                                           HWE_heatmap_df$AoU_M,
                                           HWE_heatmap_df$AoU_F),
                                  cohort = c(rep("UKB Males",12),
                                             rep("UKB Females",12),
                                             rep("AoU Males",12),
                                             rep("AoU Females",12)))

HWE_heatmap_df_LONG <- HWE_heatmap_df_LONG[nrow(HWE_heatmap_df_LONG):1,]

# HWE_heatmap_df_LONG$gene <- factor(levels = HWE_heatmap_df$gene)

HWE_heatmap_df_LONG$pval_round <- HWE_heatmap_df_LONG$pval

HWE_heatmap_df_LONG$pval_round[which(HWE_heatmap_df_LONG$pval > 5)] <- 5
HWE_heatmap_df_LONG$pval_round[which(HWE_heatmap_df_LONG$pval < -5)] <- -5

HWE_heatmap_df_LONG$pval_sign <- sign(HWE_heatmap_df_LONG$pval)

HWE_heatmap_df_LONG$pval_log <- abs(HWE_heatmap_df_LONG$pval)
HWE_heatmap_df_LONG$pval_log <- log(HWE_heatmap_df_LONG$pval_log,base = 10)
HWE_heatmap_df_LONG$pval_log[which(HWE_heatmap_df_LONG$pval_log < 0)] <- 0
HWE_heatmap_df_LONG$pval_log <- HWE_heatmap_df_LONG$pval_log*HWE_heatmap_df_LONG$pval_sign

# HWE_heatmap_df_LONG$pval <- abs(HWE_heatmap_df_LONG$pval)

HWEplot <- ggplot(data = HWE_heatmap_df_LONG,aes(x = cohort,y = gene,fill = pval_round)) +
  geom_tile() +
  geom_text(aes(label = round(abs(pval),2)),color = "black") +
  scale_fill_gradient2(low = "blue",mid = "white",high = "red",midpoint = 0,
                       breaks = c(-5,-4,-3,-2,-1,0,1,2,3,4,5),
                       labels = c(expression("Heterozygote underabundance ">=5),"4","3","2","1",
                                  "0","1","2","3","4",expression("Heterozygote overabundance ">=5)),
                       limits = c(-5,5),
                       guide = guide_colorbar(label.position = "left")) +
  # guides(fill = guide_colorbar(title=expression(-log[10]*"(p-value)"),
  #                               breaks = c(0,1,2,3,4,5),
  #                               labels = c("A","B","C","D","E",expression("">=5)))) +
  scale_x_discrete(position = "top") +
  labs(fill = expression(-log[10]*"(p-value)")) +
  theme(legend.title = element_text(hjust = 1))
# theme(plot.subtitle = element_text(hjust = 0.5),
#   plot.caption = element_text(hjust = 0.5))
ggsave(paste0("LRdups/HWE_heatmap.png"),
       plot = HWEplot, width = 8, height = 8, units = "in", dpi = 300)

HWEplot_uncapped <- ggplot(data = HWE_heatmap_df_LONG,aes(x = cohort,y = gene,fill = pval)) +
  geom_tile() +
  geom_text(aes(label = round(abs(pval),2)),color = "black") +
  scale_fill_gradient2(low = "blue",mid = "white",high = "red",midpoint = 0,
                       breaks = c(-325,-200,-100,0,100,200,325),
                       labels = c(expression("Heterozygote underabundance ">=325),"200","100",
                                  "0","100","200",expression("Heterozygote overabundance ">=325)),
                       limits = c(-325,325),
                       guide = guide_colorbar(label.position = "left")) +
  # guides(fill = guide_colorbar(title=expression(-log[10]*"(p-value)"),
  #                               breaks = c(0,1,2,3,4,5),
  #                               labels = c("A","B","C","D","E",expression("">=5)))) +
  scale_x_discrete(position = "top") +
  labs(fill = expression(-log[10]*"(p-value)")) +
  theme(legend.title = element_text(hjust = 1))
# theme(plot.subtitle = element_text(hjust = 0.5),
#   plot.caption = element_text(hjust = 0.5))
ggsave(paste0("LRdups/HWE_heatmap_uncapped.png"),
       plot = HWEplot_uncapped, width = 8, height = 8, units = "in", dpi = 300)

HWEplot_logscale <- ggplot(data = HWE_heatmap_df_LONG,aes(x = cohort,y = gene,fill = pval_log)) +
  geom_tile() +
  geom_text(aes(label = round(abs(pval),2)),color = "black") +
  scale_fill_gradient2(low = "blue",mid = "white",high = "red",midpoint = 0,
                       breaks = c(-2.52,-2,-1,0,1,2,2.52),
                       labels = c(expression("Heterozygote underabundance ">=325),"100","10",
                                  "0","10","100",expression("Heterozygote overabundance ">=325)),
                       limits = c(-2.52,2.52),
                       guide = guide_colorbar(label.position = "left")) +
  # guides(fill = guide_colorbar(title=expression(-log[10]*"(p-value)"),
  #                               breaks = c(0,1,2,3,4,5),
  #                               labels = c("A","B","C","D","E",expression("">=5)))) +
  scale_x_discrete(position = "top") +
  labs(fill = expression(-log[10]*"(p-value)")) +
  theme(legend.title = element_text(hjust = 1))
# theme(plot.subtitle = element_text(hjust = 0.5),
#   plot.caption = element_text(hjust = 0.5))
ggsave(paste0("LRdups/HWE_heatmap_logscale.png"),
       plot = HWEplot_logscale, width = 8, height = 8, units = "in", dpi = 300)

#### Get P-val Distributions ####

setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/LRdups/")

i <- 1
pvaldistdf <- read.table(paste0("NEW_pvals_annotations_LRdups.chr",i,".txt"),
                         header = TRUE,sep = "\t")
for(i in 2:22){
  print(i)
  pvaldistdf <- rbind(pvaldistdf,
                      read.table(paste0("NEW_pvals_annotations_LRdups.chr",i,".txt"),
                                 header = TRUE,sep = "\t"))
}

pvaldistdf <- pvaldistdf[-which(is.na(pvaldistdf$PROMMAX_gnomAD)),]

hist(pvaldistdf$MAX_gnomAD[which(pvaldistdf$MAX_gnomAD < 50)],
     breaks = 50,col = "grey",
     xlab = expression(-log[10]*"(p-value)"),
     main = "Distribution of p-values in gnomAD")
abline(v = quantile(pvaldistdf$MAX_gnomAD,0.99),lty = "dashed",col = "red")

hist(pvaldistdf$MAX_UKB[which(pvaldistdf$MAX_UKB < 15)],
     breaks = 100,col = "grey",
     xlab = expression(-log[10]*"(p-value)"),
     main = "Distribution of p-values in UKB")
abline(v = quantile(pvaldistdf$MAX_UKB,0.99),lty = "dashed",col = "red")

AoUNullDist <- read.table("C:/Users/mattj/Desktop/UTA/HumanSperm/AoU_NullGenes_maxLogP.txt",
                          header = TRUE)

AoUNullDist <- AoUNullDist[-which(is.na(AoUNullDist$Max)),]
AoUNullDist <- AoUNullDist[which(AoUNullDist$Max <= 20),]
hist(AoUNullDist$Max,breaks = 20,
     xlab = expression(-log[10]*"(p-value)"),
     main = "Distribution of p-values in AoU")
abline(v = quantile(AoUNullDist$Max,0.99),col = "red",lty = "dashed")

#### Get focal SNPs to RSID ####
setwd("C:/Users/mattj/Desktop/UTA/HumanSperm/")

library(biomaRt)

FocalSNPsdf <- read.table("LRdups/FocalSNPs_loc_LRdups.txt",
                          header = TRUE)

snpcoordsformatted <- c(paste(FocalSNPsdf$Chr,FocalSNPsdf$gnomAD,FocalSNPsdf$gnomAD,
                            sep = ":"),
                        paste(FocalSNPsdf$Chr,FocalSNPsdf$UKB,FocalSNPsdf$UKB,
                              sep = ":"),
                        paste(FocalSNPsdf$Chr,FocalSNPsdf$AoU,FocalSNPsdf$AoU,
                              sep = ":"))

snpcoordsformatted <- c(paste(FocalSNPsdf$Chr,FocalSNPsdf$gnomAD,
                              sep = ":"),
                        paste(FocalSNPsdf$Chr,FocalSNPsdf$UKB,
                              sep = ":"),
                        paste(FocalSNPsdf$Chr,FocalSNPsdf$AoU,
                              sep = ":"))

snpMart <- useEnsembl(biomart = "snps", dataset = "hsapiens_snp",mirror = "www")

rsids_result <- getBM(attributes = c('refsnp_id','chr_name','chrom_start'),
                      filters = 'chromosomal_region',
                      values = snpcoordsformatted,
                      mart = snpMart
)

#### Get Selection Coefficients ####

getSelectionCoefficient <- function(gene){
  # gene <- "GRID2"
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
  
  
  gnomADtab$SITE <- paste0(chr,":",gnomADtab$POS)
  UKBtab$SITE <- paste0(chr,":",UKBtab$POS)
  AoUtab$SITE <- paste0(chr,":",AoUtab$POS)
  
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% LRsites)),]
  gnomADtab <- gnomADtab[which(!(gnomADtab$SITE %in% mismapped$site)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% LRsites)),]
  UKBtab <- UKBtab[which(!(UKBtab$SITE %in% mismapped$site)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% LRsites)),]
  AoUtab <- AoUtab[which(!(AoUtab$SITE %in% mismapped$site)),]
  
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
  pval_gnomAD <- -log(pval_gnomAD,base = 10)
  pval_gnomAD[which(pval_gnomAD == Inf)] <- 350
  
  cat("Getting Chisq P-vals (UKB)\n")
  chitab_UKB <- data.frame(ALTm = UKBtab$MAC,
                           REFm = UKBtab$MAN - UKBtab$MAC,
                           ALTf = UKBtab$FAC,
                           REFf = UKBtab$FAN - UKBtab$FAC)
  pval_UKB <- apply(chitab_UKB,1,function(x) chisq.test(matrix(x,nrow = 2))$p.value)
  pval_UKB <- -log(pval_UKB,base = 10)
  pval_UKB[which(pval_UKB == Inf)] <- 350
  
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
  pval_AoU <- -log(pval_AoU,base = 10)
  pval_AoU[which(pval_AoU == Inf)] <- 350
  
  gnomADx <- gnomADtab$POS
  UKBx <- UKBtab$POS
  AoUx <- AoUtab$POS
  
  allSites <- sort(union(c(gnomADx),c(UKBx,AoUx)))
  
  # head(allSites)
  
  gnomADindex <- which(pval_gnomAD == max(pval_gnomAD,na.rm = TRUE))
  UKBindex <- which(pval_UKB == max(pval_UKB,na.rm = TRUE))
  AoUindex <- which(pval_AoU == max(pval_AoU,na.rm = TRUE))
  
  if(length(gnomADindex > 1)){
    gnomADindex <- gnomADindex[which(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex]) ==
                                       max(abs(gnomADtab$AF_nfe_XY[gnomADindex] - gnomADtab$AF_nfe_XX[gnomADindex])))]
  }
  if(length(UKBindex > 1)){
    UKBindex <- UKBindex[which(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex]) ==
                                 max(abs(UKBtab$MAF[UKBindex] - UKBtab$FAF[UKBindex])))]
  }
  if(length(AoUindex > 1)){
    AoUindex <- AoUindex[which(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex]) ==
                                 max(abs(AoUtab$MAF[AoUindex] - AoUtab$FAF[AoUindex])))]
  }
  
  gnomADsite <- gnomADx[gnomADindex]
  UKBsite <- UKBx[UKBindex]
  AoUsite <- AoUx[AoUindex]
  
  higherallele <- rep(NA,length(allSites))
  higherallele[which(allSites %in% AoUx)] <- AoUtab$REF
  higherallele[which(allSites %in% AoUx)][which(AoUtab$MAF < AoUtab$FAF)] <- AoUtab$ALT
  higherallele[which(allSites %in% gnomADx)] <- gnomADtab$REF
  higherallele[which(allSites %in% gnomADx)][which(gnomADtab$AF_nfe_XY < gnomADtab$AF_nfe_XX)] <- gnomADtab$ALT
  higherallele[which(allSites %in% UKBx)] <- UKBtab$REF
  higherallele[which(allSites %in% UKBx)][which(UKBtab$MAF < UKBtab$FAF)] <- UKBtab$ALT
  
  gnomADy <- rep(0,length(allSites))
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] -
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADy[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])]) -
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  gnomADAFm <- rep(0,length(allSites))
  gnomADAFm[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XY[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADAFm[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XY[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  gnomADAFf <- rep(0,length(allSites))
  gnomADAFf[which(allSites %in% gnomADx)][which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])] <-
    gnomADtab$AF_nfe_XX[which(gnomADtab$REF == higherallele[which(allSites %in% gnomADx)])]
  gnomADAFf[which(allSites %in% gnomADx)][which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])] <-
    (1 - gnomADtab$AF_nfe_XX[which(gnomADtab$REF != higherallele[which(allSites %in% gnomADx)])])
  
  # altAll_gnomAD <- gnomADtab$AC_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AC_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])]
  # refAll_gnomAD <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS > siterange[1] &
  #                                              gnomADtab$POS < siterange[2])] +
  #   gnomADtab$AN_nfe_XX[which(gnomADtab$POS > siterange[1] &
  #                               gnomADtab$POS < siterange[2])] - altAll_gnomAD
  # # print(paste0(altAll_gnomAD,refAll_gnomAD))
  # minorallele_gnomAD <- which(altAll_gnomAD < refAll_gnomAD)
  
  UKBy <- rep(0,length(allSites))
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] -
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBy[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])]) -
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  UKBAFm <- rep(0,length(allSites))
  UKBAFm[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$MAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBAFm[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$MAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  UKBAFf <- rep(0,length(allSites))
  UKBAFf[which(allSites %in% UKBx)][which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])] <-
    UKBtab$FAF[which(UKBtab$REF == higherallele[which(allSites %in% UKBx)])]
  UKBAFf[which(allSites %in% UKBx)][which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])] <-
    (1 - UKBtab$FAF[which(UKBtab$REF != higherallele[which(allSites %in% UKBx)])])
  
  # altAll_UKB <- UKBtab$MAC[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAC[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])]
  # refAll_UKB <- UKBtab$MAN[which(UKBtab$POS > siterange[1] &
  #                                  UKBtab$POS < siterange[2])] +
  #   UKBtab$FAN[which(UKBtab$POS > siterange[1] &
  #                      UKBtab$POS < siterange[2])] - altAll_UKB
  # # print(paste0(altAll_UKB,refAll_UKB))
  # minorallele_UKB <- which(altAll_UKB < refAll_UKB)
  # # if(altAll_UKB > refAll_UKB){minorallele_UKB <- FALSE}
  
  # if(!(UKBsite %in% gnomADtab$POS)){
  #   UKB_gnomADm <- 0
  #   UKB_gnomADf <- 0
  # }else{
  #   UKB_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == UKBsite)]
  #   UKB_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # }
  # if(!(gnomADsite %in% UKBtab$POS)){
  #   gnomAD_UKBm <- 0
  #   gnomAD_UKBf <- 0
  # }else{
  #   gnomAD_UKBm = UKBtab$MAF[which(UKBtab$POS == gnomADsite)]
  #   gnomAD_UKBf = UKBtab$FAF[which(UKBtab$POS == gnomADsite)]
  # }
  
  # UKB_UKBm = UKBtab$MAF[which(UKBtab$POS == UKBsite)]
  # UKB_UKBf = UKBtab$FAF[which(UKBtab$POS == UKBsite)]
  # gnomAD_gnomADm = gnomADtab$AF_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomADf = gnomADtab$AF_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  
  # if(!minorallele_UKB){
  #   UKB_UKBm <- 1- UKB_UKBm
  #   UKB_UKBf <- 1- UKB_UKBf
  #   UKB_gnomADm <- 1 - UKB_gnomADm
  #   UKB_gnomADf <- 1 - UKB_gnomADf
  # }
  # if(!minorallele_gnomAD){
  #   gnomAD_gnomADm <- 1 - gnomAD_gnomADm
  #   gnomAD_gnomADf <- 1 - gnomAD_gnomADf
  #   gnomAD_UKBm <- 1 - gnomAD_UKBm
  #   gnomAD_UKBf <- 1 - gnomAD_UKBf
  # }
  
  AoUy <- rep(0,length(allSites))
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] - AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUy[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])]) -
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  AoUAFm <- rep(0,length(allSites))
  AoUAFm[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$MAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUAFm[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$MAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  AoUAFf <- rep(0,length(allSites))
  AoUAFf[which(allSites %in% AoUx)][which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])] <-
    AoUtab$FAF[which(AoUtab$REF == higherallele[which(allSites %in% AoUx)])]
  AoUAFf[which(allSites %in% AoUx)][which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])] <-
    (1 - AoUtab$FAF[which(AoUtab$REF != higherallele[which(allSites %in% AoUx)])])
  
  # altAll_AoU <- AoUtab$MAC[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAC[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])]
  # refAll_AoU <- AoUtab$MAN[which(AoUtab$POS > siterange[1] &
  #                                  AoUtab$POS < siterange[2])] +
  #   AoUtab$FAN[which(AoUtab$POS > siterange[1] &
  #                      AoUtab$POS < siterange[2])] - altAll_AoU
  # # print(paste0(altAll_AoU,refAll_AoU))
  # minorallele_AoU <- which(altAll_AoU < refAll_AoU)
  
  # UKB_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == UKBsite)]
  # UKB_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == UKBsite)]
  # UKB_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == UKBsite)]
  # UKB_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == UKBsite)]
  # gnomAD_UKB_AN_m <- UKBtab$MAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_UKB_AN_f <- UKBtab$FAN[which(UKBtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_m <- gnomADtab$AN_nfe_XY[which(gnomADtab$POS == gnomADsite)]
  # gnomAD_gnomAD_AN_f <- gnomADtab$AN_nfe_XX[which(gnomADtab$POS == gnomADsite)]
  # 
  # gnomADy[which(allSites %in% gnomADx)][!minorallele_gnomAD] <- 1 - gnomADy[!minorallele_gnomAD]
  # UKBy[which(allSites %in% UKBx)][!minorallele_UKB] <- 1 - UKBy[!minorallele_UKB]
  # AoUy[which(allSites %in% AoUx)][!minorallele_AoU] <- 1 - AoUy[!minorallele_AoU]
  # 
  # ploty <- c(UKBy[which(allSites == UKBsite)],gnomADy[which(allSites == UKBsite)],
  #            UKBy[which(allSites == gnomADsite)],gnomADy[which(allSites == gnomADsite)])
  # print(ploty)
  
  # AoUx <- allSites
  # AoUy <- rowMeans(cbind(gnomADy,UKBy),na.rm = TRUE)
  # 
  # ploty <- c(ploty,AoUy[which(allSites == UKBsite)],AoUy[which(allSites == gnomADsite)])
  
  # print(ploty)
  # 
  # print(head(UKBy))
  # print(head(gnomADy))
  # print(head(AoUy))
  # 
  # print(head(UKBy[which(UKBy > 0)]))
  # print(head(gnomADy[which(gnomADy > 0)]))
  # print(head(AoUy[which(AoUy > 0)]))
  
  # plot(c(1,2),c(min(ploty),max(ploty)),xlim = c(0,3),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "",ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # points(c(1,1,2,2,1,2),ploty,
  #        pch = c(16,5,16,5,8,8),cex = 2.5,
  #        col = c("green","orange","green","orange","purple","purple"))
  # par(mgp=c(3,2,0))
  # axis(1,at = c(1,2),
  #      labels = c(paste0("UKB site\nchr",chr,":",UKBsite),
  #                 paste0("gnomAD site\nchr",chr,":",gnomADsite)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.7),UKB_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 0.4,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 0.2,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 0.6,y = quantile(c(min(ploty),max(ploty)),0.2),UKB_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.8),"Male Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_UKB_AN_m,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.7),gnomAD_gnomAD_AN_m,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # text(x = 2.6,y = quantile(c(min(ploty),max(ploty)),0.3),"Female Alleles Sampled",
  #      adj = 0.5,cex = 0.9)
  # text(x = 2.4,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_UKB_AN_f,
  #      adj = 0.5,col = "green",cex = 0.9)
  # text(x = 2.8,y = quantile(c(min(ploty),max(ploty)),0.2),gnomAD_gnomAD_AN_f,
  #      adj = 0.5,col = "orange",cex = 0.9)
  # 
  # par(mgp=c(3,1,0))
  # 
  # plot(c(siterange[1],siterange[2]),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = paste0("Chr",chr," Position (Mbp)"),
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = UKBsite,col = "green",lty = "dashed")
  # abline(v = gnomADsite,col = "orange",lty = "dotted")
  # points(allSites[which(UKBy != 0)],UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(allSites[which(gnomADy != 0)],gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(allSites[which(UKBy != 0 & gnomADy != 0)],AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(siterange[1],siterange[2],by = 1000),
  #      labels = round(seq(siterange[1],siterange[2],by = 1000)/1000000,digits = 3))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # plot(c(1,length(allSites)),c(min(UKBy,gnomADy),max(UKBy,gnomADy)),
  #      type = "n",
  #      main = paste0("Allele Frequencies for sites near ",gene),
  #      xaxt = "n",xlab = "Sites",
  #      ylab = "Minor Allele Freq Difference (Male - Female)")
  # abline(h = 0,col = "black")
  # abline(v = which(allSites == UKBsite),col = "green",lty = "dashed")
  # abline(v = which(allSites == gnomADsite),col = "orange",lty = "dotted")
  # points(which(UKBy != 0),UKBy[which(UKBy != 0)],
  #        pch = 16,
  #        col = rgb(0,255/256,0,alpha = 0.5))
  # points(which(gnomADy != 0),gnomADy[which(gnomADy != 0)],
  #        pch = 5,
  #        col = rgb(255/256,165/256,0,alpha = 0.5))
  # points(which(UKBy != 0 & gnomADy != 0),AoUy[which(UKBy != 0 & gnomADy != 0)],
  #        pch = 8,
  #        col = rgb(128/256,0,128/256,alpha = 0.5))
  # # par(mgp=c(3,2,0))
  # axis(1,at = seq(1,length(allSites),length.out = 5),
  #      labels = round(seq(1,length(allSites),length.out = 5)))
  # legend("top",xpd = TRUE,inset = c(0,-0.1),horiz = TRUE,
  #        legend = c("UKB",
  #                   "gnomAD",
  #                   "AoU"),
  #        col = c(rgb(0,255/256,0),
  #                rgb(255/256,165/256,0),
  #                rgb(128/256,0,128/256)),
  #        pch = c(16,5,8),cex = 0.7,bty = "n")
  # 
  # par(mgp=c(3,1,0))
  
  gnomADcol <- rep(0,length(allSites))
  gnomADcol[which(allSites %in% gnomADx)] <- pval_gnomAD/max(pval_gnomAD,na.rm = TRUE)
  UKBcol <- rep(0,length(allSites))
  UKBcol[which(allSites %in% UKBx)] <- pval_UKB/max(pval_UKB,na.rm = TRUE)
  AoUcol <- rep(0,length(allSites))
  AoUcol[which(allSites %in% AoUx)] <- pval_AoU/max(pval_AoU,na.rm = TRUE)
  
  negsites <- which(UKBy < 0)
  UKBy[negsites] <- 1 - 1 - UKBy[negsites]
  gnomADy[negsites] <- 1 - 1 - gnomADy[negsites]
  AoUy[negsites] <- 1 - 1 - AoUy[negsites]
  
  plotdf <- data.frame(xvals = allSites/1000000,
                       UKBy = UKBy,
                       gnomADy = gnomADy,
                       AoUy = AoUy,
                       UKBAFm = UKBAFm,
                       UKBAFf = UKBAFf,
                       gnomADAFm = gnomADAFm,
                       gnomADAFf = gnomADAFf,
                       AoUAFm = AoUAFm,
                       AoUAFf = AoUAFf,
                       UKBcol = UKBcol,
                       gnomADcol = gnomADcol,
                       AoUcol = AoUcol)
  
  plotdf <- plotdf[which(plotdf$xvals >= (min(c(gnomADsite,UKBsite,AoUsite)) - 10000)/1000000 &
                           plotdf$xvals <= (max(c(gnomADsite,UKBsite,AoUsite)) + 10000)/1000000),]
  
  maxindex_gnomAD <- which(plotdf$xvals == gnomADsite/1000000)
  maxindex_UKB <- which(plotdf$xvals == UKBsite/1000000)
  maxindex_AoU <- which(plotdf$xvals == AoUsite/1000000)
  
  gnomADmax <- c(plotdf$gnomADy[maxindex_gnomAD],plotdf$UKBy[maxindex_gnomAD],plotdf$AoUy[maxindex_gnomAD])
  UKBmax <- c(plotdf$gnomADy[maxindex_UKB],plotdf$UKBy[maxindex_UKB],plotdf$AoUy[maxindex_UKB])
  AoUmax <- c(plotdf$gnomADy[maxindex_AoU],plotdf$UKBy[maxindex_AoU],plotdf$AoUy[maxindex_AoU])
  
  gnomADmax_col <- c(plotdf$gnomADcol[maxindex_gnomAD],plotdf$UKBcol[maxindex_gnomAD],plotdf$AoUcol[maxindex_gnomAD])
  UKBmax_col <- c(plotdf$gnomADcol[maxindex_UKB],plotdf$UKBcol[maxindex_UKB],plotdf$AoUcol[maxindex_UKB])
  AoUmax_col <- c(plotdf$gnomADcol[maxindex_AoU],plotdf$UKBcol[maxindex_AoU],plotdf$AoUcol[maxindex_AoU])
  
  gnomAD_pzygote <- mean(c(plotdf$gnomADAFm[maxindex_gnomAD],plotdf$gnomADAFf[maxindex_gnomAD]))
  gnomAD_sm <- (gnomAD_pzygote - plotdf$gnomADAFm[maxindex_gnomAD])/(gnomAD_pzygote*(1 - plotdf$gnomADAFm[maxindex_gnomAD]))
  
  print(gnomAD_pzygote)
  print(plotdf$gnomADAFm[maxindex_gnomAD])
  
  UKB_pzygote <- mean(c(plotdf$UKBAFm[maxindex_UKB],plotdf$UKBAFf[maxindex_UKB]))
  UKB_sm <- (UKB_pzygote - plotdf$UKBAFm[maxindex_UKB])/(UKB_pzygote*(1 - plotdf$UKBAFm[maxindex_UKB]))
  
  print(UKB_pzygote)
  print(plotdf$UKBAFm[maxindex_UKB])
  
  AoU_pzygote <- mean(c(plotdf$AoUAFm[maxindex_AoU],plotdf$AoUAFf[maxindex_AoU]))
  AoU_sm <- (AoU_pzygote - plotdf$AoUAFm[maxindex_AoU])/(AoU_pzygote*(1 - plotdf$AoUAFm[maxindex_AoU]))
  
  print(AoU_pzygote)
  print(plotdf$AoUAFm[maxindex_AoU])
  
  cat("\ngnomAD s =",gnomAD_sm,"\n")
  cat("\nUKB s =",UKB_sm,"\n")
  cat("\nAoU s =",AoU_sm,"\n")
  
  return(c(gnomAD_sm,UKB_sm,AoU_sm))
  
}

genelist <- c("GRID2","ANKRD36","ANKRD36C","DUS2","CNTNAP2","LAMA2","RUNX1",
              "PTPRM","DCC","DLG2","DPEP2","SVEP1")

for(i in genelist){
  getSelectionCoefficient(i)
}

for(i in "ANKRD36C"){
  getSelectionCoefficient(i)
}


