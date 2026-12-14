library(minfi)
library(readr)
library(dplyr)
library(tibble)
library(sva)

project.dir <- '/Volumes/E2/dna_meth_beadchip'
data.dir <- '/Volumes/E2/BMIR/Majed/GDC_met_lvl_1'

cancer <- 'BRCA'


#################
dir.27k <- paste0(data.dir, '/', cancer, '/by_batch/27K')
save.dir.27k <- paste0(project.dir, '/data/met_lvl_2/', cancer, '/27K_noob')
if(file.exists(dir.27k)){
  batches.27k <- list.dirs(path = dir.27k, recursive = T, full.names = F)
  batches.27k <- batches.27k[batches.27k != '']
}

dir.450k <- paste0(data.dir, '/', cancer, '/by_batch/450K')
save.dir.450k <- paste0(project.dir, '/data/met_lvl_2/', cancer, '/450K_noob')
if(file.exists(dir.450k)){
  batches.450k <- list.dirs(path = dir.450k, recursive = T, full.names = F)
  batches.450k <- batches.450k[batches.450k != '']
}


#################
preprocess_batch <- function(batch, base.dir, save.dir){
  # batch <- batches.27k[[1]]
  # base.dir <- dir.27k
  # save.dir <- save.dir.27k

  batch.dir <- paste0(base.dir, '/', batch)
  
  sample.sheet <- read.csv(paste0(batch.dir, '/sample_sheet.csv'))
  rownames(sample.sheet) <- paste(sample.sheet$Slide, sample.sheet$Array, sep = '_')
  
  targets <- read.metharray.sheet(batch.dir)
  rgset <- read.metharray.exp(targets = targets)
  
  # rgset <- read.metharray.exp(targets = targets, extended = T)
  # n.beads <- getNBeads(rgset)
  # green <- getGreen(rgset)
  # red <- getRed(rgset)
  
  pval <- detectionP(rgSet = rgset)
  
  gmset.noob <- preprocessNoob(rgSet = rgset, dyeCorr = T, dyeMethod = 'single')
  unmeth <- round(getUnmeth(gmset.noob), digits = 0)
  meth <- round(getMeth(gmset.noob), digits = 0)
  
  colnames(pval) <- colnames(unmeth) <- colnames(meth) <- 
    sample.sheet[colnames(pval), 'Sample_Name']
  pval <- rownames_to_column(as.data.frame(pval), 'cpg')
  unmeth <- rownames_to_column(as.data.frame(unmeth), 'cpg')
  meth <- rownames_to_column(as.data.frame(meth), 'cpg')
  
  write_tsv(pval, path = paste0(save.dir, '/', batch, '_pval.tsv'))
  write_tsv(unmeth, path = paste0(save.dir, '/', batch, '_u.tsv'))
  write_tsv(meth, path = paste0(save.dir, '/', batch, '_m.tsv'))
  
  NULL
}

library(IlluminaHumanMethylation27kmanifest)
library(IlluminaHumanMethylation27kanno.ilmn12.hg19)
lapply(batches.27k, preprocess_batch, dir.27k, save.dir.27k)

library(IlluminaHumanMethylation450kmanifest)
library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
lapply(batches.450k, preprocess_batch, dir.450k, save.dir.450k)


#################
batch_correct <- function(batches, dir){
  # batches <- batches.27k
  # dir <- save.dir.27k
  
  read_batch <- function(batch, type){ 
    batch.data <- read_delim(file = paste0(dir, '/', batch, '_', type, '.tsv'), delim = '\t')
    batch.data <- column_to_rownames(batch.data, 'cpg')
    batch.data
  }
  
  list.batches.u <- lapply(batches, read_batch, 'u')
  list.batches.m <- lapply(batches, read_batch, 'm')
  
  cpg <- rownames(list.batches.u[[1]])
  
  batches.n <- sapply(list.batches.u, ncol)
  batches.samples <- mapply(batches.n, 1:length(batches.n),
                            FUN = function(n, label) rep(label, n))
  batches.samples <- unlist(batches.samples)
  
  batches.u <- bind_cols(list.batches.u); rm(list.batches.u)
  batches.m <- bind_cols(list.batches.m); rm(list.batches.m)
  
  batches.beta <- batches.m / (batches.u + batches.m)
  batches.cn <- batches.u + batches.m; rm(batches.u, batches.m)
  
  batches.cn.combat <- ComBat(dat = as.matrix(batches.cn), batch = batches.samples); rm(batches.cn)
  batches.m.combat <- batches.beta * batches.cn.combat; rm(batches.beta)
  batches.u.combat <- batches.cn.combat - batches.m.combat; rm(batches.cn.combat)
  
  batches.m.combat <- round(batches.m.combat, digits = 0)
  batches.u.combat <- round(batches.u.combat, digits = 0)
  
  batches.m.combat <- cbind(cpg, batches.m.combat)
  batches.u.combat <- cbind(cpg, batches.u.combat)
  write_tsv(batches.m.combat, path = paste0(dir, '/all_met_lvl_2_m.tsv'))
  write_tsv(batches.u.combat, path = paste0(dir, '/all_met_lvl_2_u.tsv'))
  
  NULL
}

met <- batch_correct(batches.27k, save.dir.27k)

##############



