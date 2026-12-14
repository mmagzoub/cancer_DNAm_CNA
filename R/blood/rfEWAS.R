library(tidyverse)

install.packages('RefFreeEWAS')

normal.blood <- readr::read_tsv(file = '/home/mo/mmagzoub/DNAm_CNA/data/GSE42861_normal.tsv', col_names = F)

cell.mix <- RefFreeEWAS::RefFreeCellMix(as.matrix(normal.blood), K = 6, iters = 50)

write_tsv(as.data.frame(cell.mix$Omega), file = '/home/mo/mmagzoub/DNAm_CNA/data/rfEWAS_H.tsv', col_names = F)
write_tsv(as.data.frame(cell.mix$Mu), file = '/home/mo/mmagzoub/DNAm_CNA/data/rfEWAS_W.tsv', col_names = F)