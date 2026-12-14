library(readr)
library(tibble)
library(stringr)
library(dplyr)
library(purrr)

library(biomaRt)

project.dir <- '/Volumes/E2/dna_meth_beadchip'


################################
annots <- read_tsv(paste0(project.dir, '/infinium_annotations/PMID_27924034/hm450_annots.tsv'))
annots <- annots[ ,c('probeID', 'transcriptIDs', 'geneNames', 'transcriptTypes', 'distToTSS')]
annots[ ,c('transcriptIDs', 'geneNames', 'transcriptTypes', 'distToTSS')] <-
  apply(annots[ ,c('transcriptIDs', 'geneNames', 'transcriptTypes', 'distToTSS')], 2, str_split, ';')
annots <- annots[!is.na(annots$geneNames), ]

annots <- apply(annots, 1, function(cpg){
  cpg.genes <- cbind('transcript' = unlist(cpg['transcriptIDs']),
                     'gene' = unlist(cpg['geneNames']),
                     'type' = unlist(cpg['transcriptTypes']),
                     'dist.TSS' = unlist(cpg[['distToTSS']]))
  cpg.genes <- as.data.frame(cpg.genes, stringsAsFactors = F)
  cpg.genes$dist.TSS <- as.numeric(cpg.genes$dist.TSS)
  cpg.genes <- bind_cols('probeID' = rep(cpg[['probeID']], nrow(cpg.genes)), cpg.genes)
  
  cpg.genes
})
annots <- bind_rows(annots)

#use splice variant annotations to prioritize transcript for each cpg where multiple TSS exist for single gene
annots$ensembl_transcript_id <- sapply(annots$transcript, function(transcript) unlist(str_split(transcript, '\\.'))[[1]])
ensembl = useEnsembl(biomart="ensembl", dataset="hsapiens_gene_ensembl")
transcript.annots <- getBM(attributes = c('ensembl_transcript_id', 'transcript_mane_select', 'transcript_appris', 'ccds'),
                           filters = c('ensembl_transcript_id'), values = unique(annots$ensembl_transcript_id), mart = ensembl)

annots <- left_join(annots, transcript.annots, by = 'ensembl_transcript_id')
annots[annots == ''] <- NA
order.appris <- c(paste0('principal', 1:5), paste0('alternative', 1:2), NA)
annots$transcript_appris <- factor(annots$transcript_appris, levels = order.appris, ordered = T)

#order by ccds > transcript_appris > transcript_mane_select > nearest TSS
annots <- annots[order(abs(annots$dist.TSS)), ]
annots <- annots[order(annots$transcript_mane_select), ]
annots <- annots[order(annots$transcript_appris), ]
annots <- annots[order(annots$ccds), ]
annots <- annots[order(annots$gene), ]
annots <- annots[order(annots$probeID), ]

#select top priority transcript
annots <- annots %>% 
  group_by(probeID, gene) %>% 
  filter(row_number() == 1) %>%
  ungroup

cat('genes per cpg')
table((annots %>% group_by(probeID) %>% summarise(n()))[ ,2])

cat('cpgs per gene')
table((annots %>% group_by(gene) %>% summarise(n()))[ ,2])

write_tsv(annots, path = paste0(project.dir, '/infinium_annotations/transcript/primary_splicoform_450k.tsv'))


