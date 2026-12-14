library(readr)
library(dplyr)
library(curatedTCGAData)

project.dir <- '/Volumes/E2/dna_meth_beadchip'

################################
library(curatedTCGAData)

ExperimentHub::setExperimentHubOption('CACHE', paste0(project.dir, '/tcga_tmp'))
rnaseq.exp <- curatedTCGAData(diseaseCode = "BRCA", assays = "RNASeq2GeneNorm", dry.run = F)
rnaseq.samples <- colData(rnaseq.exp)
rnaseq <- assay(rnaseq.exp)
rnaseq <- log2(1 + rnaseq)
rnaseq <- as.data.frame(rnaseq)

array_type = 27
annots <- read_tsv(paste0(project.dir, '/infinium_annotations/transcript/primary_splicoform_', array_type, 'k.tsv'))
common.genes <- intersect(annots$gene, rownames(rnaseq))

annots <- annots %>% filter(gene %in% common.genes)
rnaseq.mask <- rnaseq[annots$gene, ]
rnaseq.mask <- bind_cols(list('cpg' = annots$probeID, 'gene' = annots$gene, rnaseq.mask))

write_tsv(rnaseq.mask, paste0(project.dir, '/data/rnaseq/BRCA/', array_type, 'K/rnaseq_cpg_mask.tsv'))


################################
gistic.dir <- paste0(project.dir, '/BRCA_GISTIC/gdac.broadinstitute.org_BRCA-TP.CopyNumber_Gistic2.Level_4.2016012800.0.0/')

map_probes <-  function(sample.segment){
  sample.segment.by.probe <- left_join(annots %>% rename(c('chromosme' = 'Chromosome')), sample.segment, by = 'Chromosome') %>%
    filter(start >= Start.bp, start <= End.bp) %>%
    dplyr::select(cpg, Seg.CN)

  colnames(sample.segment.by.probe) <- c('cpg', sample.segment[1,1])
  sample.segment.by.probe
}

dnacopy.segments <- read_delim(file = paste0(gistic.dir, '/focal_input.seg.txt'), delim = '\t')
samples.segments <- dnacopy.segments %>% group_by(Sample) %>% group_split()
dnacopy.lrr <- map(samples.segments, map_probes) %>%
  purrr::reduce(full_join, by = 'cpg')

dnacopy.lrr <- saveRDS(lrr, file = file.path(project.dir, 'data', 'tmp', 'focal_seg_27k.Rds'))


# ##TODO download cnv data
# curatedTCGAData(diseaseCode = 'BRCA', dry.run = T)
# cnasnp.exp <- curatedTCGAData(diseaseCode = "BRCA", assays = 'CNVSNP', dry.run = F)
# cnasnp <- assay(cnasnp.exp)
# test <- as.data.frame(cnasnp[1:100, 1:100])
# curatedTCGAData(diseaseCode = 'BRCA', dry.run = T)
# BRCA_GISTIC_AllByGene-20160128
# c('CNASeq', 'CNASNP', 'CNVSNP', 'GISTIC_AllByGene', 'GISTIC_Peaks', 'GISTIC_ThresholdedByGene')