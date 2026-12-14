library(tidyverse)
library(DNAcopy)

project.dir <- '/Volumes/E2/dna_meth_beadchip'

################################
# TODO: deal with NAs in beta
m <- read_tsv("/Volumes/E2/dna_meth_beadchip/data/met_lvl_2/BRCA/27K_noob/all_met_lvl_2_m.tsv")
m <- column_to_rownames(m, 'cpg')
u <- read_tsv("/Volumes/E2/dna_meth_beadchip/data/met_lvl_2/BRCA/27K_noob/all_met_lvl_2_u.tsv")
u <- column_to_rownames(u, 'cpg')
cn <- m + u
colnames(cn) <- str_sub(colnames(cn), end = 16)
beta <- m / (m + u)
colnames(beta) <- str_sub(colnames(beta), end = 16)

rm(m, u)

################################
annots <- read_tsv(file = paste0(project.dir, '/infinium_annotations/PMID_27924034/hm27_annots.tsv'))
annots <- as.data.frame(annots[ ,c('probeID', 'seqnames', 'start', 'end', 'MASK_mapping')])
annots <- annots[!annots$MASK_mapping, ]
# annots <- annots[!(annots$seqnames %in% c('chrY', 'chrX')), ]
rownames(annots) <- annots$'probeID'
colnames(annots) <- c('cpg', 'chromosome', 'start', 'end', 'MASK_general')

cpgs.keep <- intersect(rownames(cn), annots$cpg)
annots <- annots %>% filter(cpg %in% cpgs.keep)

annots$chromosome <- str_replace(annots$chromosome, pattern = 'chr', replacement = '')
annots$chromosome <- factor(annots$chromosome, levels = c(1:22, 'X', 'Y'))
annots <- annots[order(annots$start), ]
annots <- annots[order(annots$chromosome), ]


################################
samples_normal <- function(samples){
  str_sub(samples, start = 14, end = 15) == '11'
}

#scale m and u to deal with na and negative values
#log transform
rescale_cn <- function(cn){
  if(any(cn <= 0)) { cn <- cn + abs(min(cn, na.rm = T)) + 1 }
  cn
}

# center cpgs by mean val among normal samples (ref)
reference_ratio <- function(log.cn){
  lrr <- log.cn - rowMeans(log.cn[, samples_normal(colnames(cn))])
  lrr <- as.data.frame(lrr)
  
  lrr
}

# segment data using DNAcopy
dnacopy_segmentation <- function(log.cn){
  cn.object <- CNA(genomdat = log.cn, 
                   chrom = annots[rownames(log.cn), 'chromosome'],
                   maploc = annots[rownames(log.cn), 'start'],
                   data.type = 'logratio', 
                   sampleid = colnames(log.cn))
  segmentation <- segment(cn.object, verbose = 1, 
                          alpha = 0.05, undo.splits = "sdundo", undo.SD = 1)
  segments <- segmentation$output %>%
    mutate(ID = str_replace_all(ID, '\\.', '-'),
           weight = num.mark / nrow(log.cn)) %>%
    rename(c('chromosome' = 'chrom'))
  
  #use peak on density plot to center copy number segments
  calculate_peak <- function(seg.means, seg.weights){
    lrr.density <- density(seg.means, weights = seg.weights,
                           na.rm = TRUE, kernel = c("gaussian"), n = 512)
    lrr.peak <- lrr.density$x[which.max(lrr.density$y)]
    lrr.peak
  }
  segments.peaks <- segments %>% 
    group_by(ID) %>% 
    # sex chromosome may throw off calc
    filter(chromosome != 'X' & chromosome != 'Y') %>%
    summarise(peak = calculate_peak(seg.mean, weight))
  segments <- segments %>% 
    left_join(segments.peaks, by = 'ID') %>%
    mutate(lrr = seg.mean - peak)
  
  segments
}

# construct probe level matrix with segmented data
segment_array <- function(segments){
  map_probes <-  function(sample.segment){
    sample.segment.by.probe <- left_join(annots, sample.segment, by = 'chromosome') %>%
      filter(start >= loc.start, start <= loc.end) %>%
      dplyr::select(cpg, lrr)
    
    colnames(sample.segment.by.probe) <- c('cpg', sample.segment[1,1])
    sample.segment.by.probe
  }
  samples.segments <- segments %>% group_by(ID) %>% group_split()
  lrr.segmented <- map(samples.segments, map_probes) %>%
    purrr::reduce(full_join, by = 'cpg')
  
  lrr.segmented
}
  

################################
cn <- cn[annots$cpg, ]
log.cn <- log2(rescale_cn(cn))
lrr <- reference_ratio(log.cn)
segments <- dnacopy_segmentation(lrr)
write_tsv(segments, file = file.path(project.dir, 'data/met_lvl_3/BRCA/27K/segments.tsv'))
#segments <- read_tsv(file.path(project.dir, 'data/met_lvl_3/BRCA/27K/segments.tsv'))

lrr.segmented <- segment_array(segments)
lrr.segmented <- column_to_rownames(lrr.segmented, 'cpg')

m.segmented <- beta[rownames(lrr.segmented), colnames(lrr.segmented)] * 2^lrr.segmented
u.segmented <- 2^lrr.segmented - m.segmented

m.segmented <- rownames_to_column(m.segmented, 'cpg')
u.segmented <- rownames_to_column(u.segmented, 'cpg')

write_tsv(m.segmented, file = file.path(project.dir, 'data/met_lvl_3/BRCA/27K/m.tsv'))
write_tsv(u.segmented, file = file.path(project.dir, 'data/met_lvl_3/BRCA/27K/u.tsv'))



