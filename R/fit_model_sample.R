library(rGammaGamma)
library(HMM)

library(tictoc)
library(parallel)
library(furrr)

library(ggplot2)
library(gridExtra)
library(RColorBrewer)

library(readr)
library(tibble)
library(stringr)
library(dplyr)
library(purrr)
library(tidyr)

project.dir <- '/Volumes/E2/dna_meth_beadchip'


################################
annots <- read_tsv(file = paste0(project.dir, '/infinium_annotations/PMID_27924034/hm27_annots.tsv'))
annots <- as.data.frame(annots[ ,c('probeID', 'seqnames', 'start', 'end', 'MASK_general')])
annots <- annots[!annots$MASK_general, ]
#annots <- annots[annots$probeID %in% rownames(m), ]
rownames(annots) <- annots$'probeID'
colnames(annots) <- c('cpg', 'chromosome', 'start', 'end', 'MASK_general')

annots$chromosome <- factor(annots$chromosome, levels = paste0('chr', c(1:22, 'X', 'Y')), ordered = T)
annots <- annots[annots$chromosome != 'chrY', ]
annots <- annots[order(annots$start), ]
annots <- annots[order(annots$chromosome), ]

cpgs.keep <- annots$cpg


###############
plot_sample_distributions <- function(intensities, plot.title){
  intensities.stack <- as.data.frame(stack(intensities))
  colnames(intensities.stack) <- c('value', 'sample')
  
  n.colors <- length(unique(intensities.stack$sample))
  plot <- ggplot(intensities.stack, aes(x=value)) + 
    geom_density(aes(group=sample, fill = sample, alpha = 0.5)) +
    scale_fill_manual(values = colorRampPalette(brewer.pal(8,'Dark2'))(n.colors)) + 
    ggtitle(plot.title) +  theme_minimal() + theme(legend.position = 'none')
  plot
}

normalize_cn <- function(cn){
  # center samples by modal lrr (peak estimate correction)
  peak_correct <- function(log.cn){
    calculate_peak <- function(sample.intensity){
      intensity.density <- density(sample.intensity, na.rm = T, kernel = c('gaussian'), n = 512)
      intensity.peak <- intensity.density$x[which.max(intensity.density$y)]
      intensity.peak
    }
    sample.means <- apply(log.cn, 2, calculate_peak)
    peak.corrected <- sapply(1:ncol(log.cn), function(i) log.cn[ ,i] - sample.means[i])
    peak.corrected <- as.data.frame(peak.corrected)
    colnames(peak.corrected) <- colnames(log.cn)
    rownames(peak.corrected) <- rownames(log.cn)
    
    peak.corrected
  }
  
  # center cpgs by mean val among normal samples (ref)
  reference_ratio <- function(log.cn){
    samples_normal <- function(samples){
      str_sub(samples, start = 14, end = 15) == '11'
    }
    lrr <- log.cn - rowMeans(log.cn[, samples_normal(colnames(cn))])
    lrr <- as.data.frame(lrr)
    
    lrr
  }
  
  #scale m and u to deal with na and negative values
  if(any(cn <= 0)) { cn <- cn + abs(min(cn, na.rm = T)) + 1 }
  #log transform
  log.cn <- log2(cn)
  
  lrr <- reference_ratio(log.cn)
  lrr <- peak_correct(lrr)

  cn.normalized <- 10000 * 2^lrr
  cn.normalized
}

u <- read_tsv(file = paste0(project.dir, '/data/met_lvl_2/BRCA/27K_noob/all_met_lvl_2_u.tsv'))
u <- column_to_rownames(u, 'cpg')
u <- u[cpgs.keep, ]
m <- read_tsv(file = paste0(project.dir, '/data/met_lvl_2/BRCA/27K_noob/all_met_lvl_2_m.tsv'))
m <- column_to_rownames(m, 'cpg')
m <- m[cpgs.keep, ]

cn <- m + u
cn <- normalize_cn(cn)

beta <- m / (m + u)
beta[is.na(beta)] <- 0
m <- beta * cn
m[m == 0] <- 1
u <- cn - m

m <- rownames_to_column(m, 'cpg')
write_tsv(m,  paste0(project.dir, '/data/met_lvl_2.5/BRCA/27K/m_normal_center_first.tsv'))
u <- rownames_to_column(u, 'cpg')
write_tsv(u,  paste0(project.dir, '/data/met_lvl_2.5/BRCA/27K/u_normal_center_first.tsv'))



rm(beta, cn)

##################
plot_model_per_sample <- function(m.u., assignments, model.states){
  mixture.weights <- model.states$mixture.weights
  params <- model.states[ ,c('m.alpha', 'm.lambda', 'u.alpha', 'u.lambda')]
  colors <- brewer.pal(max(nrow(params), 3), 'Set1')
  means = model.states[ ,c('comp', 'm.mean', 'u.mean', 'cn.mean', 'beta.mean')]
  colnames(means)[1] <- 'assignment'
  means$cn.mean <- round(as.numeric(as.character(means$cn.mean)))
  means$beta.mean <- round(as.numeric(as.character(means$beta.mean)), digits = 2)
  
  plot.data <- as.data.frame(cbind(M = m.u.[ ,1], U = m.u.[ ,2], 
                                   cn = m.u.[ ,1] + m.u.[ ,2], 
                                   beta = m.u.[ ,1] / (m.u.[ ,1] + m.u.[ ,2]),
                                   assignment = assignments))
  plot.data$assignment <- factor(plot.data$assignment, ordered = T)
  plot.data$cn.mean <- means[plot.data$assignment, 'cn.mean']
  plot.data$beta.mean <- means[plot.data$assignment, 'beta.mean']
  plot.data$location <- annots[rownames(plot.data), 'start']
  
  #scatter plot of M vs U values
  m.u.scatter <- ggplot(data = plot.data, aes(M, U, color = factor(assignment, ordered = T))) + 
    geom_point(alpha = 0.5, size = 2) + scale_color_brewer(palette = 'Set1') +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1), axis.title = element_blank(),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10))
  
  dgamma_weighted <- function(x, shape, rate, weight){
    dgamma(x, shape = shape, rate = rate) * weight
  }
  #histogram of M values
  m.hist <- ggplot(data = plot.data, aes(x = M)) + 
    geom_histogram(aes(y = ..density..), bins = 50, color = 'black', fill = 'white') + scale_y_reverse() +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1), axis.title.y = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_blank(), legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10))
  for(i in 1:nrow(params)){
    m.hist = m.hist + stat_function(fun = dgamma_weighted, args=list(shape=params[i, 'm.alpha'],
                                                                     rate = params[i, 'm.lambda'],
                                                                     weight = mixture.weights[i]), 
                                    geom = 'line', color = colors[i], size = 1)
  }
  #histogram of U values
  u.hist <- ggplot(data = plot.data, aes(x = U)) + 
    geom_histogram(aes(y = ..density..), bins = 50, color = 'black', fill = 'white') + coord_flip() + scale_y_reverse() +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(), axis.text.x = element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.title.x = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10))
  for(i in 1:nrow(params)){
    u.hist = u.hist + stat_function(fun = dgamma_weighted, args=list(shape=params[i, 'u.alpha'], 
                                                                     rate = params[i, 'u.lambda'], 
                                                                     weight = mixture.weights[i]), 
                                    geom = 'line', color = colors[i], size = 1)
  }
  
  #scatter plot of cn values and chromsomal location
  cn.location <- ggplot(plot.data, aes(x = location, color = assignment, fill = assignment)) + 
    geom_point(aes(y = cn), shape = 1, size = 2) + geom_point(aes(y = cn.mean), alpha = 0.5, size = 2) +
    scale_color_brewer(palette = 'Set1') + scale_fill_brewer(palette = 'Set1') +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1),
          axis.text.y = element_text(angle = 90, size = 7.5), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) + 
    xlab('') + ylab('')
  #scatter plot of beta values and chromsomal location
  beta.location <- ggplot(plot.data, aes(x = location, color = assignment, fill = assignment)) + 
    geom_point(aes(y = beta), shape = 1, size = 2) + geom_point(aes(y = beta.mean), alpha = 0.5, size = 2) +
    scale_color_brewer(palette = 'Set1') + scale_fill_brewer(palette = 'Set1') +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1),
          axis.text.y = element_text(angle = 90), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) + 
    xlab('') + ylab('')
  #violin plot of copy number values
  cn.violin <- ggplot(data = plot.data, aes(x = factor(assignment, ordered = T), y = cn, fill = factor(assignment, ordered = T))) + 
    geom_jitter(aes(color = factor(assignment, ordered = T)), width = 0.10) + geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), alpha = 0.50, color = 'black') + 
    #geom_label(data = means, aes(x = factor(assignment, ordered = T), y = cn.mean, label = cn.mean))+
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y = element_blank(),
          axis.text.y = element_blank(), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) +
    scale_fill_brewer(palette = 'Set1') + scale_color_brewer(palette = 'Set1') + ylab('') + xlab('') 
  #violin plot of beta values
  beta.violin <- ggplot(data = plot.data, aes(x = factor(assignment, ordered = T), y = beta, fill = factor(assignment, ordered = T))) + 
    geom_jitter(aes(color = factor(assignment, ordered = T)), width = 0.10) + geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), alpha = 0.50, color = 'black') + 
    #geom_label(data = means, aes(x = factor(assignment, ordered = T), y = beta.mean, label = beta.mean)) +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y = element_blank(),
          axis.text.y = element_blank(), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) +
    scale_fill_brewer(palette = 'Set1') + scale_color_brewer(palette = 'Set1') + ylab('') + xlab('')
  
  grobs.1 <-  arrangeGrob(u.hist, m.u.scatter, m.hist,
                          layout_matrix = matrix(c(1,NA,2,3), nrow = 2), heights = c(4, 1), 
                          widths = c(1, 3))
  grobs.2 <- arrangeGrob(beta.location, beta.violin, cn.location, cn.violin,
                         widths = c(2, 1), nrow = 2)
  grid.arrange(grobs.1,  grobs.2, nrow = 1, widths = c(1, 3))
}


##################
initialize_weights_kmeans <- function(n.comp, m.u.){
  knn <- kmeans(m.u., centers = n.comp)
  sapply(1:n.comp, FUN = function(cluster) as.numeric(knn$cluster == cluster))
}

initialize_weights_random <- function(n.comp, m.u.){
  indices.shuffle <- sample(1:nrow(m.u.))
  partitions <- c(floor(seq(1, nrow(m.u.), nrow(m.u.) / n.comp)), nrow(m.u.) + 1)
  
  sapply(1:n.comp, function(i) {
    part.start <- partitions[i]
    part.end <- partitions[i+1] - 1
    part.indices <- indices.shuffle[part.start:part.end]
    
    w.i <- rep(0, nrow(m.u.))
    w.i[part.indices] <- 1
    w.i
  })
}

update_weights_MM <- function(params, mixture.weights, m.u.){
  #likelihoods
  w <- apply(params, 1, function(params.k){
    ll.M <- dgamma(m.u.[ ,'cpg.M'], shape = params.k['m.alpha'], rate = params.k['m.lambda'], log = T)
    ll.U <- dgamma(m.u.[ ,'cpg.U'], shape = params.k['u.alpha'], rate = params.k['u.lambda'], log = T)
    ll.biv <- ll.M + ll.U
  })
  
  wmax <- apply(w, 1, max) #best fit component
  for (k in 1:ncol(w)) w[, k] <- w[, k] - wmax
  w <- t(mixture.weights * t(exp(w)))
  like <- apply(w, 1, sum)
  w <- (1/like) * w
  llike <- log(like) + wmax
  
  # mixture.weights <- apply(w, 2, sum)/sum(w)
  
  list('weights' = w, 'log.likelihood' = llike)
}

assign_max <- function(w){
  assignment <- w
  comp.max <- apply(assignment, 1, max)
  for (k in 1:ncol(w)) assignment[, k] <- assignment[, k] - comp.max
  assignment <- assignment == 0
  
  labels <- sapply(1:ncol(w), function(i) rep(i, nrow(w)))
  assignment <- assignment * labels
  assignment <- apply(assignment, 1, sum)
  assignment
}


##################
simple_transitions <- function(n.states, odds = 2){
  transition.other <- 1 / ((n.states - 1) + odds)
  transition.self <- odds * transition.other
  
  transition.matrix <- matrix(transition.other, nrow = n.states, ncol = n.states)
  diagonal <- as.logical(diag(x = 1, nrow = n.states, ncol = n.states))
  transition.matrix[diagonal] <- transition.self
  rownames(transition.matrix) <- 1:n.states
  colnames(transition.matrix) <- 1:n.states
  
  transition.matrix
}

initialize_hmm <- function(weights){
  mixture.weights <- apply(weights, 2, sum)/sum(weights)
  assignments.max <- assign_max(weights)
  n.comp <- ncol(weights)
  
  emission.probs <- sapply(1:n.comp, function(i) {
    weights.i <- weights[assignments.max == i, ]
    emission.weights <- apply(weights.i, 2, sum)
    emission.prob  <- emission.weights / nrow(weights.i)
    emission.prob
  })
  colnames(emission.probs) <- 1:n.comp; rownames(emission.probs) <- 1:n.comp
  
  transitions <- sapply(1:(length(assignments.max)-1), function(i) {
    c('start' = assignments.max[[i]], 'end' = assignments.max[[i+1]])
  })
  transitions <- as.data.frame(t(transitions))
  transitions.frequency <- table(transitions)
  transitions.frequency = transitions.frequency + 1
  transitions.probs <- apply(transitions.frequency, 1, function(transition.frequency) {
    transition.frequency / sum(transition.frequency)
  })
  colnames(transitions.probs) <- 1:n.comp; rownames(transitions.probs) <- 1:n.comp
  
  mixture.hmm <- initHMM(States = 1:n.comp,
                         Symbols = 1:n.comp, 
                         startProbs = mixture.weights,
                         transProbs = transitions.probs,
                         emissionProbs = emission.probs)
  mixture.hmm
}

assign_hmm <- function(w, transition.probs = NULL){
  
  modified_viterbi <- function(states, w, start.probs, transition.probs){
    nObservations <- nrow(w)
    nStates = length(states)
    
    w <- t(w)
    v = array(NA, c(nStates, nObservations))
    dimnames(v) = list(states = states, index = 1:nObservations)
    for (state in states) {
      v[state, 1] = log(start.probs[state] * w[state, 1])
    }
    for (k in 2:nObservations) {
      for (state in states) {
        maxi = NULL
        for (previousState in states) {
          temp = v[previousState, k - 1] + log(transition.probs[previousState, state])
          maxi = max(maxi, temp)
        }
        v[state, k] = log(w[state, k]) + maxi
      }
    }
    
    viterbiPath = rep(NA, nObservations)
    for (state in states) {
      if (max(v[, nObservations]) == v[state, nObservations]) {
        viterbiPath[nObservations] = state
        break
      }
    }
    for (k in (nObservations - 1):1) {
      for (state in states) {
        if (max(v[, k] + log(transition.probs[, viterbiPath[k + 1]])) == v[state, k] + log(transition.probs[state, viterbiPath[k + 1]])) {
          viterbiPath[k] = state
          break
        }
      }
    }
    
    viterbiPath
  }
  
  states <- symbols <- 1:ncol(w)
  # start probs are mixture weights
  start.probs <- apply(w, 2, sum)/sum(w)
  # assignments are based on comp which of max likelihood
  assignments.max <- assign_max(w)
  # transition probabilities inferred using viterbiTraining
  if(is.null(transition.probs)){
    mixture.hmm <- initialize_hmm(w)
    learned.hmm <- viterbiTraining(mixture.hmm, assignments.max, 
                                   maxIterations = 100, delta = 1e-9,
                                   pseudoCount = 10)
    transition.probs <- learned.hmm$hmm$transProbs
  }
  
  assignments.viterbi <- modified_viterbi(states = states, w = w, 
                                          start.probs = start.probs,
                                          transition.probs = transition.probs)
  
  list('assignment' = assignments.viterbi, 'transition.probs' = transition.probs)
}


##################
fit_mixture <- function(m.u., n.comp, mixture.name = '', maxiter = 50, tol = 1e-3, initialize = 'kmeans'){
  # m.u.0 <- m.u.
  # m.u. <- m.u.[cpgs, ]
  # n.comp = 8
  # maxiter = 50
  # tol = 0.001
  # initialize = 'kmeans'

  # TODO: figure out how to reinsert nas into w matrix
  # #keep track of which values weren't recorded to include NAs in final assignment
  # val.names <- rownames(m.u.)
  # val.names.na <- apply(m.u., 1, function(sample) any(is.na(sample)))
  # assignments.na <- rep(NA, sum(val.names.na))
  # names(assignments.na) <- val.names[val.names.na]
  # #remove NAs for fitting mixture
  # m.u. <- m.u.[!val.names.na, ]
  
  if(n.comp == 1){
    w <- matrix(1, nrow = nrow(m.u.), ncol = 1)
  }else if (initialize == 'kmeans') {
    w <- initialize_weights_kmeans(n.comp, m.u.)
  }else if (initialize == 'random'){
    w <- initialize_weights_random(n.comp, m.u.)
  }
  
  params <- matrix(Inf, n.comp, 4)
  colnames(params) <- c('m.alpha', 'm.lambda', 'u.alpha', 'u.lambda')
  means <- matrix(Inf, n.comp, 2)
  colnames(means) <- c('m.mean', 'u.mean')
  
  for(i in 1:maxiter){
    # cat(i, '\n')
    means.0 <- means
    mixture.weights <- apply(w, 2, sum)/sum(w)
    
    for(k in 1:n.comp){
      mle.M <- gammaMLE(x = m.u.[ ,1], w = w[,k])
      m.lambda <- 1 / mle.M[['scale']]
      m.alpha <- mle.M[['shape']]
      m.mean <- m.alpha / m.lambda
      
      mle.U <- gammaMLE(x = m.u.[ ,2], w = w[,k])
      u.lambda <- 1 / mle.U[['scale']]
      u.alpha <- mle.U[['shape']]
      u.mean <- u.alpha / u.lambda
      
      params[k, ] <- c(m.alpha, m.lambda, u.alpha, u.lambda)
      means[k, ] <- c(m.mean, u.mean)
    }
    
    mm.update <- update_weights_MM(params, mixture.weights, m.u.)
    w <- mm.update[['weights']]
    # mixture.weights <- mm.update[['mixture.weights']]
    llike <- mm.update[['log.likelihood']]
    
    delta.means <- max(unlist(abs(means.0 - means) / means.0), na.rm = T)
    #cat(delta.means, '\n')
    if(delta.means != -Inf & delta.means < tol) {break}
    
  }
  
  assignments <- assign_max(w)
  
  mixture.cn <- apply(means, 1, sum)
  mixture.beta <- means[ ,'m.mean'] / mixture.cn
  mixture.states <- as.data.frame(cbind('mixture' = rep(mixture.name, n.comp), 'comp' = 1:n.comp, 
                                      'comp.n' = table(assignments), params, 
                                      'mixture.weights' = mixture.weights, means,
                                      'cn.mean' = mixture.cn, 'beta.mean' = mixture.beta))
  # plot_model_per_sample(m.u., assignments, mixture.states)
  
  # add NAs back to assignment
  # assignments <- c(assignments, assignments.na)[val.names]
  list("weights" = w,
       "assignments" = assignments,
       "model.states" = mixture.states,
       "log.likelihood" = sum(llike))
}


##################
sample_mixtures <- function(sample, m, u, chrs.cpgs, max.comp = 25) {
  select_mixture <- function(m.u., mixture.name = ''){
    # 1 component model
    n.comp = 1
    model <- fit_mixture(m.u., n.comp, mixture.name)
    # each component has 4 parameters to specify the bivariate gamma and 1 to specify the mixture weight
    bic = -2 * model$log.likelihood + 5 * n.comp * log(nrow(m.u.))
    
    # 2 to maxComp components model
    for (n in 2:max.comp) {
      
      model.n <- try(fit_mixture(m.u., n, mixture.name), silent = T)
      if (inherits(model.n, "try-error")) { 
        cat(paste0(', mixture failed for ', n))
        break
      }
      
      bic.n = -2 * model.n$log.likelihood + 5 * n * log(nrow(m.u.))
      #check if any comps are empty
      assigned.comp <- unique(model.n$assignments)
      assigned.comp <- assigned.comp[!is.na(assigned.comp)]
      
      if (bic.n < bic & length(assigned.comp) == n){
        bic <- bic.n
        model <- model.n
        n.comp = n
      } else{
        break
      }
    }
    cat(paste0(', fit ', n.comp, ' component model\n'))
    
    if(n.comp > 1){
      hmm.results <- assign_hmm(model$weights)
      assignments.hmm <- hmm.results$assignment
      transition.probs <- hmm.results$transition.probs
    }else{
      assignments.hmm <- NULL
      transition.probs <- NULL
    }
    
       
    list('model.states' = model$model.states,
         "assignments" = model$assignments,
         "assignments.hmm" = assignments.hmm, 
         "transition.probs" = transition.probs)
  }
  
  select_mixture_chromosome <- function(chr.cpgs){
    # chr.cpgs <- chrs.cpgs[2, ]
    chr <- chr.cpgs[['chromosome']]
    cpgs <- unlist(chr.cpgs[['cpgs']])
    cat(paste0(chr, ' mixture'))
    chr.model <- select_mixture(m.u. = m.u.[cpgs, ], mixture.name = chr)
    chr.model
  }
  
  # sample <- colnames(m)[1]
  # sample <- 'TCGA-E2-A158-01A-11D'
  m.u. <- cbind(cpg.M = unlist(m[,sample]),
                cpg.U = unlist(u[,sample]))
  rownames(m.u.) <- rownames(m)
  
  cat(paste0(sample, '\n'))
  # tic()
  sample.mixtures <- apply(chrs.cpgs, 1, select_mixture_chromosome)
  # toc()
  
  sample.model.states <- reduce(lapply(sample.mixtures, function(chr.mixture) chr.mixture$model.states), bind_rows)
  sample.model.states <- bind_cols('sample' = rep(sample, nrow(sample.model.states)), sample.model.states)
  
  sample.transition.probs <- lapply(sample.mixtures,function(chr.mixture) chr.mixture$transition.probs)
  names(sample.transition.probs) <- chrs.cpgs$chromosome
  
  sample.assignments <- unlist(sapply(sample.mixtures, function(arm.mixture) arm.mixture$assignments))
  sample.assignments <- as.data.frame(sample.assignments); colnames(sample.assignments) <- sample
  sample.assignments.hmm <- unlist(sapply(sample.mixtures, function(arm.mixture) arm.mixture$assignments.hmm))
  sample.assignments.hmm <- as.data.frame(sample.assignments.hmm); colnames(sample.assignments.hmm) <- sample
  rownames(sample.assignments.hmm) <- rownames(sample.assignments)
  
  # cpgs.chr2 <- which(rownames(m.u.) %in% unlist(chrs.cpgs[2, 'cpgs']))
  # plot_model_per_sample(m.u. = m.u.[cpgs.chr2, ], assignments = chr.model$assignments[], model.states = chr.model$model.states)
  # plot_model_per_sample(m.u. = m.u.[cpgs.chr2, ], assignments = chr.model$assignments.hmm, model.states = chr.model$model.states)

  out <- list('model.states' = list(sample.model.states), 
       'assignments' = list(sample.assignments),
       'assignments.hmm' = list(sample.assignments.hmm),
       'transition.probs' = list(sample.transition.probs))
  as.tibble(out)
}


##################
chrs.cpgs <- annots %>% group_by(chromosome) %>% summarise('cpgs' = list(cpg))
chrs.cpgs <- chrs.cpgs[!is.na(chrs.cpgs$chromosome), ]

tic()
plan(multiprocess)
samples.mixtures <- furrr::future_map(colnames(m), sample_mixtures, m, u,  chrs.cpgs, 25)
toc()
save(samples.mixtures, file =  paste0(project.dir, '/data/mixture_model/per_sample_hmm/model_per_sample.Rdata'))


##################
load(paste0(project.dir, '/data/mixture_model/per_sample_hmm/model_per_sample.Rdata'))
samples.mixtures <- bind_rows(samples.mixtures)

model.states <- samples.mixtures[, 'model.states'] %>% unnest()
#write_tsv(model.states, paste0(project.dir, '/data/mixture_model/per_sample_hmm/model_states.tsv'))
assignments <- bind_cols(samples.mixtures$assignments)
assignments.hmm <- bind_cols(samples.mixtures$assignments.hmm)

mixture_values <- function(sample.i, value){
  assignment.i <- assignments.hmm[,sample.i,drop = F]
  colnames(assignment.i) <- 'comp'
  assignment.i <- rownames_to_column(assignment.i, 'cpg')
  assignment.i$mixture <- as.character(annots[assignment.i$cpg, 'chromosome'])
  
  sample.model.states <- model.states %>% 
    filter(sample == sample.i) %>%
    select(mixture, comp, value)
  sample.model.states$comp <- as.integer(as.character(sample.model.states$comp))
    
  sample.value <- assignment.i %>% left_join(sample.model.states, by = c('mixture', 'comp'))
  
  sample.value[value]
}

mixture_matrix <- function(assignments, value){
  val.mm <- map(colnames(assignments), mixture_values, value)
  val.mm <- bind_cols(val.mm)
  val.mm <- as.data.frame(apply(val.mm, 2, function(vals) as.numeric(as.character(vals))))
  colnames(val.mm) <- colnames(assignments)
  rownames(val.mm) <- rownames(assignments)
  val.mm
}

u.mm <- mixture_matrix(assignments, 'u.mean')
m.mm <- mixture_matrix(assignments, 'm.mean')
u.mmhmm <- mixture_matrix(assignments.hmm, 'u.mean')
m.mmhmm <- mixture_matrix(assignments.hmm, 'm.mean')

assignments <- rownames_to_column(assignments, 'cpg')
write_tsv(assignments, paste0(project.dir, '/data/mixture_model/per_sample_hmm/assignments_mm.tsv'))
assignments.hmm <- rownames_to_column(assignments.hmm, 'cpg')
write_tsv(assignments.hmm, paste0(project.dir, '/data/mixture_model/per_sample_hmm/assignments_mmhmm.tsv'))
u.mm <- rownames_to_column(u.mm, 'cpg')
write_tsv(u.mm, paste0(project.dir, '/data/mixture_model/per_sample_hmm/u_mm.tsv'))
m.mm <- rownames_to_column(m.mm, 'cpg')
write_tsv(m.mm, paste0(project.dir, '/data/mixture_model/per_sample_hmm/m_mm.tsv'))
u.mmhmm <- rownames_to_column(u.mmhmm, 'cpg')
write_tsv(u.mmhmm, paste0(project.dir, '/data/mixture_model/per_sample_hmm/u_mmhmm.tsv'))
m.mmhmm <- rownames_to_column(m.mmhmm, 'cpg')
write_tsv(m.mmhmm, paste0(project.dir, '/data/mixture_model/per_sample_hmm/m_mmhmm.tsv'))

