library(rGammaGamma)
# library(wCorr)

library(ggplot2)
library(gridExtra)
library(RColorBrewer)

library(readr)
library(tibble)
library(stringr)
library(dplyr)
library(purrr)
library(tidyr)

library(tictoc)
library(parallel)
library(furrr)

###############
project.dir <- '/Volumes/E2/dna_meth_beadchip'

u <- read_tsv(file = paste0(project.dir, '/data/met_lvl_3/BRCA/27K/u.tsv'))
u <- column_to_rownames(u, 'cpg')
m <- read_tsv(file = paste0(project.dir, '/data/met_lvl_3/BRCA/27K/m.tsv'))
m <- column_to_rownames(m, 'cpg')

u <- u * 100000
m <- m * 100000

samples_normal <- function(samples){
  str_sub(samples, start = 14, end = 15) == '11'
}


###############
# TODO: deal with NAs 
# cpg <- 'cg17793621'
# cpg <- 'cg15523238'
# cpg <- 'cg22643217'
# 
# u.cpg <- t(u[cpg, ])
# m.cpg <- t(m[cpg, ])
# 
# plot.data <- bind_cols(u.cpg, m.cpg)
# colnames(plot.data) <- c('u', 'm')
# plot.data %>%
#   ggplot(aes(x = u, y = m)) + geom_point()

u <- u[!(rownames(u) %in% c('cg17793621', 'cg22643217', 'cg20401549', 'cg15523238')), ]
m <- m[!(rownames(m) %in% c('cg17793621', 'cg22643217', 'cg20401549', 'cg15523238')), ]


##################
plot_model_per_cpg <- function(m.u., assignments, model.states){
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
  plot.data$cn.mean <- means[plot.data$assignment, 'cn.mean']
  plot.data$beta.mean <- means[plot.data$assignment, 'beta.mean']
  plot.data$assignment <- factor(plot.data$assignment, ordered = T)

  #scatter plot of M vs U values
  m.u.scatter <- ggplot(data = plot.data, aes(M, U, color = factor(assignment, ordered = T))) + 
    geom_point(alpha = 0.5, size = 2) + scale_color_brewer(palette = 'Set1') + xlim(0, NA) + ylim(0, NA) +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1), axis.title = element_blank(),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10))
  
  dgamma_weighted <- function(x, shape, rate, weight){
    dgamma(x, shape = shape, rate = rate) * weight
  }
  #histogram of M values
  m.hist <- ggplot(data = plot.data, aes(x = M)) + 
    geom_histogram(aes(y = ..density..), bins = 50, color = 'black', fill = 'white') + scale_y_reverse() + xlim(0, NA) +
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
    geom_histogram(aes(y = ..density..), bins = 50, color = 'black', fill = 'white') + coord_flip() + scale_y_reverse() + xlim(0, NA) +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(), axis.text.x = element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.title.x = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(), legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10))
  for(i in 1:nrow(params)){
    u.hist = u.hist + stat_function(fun = dgamma_weighted, args=list(shape=params[i, 'u.alpha'], 
                                                                     rate = params[i, 'u.lambda'], 
                                                                     weight = mixture.weights[i]), 
                                    geom = 'line', color = colors[i], size = 1)
  }
  
  #violin plot of copy number values
  cn.violin <- ggplot(data = plot.data, aes(x = factor(assignment, ordered = T), y = cn, fill = factor(assignment, ordered = T))) + 
    geom_jitter(aes(color = factor(assignment, ordered = T)), width = 0.10) + geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), alpha = 0.50, color = 'black') + 
    #geom_label(data = means, aes(x = factor(assignment, ordered = T), y = cn.mean, label = cn.mean))+
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1),
          axis.text.y = element_text(angle = 90), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) +
    scale_fill_brewer(palette = 'Set1') + scale_color_brewer(palette = 'Set1') + ylab('') + xlab('') 
  #violin plot of beta values
  beta.violin <- ggplot(data = plot.data, aes(x = factor(assignment, ordered = T), y = beta, fill = factor(assignment, ordered = T))) +
    geom_jitter(aes(color = factor(assignment, ordered = T)), width = 0.10) + geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), alpha = 0.50, color = 'black')+ ylim(0, NA) +
    #geom_label(data = means, aes(x = factor(assignment, ordered = T), y = beta.mean, label = beta.mean)) +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1),
          axis.text.y = element_text(angle = 90), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) +
    scale_fill_brewer(palette = 'Set1') + scale_color_brewer(palette = 'Set1') + ylab('') + xlab('')
  
  grobs.1 <-  arrangeGrob(u.hist, m.u.scatter, m.hist,
                          layout_matrix = matrix(c(1,NA,2,3), nrow = 2), heights = c(4, 1), 
                          widths = c(1, 3))
  grobs.2 <- arrangeGrob(beta.violin, cn.violin, nrow = 2)
  grid.arrange(grobs.1,  grobs.2, nrow = 1, widths = c(1, 1))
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
  
  list('weights' = w, 'log.likelihood' = llike)
}

information_criterion <- function(model.selection = 'BIC', n.param, log.likelihood, n.data){
  if(model.selection == 'BIC'){
    information.criterion <- n.param * log(n.data) - 2*log.likelihood
  }else if(model.selection == 'AIC'){
    information.criterion <- 2 * n.param - 2*log.likelihood
  }
  
  information.criterion
}

gamma_mle <- function(x, w = NULL){
  if (is.null(w)) { w <- rep(1, length(x)) }

  mean.x <- weighted.mean(x, w, na.rm = T)
  mean.logx <- weighted.mean(log(x), w, na.rm = T)

  s = log(mean.x) - mean.logx
  k = (3 - s + sqrt((s-3)^2 + 24*s)) / (12*s)
  theta = (1/k) * mean.x

  list('shape' = k, 'scale' = theta)
}

##################
fit_mixture <- function(m.u., n.comp, mixture.name = '', maxiter = 50, tol = 1e-3, initialize = 'kmeans', plot.iterations = 'none'){
  # m.u.0 <- m.u.
  # cpg <- 'cg17793621'
  # cpg <- 'cg15523238'
  # cpg <- 'cg22643217'
  
  # m.u. <- cbind(t(m[cpg, ]), t(u[cpg, ]))
  # colnames(m.u.) <- c('cpg.M', 'cpg.U')
  # n.comp = 1
  # maxiter = 50
  # tol = 0.001
  # initialize = 'kmeans'
  # plot.iterations = 'all'
  # mixture.name = cpg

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
    assignments <- assign_max(w)
    
    mixture.cn <- apply(means, 1, sum)
    mixture.beta <- means[ ,'m.mean'] / mixture.cn
    mixture.states <- as.data.frame(cbind('mixture' = rep(mixture.name, n.comp), 'comp' = 1:n.comp, 
                                          'comp.n' = table(assignments), params, 
                                          'mixture.weights' = mixture.weights, means,
                                          'cn.mean' = mixture.cn, 'beta.mean' = mixture.beta))
    if(plot.iterations == 'all'){
      plot_model_per_cpg(m.u., assignments, mixture.states)
    }
    
    for(k in 1:n.comp){
      mle.M <- gammaMLE(x = m.u.[ ,1], w = w[,k])
      # mle.M <- gamma_mle(x = m.u.[ ,1], w = w[,k])
      m.lambda <- 1 / mle.M[['scale']]
      m.alpha <- mle.M[['shape']]
      m.mean <- m.alpha / m.lambda
      
      mle.U <- gammaMLE(x = m.u.[ ,2], w = w[,k])
      # mle.U <- gamma_mle(x = m.u.[ ,2], w = w[,k])
      u.lambda <- 1 / mle.U[['scale']]
      u.alpha <- mle.U[['shape']]
      u.mean <- u.alpha / u.lambda
      
      params[k, ] <- c(m.alpha, m.lambda, u.alpha, u.lambda)
      means[k, ] <- c(m.mean, u.mean)
    }
    
    mm.update <- update_weights_MM(params, mixture.weights, m.u.)
    w <- mm.update[['weights']]
    llike <- mm.update[['log.likelihood']]
    
    delta.means <- max(unlist(abs(means.0 - means) / means.0), na.rm = T)
    #cat(delta.means, '\n')
    if(delta.means != -Inf & delta.means < tol) {break}
    
  }
  
  assignments <- assign_max(w)
  
  mixture.cn <- apply(means, 1, sum)
  mixture.beta <- means[ ,'m.mean'] / mixture.cn
  mixture.states <- bind_cols('mixture' = rep(mixture.name, n.comp), 'comp' = 1:n.comp,
                                        'comp.n' = table(assignments), params,
                                        'mixture.weights' = mixture.weights, means,
                                        'cn.mean' = mixture.cn, 'beta.mean' = mixture.beta)
  if(plot.iterations == 'all' | plot.iterations == 'last'){
    plot_model_per_cpg(m.u., assignments, mixture.states)
  }
  
  # add NAs back to assignment
  # assignments <- c(assignments, assignments.na)[val.names]
  list("weights" = w,
       "assignments" = assignments,
       "model.states" = mixture.states,
       "log.likelihood" = sum(llike))
}

select_mixture <- function(m.u., max.comp, mixture.name = '', model.selection = 'BIC', plot.iterations = 'none'){
  # 1 component model
  n.comp = 1
  model <- fit_mixture(m.u., n.comp, mixture.name, plot.iterations = plot.iterations)
  # each component has 4 parameters to specify the bivariate gamma and 1 to specify the mixture weight
  ic <- information_criterion(model.selection, 5, model$log.likelihood, nrow(m.u.))
  
  # 2 to maxComp components model
  for (n in 2:max.comp) {
    
    model.n <- try(fit_mixture(m.u., n, mixture.name, plot.iterations = plot.iterations), silent = T)
    if (inherits(model.n, "try-error")) { 
      cat(paste0(' unstable for ', n, ', retrying...'))
      try(model.n <- fit_mixture(m.u., n, mixture.name, initialize = 'random', plot.iterations = plot.iterations), silent = T)
      if(inherits(model.n, "try-error")){
        cat(paste0(' mixture failed.'))
        break
      }else{
        cat(paste0(' mixture succeeded.'))
      }
    }

    ic.n <- information_criterion(model.selection, 5 * n, model.n$log.likelihood, nrow(m.u.))
    
    #check if any comps are empty
    assigned.comp <- unique(model.n$assignments)
    assigned.comp <- assigned.comp[!is.na(assigned.comp)]
    
    if (ic.n < ic & length(assigned.comp) == n){
      ic <- ic.n
      model <- model.n
      n.comp = n
    } else{
      break
    }
  }
  cat(paste0(' fit ', n.comp, ' component model\n'))
  
  model
}


##################
clinical_states <- function(cpg.states, cpg.assignments, m.u.){
  n.comp <- nrow(cpg.states)
  
  #check if normal is significantly overrepresented in a given mixture component and assign normal component.
  cpg.assignments.tissue <- table(as.data.frame(
    cbind('comp' = cpg.assignments, 'normal' = samples_normal(rownames(m.u.)))))
  comp.normal = which(cpg.assignments.tissue[ ,2] == max(cpg.assignments.tissue[ ,2]))[1]
  
  normal.stats <- as.data.frame.matrix(cpg.assignments.tissue)
  colnames(normal.stats) <- c('n.tumor', 'n.normal')
  normal.stats$comp.normal = F
  normal.stats[comp.normal, 'comp.normal'] = T
  
  model.cn <- cpg.states$cn.mean
  model.beta <- cpg.states$beta.mean
  
  if(n.comp > 1){
    #cpg.assignments.prop.normal <- cpg.assignments.tissue[ ,2] / sum(cpg.assignments.tissue[ ,2])
    #if(cpg.assignments.chisq$p.value < normal.thresh.p.value & cpg.assignments.prop.normal > normal.thresh.prop)
    cpg.assignments.chisq <- chisq.test(cpg.assignments.tissue)
    normal.stats$normal.p.value <- rep(cpg.assignments.chisq$p.value, nrow(normal.stats))
    
    #test if mean value in component is significantly different than normal component
    cn <- m.u.[ ,'cpg.M'] + m.u.[ ,'cpg.U']
    beta <- m.u.[ ,'cpg.M'] / cn
    
    cn.sig <- as.data.frame(t(sapply(setdiff(1:n.comp, comp.normal), function(comp){
      cn.test <- wilcox.test(x = cn[cpg.assignments == comp], y = cn[cpg.assignments == comp.normal])
      c('comp' = comp, 'cnv.p.value' = cn.test$p.value)
    })))
    
    beta.sig <- as.data.frame(t(sapply(setdiff(1:n.comp, comp.normal), function(comp){
      beta.test <- wilcox.test(x = beta[cpg.assignments == comp], y = beta[cpg.assignments == comp.normal])
      c('comp' = comp, 'dm.p.value' = beta.test$p.value)
    })))
    
    model.cnv <- model.cn / model.cn[comp.normal]
    model.dm <- model.beta - model.beta[comp.normal]
    
  }else{
    normal.stats$normal.p.value <- NA
    beta.sig <- as.data.frame(t(c('comp' = 1, 'dm.p.value' = NA)))
    cn.sig <- as.data.frame(t(c('comp' = 1, 'cnv.p.value' = NA)))
    
    model.cnv <- NA
    model.dm <- NA
  }
  
  cpg.states <- bind_cols(cpg.states, normal.stats, 'cnv' = model.cnv, 'dm' = model.dm)
  cpg.states <- left_join(cpg.states, cn.sig, by = 'comp')
  cpg.states <- left_join(cpg.states, beta.sig, by = 'comp')
  
  cpg.states
}

cpg_mixture <- function(cpg, m, u, max.comp = 25, model.selection = 'BIC', plot.iterations = 'none'){
  # max.comp = 25
  # plot.iterations = 'last'
  # model.selection = 'AIC'
  #cpg <- 'cg00128560'
  #cpg <- 'cg14862827'
  #cpg <- 'cg13052755'
  #cpg <- 'cg14324200'
  #cpg <- 'cg04672450'
  #cpg <- 'cg17071536'
  #cpg <- 'cg14862827'
  
  m.u. <- cbind(cpg.M = unlist(m[cpg, ]),
                cpg.U = unlist(u[cpg, ]))
  cat(paste0(cpg, ' mixture'))
  cpg.mixture <- select_mixture(m.u., max.comp, cpg, model.selection, plot.iterations)
  
  model.states <- clinical_states(cpg.mixture$model.states, cpg.mixture$assignments, m.u.)
  
  out <- list('model.states' = list(model.states), 
            'log.likelihood' = list(cpg.mixture$log.likelihood),
            'weights' = list(cpg.mixture$weights),
            'assignments' = list(cpg.mixture$assignments))
  as_tibble(out)
}

tic()
#plan(multiprocess)
#cpg.mixtures <- furrr::future_map(rownames(m), cpg_mixture, m, u, 25, 'AIC', 'none')
#cpg.mixtures <- furrr::future_map(rownames(m), cpg_mixture, m, u, 25, 'BIC', 'none')
cpg.mixtures <- purrr::map(rownames(m), cpg_mixture, m, u, 25, 'BIC', 'none')
toc()

#save(cpg.mixtures, file =  paste0(project.dir, '/data/mixture_model/per_cpg/model_per_cpg.Rdata'))
saveRDS(cpg.mixtures, file =  paste0(project.dir, '/data/mixture_model/per_cpg/model.rds'))

# ##################
cpg.mixtures <- readRDS(paste0(project.dir, '/data/mixture_model/per_cpg/model.rds'))
cpg.mixtures <- bind_rows(cpg.mixtures)

cpg.states <- cpg.mixtures %>%
  select(model.states, log.likelihood) %>%
  unnest(cols = c(model.states)) %>%
  mutate(u.mean = u.mean / 100000,
         m.mean = m.mean / 100000,
         cn.mean = cn.mean / 100000) %>%
  mutate_all(as.character)
write_tsv(cpg.states, paste0(project.dir, '/data/mixture_model/per_cpg/model_states.tsv'))

assignments <- bind_rows(cpg.mixtures$assignments)
rownames(assignments) <- rownames(m)

# TODO: speed this up. maybe make model states as named list to transfer states to 
# respective assignments instead of using join operation
mixture_values <- function(cpg.i, value){
  assignment.i <- as.data.frame(t(assignments[cpg.i, ,drop = F]))
  colnames(assignment.i) <- 'comp'
  assignment.i <- rownames_to_column(assignment.i, 'sample')

  cpg.model.states <- cpg.states %>%
    filter(mixture == cpg.i) %>%
    select(comp, all_of(value))
  cpg.model.states$comp <- as.integer(as.character(cpg.model.states$comp))

  cpg.value <- assignment.i %>% left_join(cpg.model.states, by = c('comp'))
  cpg.value <- cpg.value %>% column_to_rownames('sample')
  cpg.value <- t(cpg.value[value])

  as_tibble(cpg.value)
}

mixture_matrix <- function(assignments, value){
  val.mm <- map(rownames(assignments), .f = mixture_values, value)
  names(val.mm) <- rownames(assignments)
  val.mm <- bind_rows(val.mm)
  rownames(val.mm) <- rownames(assignments)

  val.mm
}

u.mm <- mixture_matrix(assignments, 'u.mean')
m.mm <- mixture_matrix(assignments, 'm.mean')

assignments <- rownames_to_column(assignments, 'cpg')
write_tsv(assignments, paste0(project.dir, '/data/mixture_model/per_cpg/assignments_mm.tsv'))
u.mm <- rownames_to_column(u.mm, 'cpg')
write_tsv(u.mm, paste0(project.dir, '/data/mixture_model/per_cpg/u_mm.tsv'))
m.mm <- rownames_to_column(m.mm, 'cpg')
write_tsv(m.mm, paste0(project.dir, '/data/mixture_model/per_cpg/m_mm.tsv'))




