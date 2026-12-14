library(RColorBrewer)
library(ggplot2)
library(gridExtra)
library(ggsignif)
library(cowplot)

plot_model_per_cpg <- function(m.u., assignments, model.states, title = ''){
  # m.u. <- cpg.m.u
  # assignments <- cpg.assignments
  # model.states <- cpg.model.states
  # title <- cpg.title
  
  mixture.weights <- model.states$mixture.weights
  params <- as.data.frame(model.states[ ,c('m.alpha', 'm.lambda', 'u.alpha', 'u.lambda')])
  params <- apply(params, 2, as.numeric)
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
  plot.data$M <- plot.data$M * 100000
  plot.data$U <- plot.data$U * 100000
  
  normal.data <- model.states[model.states$comp.normal, c('m.mean', 'u.mean')]
  normal.data <- normal.data * 100000
  colnames(normal.data) <- c('M', 'U')
  
  #scatter plot of M vs U values
  m.u.scatter <- ggplot(data = plot.data, aes(M, U, color = factor(assignment, ordered = T))) + 
    geom_point(alpha = 0.5, size = 2) + scale_color_brewer(palette = 'Set1') +
    geom_point(data = normal.data, aes(M, U), shape = 23, fill = 'white', color = "black", size = 3, stroke = 2) +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1), axis.title = element_blank(),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) +
    scale_y_continuous(limits = c(0, NA), expand = c(0,0)) +
    scale_x_continuous(limits = c(0, NA), expand = c(0,0))

  x.breaks <- ggplot_build(m.u.scatter)$layout$panel_params[[1]]$x$breaks
  y.breaks <- ggplot_build(m.u.scatter)$layout$panel_params[[1]]$y$breaks

  m.u.scatter <- m.u.scatter + 
    # TODO: plot go thru origin and scale axis 
    scale_x_continuous(breaks = x.breaks, labels = x.breaks / 100000, limits = c(0, NA), expand = c(0,0)) +
    scale_y_continuous(breaks = y.breaks, labels = y.breaks / 100000, limits = c(0, NA), expand = c(0,0))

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
  
  normal <- which(model.states$comp.normal)
  all <- 1:nrow(model.states)
  other <- all[all != normal]
  comp.comparisions = as.list(as.data.frame(t(crossing(normal, other))))
  
  #violin plot of copy number values
  cn.violin <- ggplot(data = plot.data, aes(x = factor(assignment, ordered = T), y = cn, fill = factor(assignment, ordered = T))) + 
    geom_jitter(aes(color = factor(assignment, ordered = T)), width = 0.10) + geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), alpha = 0.50, color = 'black') +
    geom_signif(comparisons = comp.comparisions, map_signif_level=TRUE, test = 'wilcox.test', step_increase = 0.10) +
    #geom_label(data = means, aes(x = factor(assignment, ordered = T), y = cn.mean, label = cn.mean))+
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1),
          axis.text.y = element_text(angle = 90), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) +
    scale_fill_brewer(palette = 'Set1') + scale_color_brewer(palette = 'Set1') + ylab('CN') + xlab('') + ylim(NA, 1.10 * max(plot.data$cn))

  
  #violin plot of beta values
  beta.violin <- ggplot(data = plot.data, aes(x = factor(assignment, ordered = T), y = beta, fill = factor(assignment, ordered = T))) +
    geom_jitter(aes(color = factor(assignment, ordered = T)), width = 0.10) + geom_violin(draw_quantiles = c(0.25, 0.5, 0.75), alpha = 0.50, color = 'black')+ ylim(0, NA) +
    geom_signif(comparisons = comp.comparisions, map_signif_level=TRUE, test = 'wilcox.test', step_increase = 0.10) +
    #geom_label(data = means, aes(x = factor(assignment, ordered = T), y = beta.mean, label = beta.mean)) +
    theme(panel.background = element_rect(fill = 'white', color = 'white'), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.border= element_blank(),
          axis.line.x.bottom = element_line(colour = 'black', size = .75, linetype = 1), axis.line.y.left = element_line(colour = 'black', size = .75, linetype = 1),
          axis.text.y = element_text(angle = 90), panel.grid.major.y = element_line(color = 'dark grey', size = 0.25, linetype = 2),
          legend.position = 'none', plot.caption=element_text(hjust = 0, family = 'sans', face = 'bold', size = 10)) +
    scale_fill_brewer(palette = 'Set1') + scale_color_brewer(palette = 'Set1') + ylab('Beta') + xlab('') + ylim(NA, 1.10 * max(plot.data$beta))
  
  p1 <- plot_grid(u.hist, m.u.scatter, NULL, m.hist, nrow = 2, ncol = 2, align = 'hv', rel_heights = c(2, 1), rel_widths = c(1, 2))
  p2 <- plot_grid(beta.violin, cn.violin, nrow = 2)
  plots <- plot_grid(p1, p2, rel_widths = c(1, 1), nrow = 1)
  plot.title <- ggdraw() + 
    draw_label(title, fontface = 'bold', x = 0, hjust = 0) +
    theme(plot.margin = margin(0, 0, 0, 7))
  plot_grid(
    plot.title, plots,
    ncol = 1,
    rel_heights = c(0.1, 1)
  )    
}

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
