library(tidyverse)

project.dir <- '/Volumes/E2/dna_meth_beadchip'


################################
rnaseq <- readRDS(file = file.path(project.dir, 'data/rnaseq/BRCA/rnaseq.rds'))
rnaseq <- as.matrix(rnaseq)


################################
u <- read_tsv(file = paste0(project.dir, '/data/met_lvl_3/BRCA/27K/u.tsv'))
u <- column_to_rownames(u, 'cpg')
u <- as.matrix(u)
m <- read_tsv(file = paste0(project.dir, '/data/met_lvl_3/BRCA/27K/m.tsv'))
m <- column_to_rownames(m, 'cpg')
m <- as.matrix(m)

cn <- m + u
beta <- m / cn


################################
annots <- read_tsv(paste0(project.dir, '/infinium_annotations/transcript/primary_splicoform_27k.tsv'))



################################
cn.beta.models <- tribble(~ regression, ~ formula,
                          'rnaseq ~ cn', 'y ~ x1',
                          'rnaseq ~ beta', 'y ~ x2',
                          'rnaseq ~ cn:beta', 'y ~ x1:x2',
                          'rnaseq ~ cn + beta', 'y ~ x1 + x2',
                          'rnaseq ~ cn + cn:beta', 'y ~ x1 + x1:x2',
                          'rnaseq ~ beta + cn:beta', 'y ~ x2 + x2:x1',
                          'rnaseq ~ cn + beta + cn:beta', 'y ~ x1 + x2 + x1:x2')

test <- annots %>% 
  crossing(cn.beta.models)

regression <- function(cpg, gene, formula, x1, x2, y){
  model.data = as.data.frame(cbind(
    'x1' = x1[cpg, ],
    'x2' = x2[cpg, ],
    'y' = y[gene, ]
    ))
  # cpg <- rownames(cn)[1]
  # gene <- rownames(rnaseq)[1]
  # 
  # model.data = as.data.frame(cbind(
  #   'x1' = cn[cpg, ],
  #   'x2' = beta[cpg, ],
  #   'y' = rnaseq[gene, ]
  # ))
  
  model <- lm(formula = formula, data = model.data)
  model
}

test.2 <- pwalk(list(test[1:14, 'probeID'], 
                    test[1:14, 'gene'],
                    test[1:14, 'formula']), .f = regression, cn, beta, rnaseq)



test.2 <- test[1:14, ] %>%
  dplyr::transmute('lm' = pmap(list(probeID, gene, formula), regression, cn, beta, rnaseq))
  # dplyr::mutate('lm' = regression(probeID, gene, formula))
  # dplyr::mutate('lm' = purrr::pmap(.l = list(probeID, gene, formula), .f = regression, rnaseq, cn, beta))



################################
colnames(cn) <- str_sub(colnames(cn), 1, 16)
colnames(beta) <- str_sub(colnames(beta), 1, 16)
colnames(u) <- str_sub(colnames(u), 1, 16)
colnames(m) <- str_sub(colnames(m), 1, 16)
colnames(rnaseq) <- str_sub(colnames(rnaseq), 1, 16)

common.samples <- intersect(colnames(cn), colnames(rnaseq))
rnaseq <- rnaseq[ ,common.samples]
informative.genes <- apply(rnaseq != 0, 1, sum) > ( 0.5 * ncol(rnaseq) )
rnaseq <- rnaseq[informative.genes, ]

annots <- annots %>% filter(probeID %in% rownames(cn), gene %in% rownames(rnaseq))
common.genes <- unique(annots$gene)
common.cpgs <- unique(annots$probeID)

rnaseq <- rnaseq[common.genes, ]
u <- u[common.cpgs, common.samples] 
m <- m[common.cpgs, common.samples]
cn <- cn[common.cpgs, common.samples]
beta <- beta[common.cpgs, common.samples]


################################
get_regression <- function(annot, model.data, var.names){

  format_regression_out <- function(regression, name){
    regression.stats <- summary(regression)
    n.coefs <- nrow(regression.stats$coefficients)
    residual.ss <- anova(regression)['Residuals', 'Sum Sq']
    
    out <- cbind(regression.stats$coefficients, 
                 confint(regression, level = 0.9),
                 'r_squared' = rep(regression.stats$r.squared, n.coefs),
                 'residual_ss' = residual.ss,
                 'regression' = rep(name, n.coefs))
    out <- cbind(out, 'comp' = rownames(out))
    rownames(out) <- NULL
    
    out <- out[ ,c('regression', 'r_squared', 'residual_ss', 'comp', 'Estimate', '5 %', '95 %', 'Pr(>|t|)')]
    colnames(out) <- c('regression', 'r_squared', 'residual_ss', 'comp', 'estimate', 'fifth', 'ninty-fifth', 'p_value')
    
    out
  }
  
  cpg <- annot[['probeID']]
  gene <- annot[['gene']]

  data <- as.data.frame(cbind('x1' = model.data[['x1']][cpg, ],
                              'x2' = model.data[['x2']][cpg, ],
                              'y' = model.data[['y']][gene, ]))
  
    
  x1.y.regression <- lm(y ~ x1, data = data)
  x1.y.out <- format_regression_out(x1.y.regression, paste(var.names['y'], '~', var.names['x1']))
  
  x2.y.regression <- lm(y ~ x2, data = data)
  x2.y.out <- format_regression_out(x2.y.regression, paste(var.names['y'], '~', var.names['x2']))
  
  x1.interaction.regression <- lm(y ~ x1 + x1:x2, data = data)
  x1.interaction.out <- format_regression_out(x1.interaction.regression,
                                              paste0(var.names['y'], ' ~ ', var.names['x1'], ' + ', var.names['x1'], ':', var.names['x2']))

  x2.interaction.regression <- lm(y ~ x2 + x1:x2, data = data)
  x2.interaction.out <- format_regression_out(x2.interaction.regression,
                                              paste0(var.names['y'], ' ~ ', var.names['x2'], ' + ', var.names['x1'], ':', var.names['x2']))
  
  interaction.regression <- lm(y ~ x1:x2, data = data)
  interaction.out <- format_regression_out(interaction.regression, paste0(var.names['y'], ' ~ ', var.names['x1'], ':', var.names['x2']))
  
  x1.x2.y.regression <- lm(y ~ x1 + x2, data = data)
  x1.x2.y.out <- format_regression_out(x1.x2.y.regression, paste(var.names['y'], '~', var.names['x1'], '+', var.names['x2']))
  
  x1.x2.interaction.y.regression <- lm(y ~ x1 + x2 + x1:x2, data = data)
  x1.x2.interaction.y.out <- format_regression_out(x1.x2.interaction.y.regression, 
                                               paste0(var.names['y'], ' ~ ', var.names['x1'], ' + ', var.names['x2'], ' + ', var.names['x1'], ':', var.names['x2']))
  
  out <- rbind(x1.y.out, x2.y.out, interaction.out,
               x1.x2.y.out, x1.interaction.out, x2.interaction.out,
               x1.x2.interaction.y.out)
  out[,'comp'] <- gsub('x1', var.names['x1'], out[,'comp'])
  out[,'comp'] <- gsub('x2', var.names['x2'], out[,'comp'])
  out[,'comp'] <- gsub('y', var.names['y'], out[,'comp'])
  
  list(as_tibble(out))
}

cn.beta.regressions <- annots
cn.beta.regressions$regressions <- apply(cn.beta.regressions, 1, get_regression, 
                                         model.data = list('x1' = cn, 'x2' = beta, 'y' = rnaseq),
                                         var.names = list('x1' = 'cn', 'x2' = 'beta', 'y' = 'rnaseq'))
cn.beta.temp <- cn.beta.regressions %>% unnest(regressions)
cn.beta.regressions <- cn.beta.temp; rm(cn.beta.temp)
save(cn.beta.regressions, file = paste0(project.dir, '/data/regressions/BRCA/27K/cn_beta_regressions.Rdata'))
write_tsv(cn.beta.regressions, paste0(project.dir, '/data/regressions/BRCA/27K/cn_beta_regressions.tsv'))


m.u.regressions <- annots
m.u.regressions$regressions <- apply(m.u.regressions, 1, get_regression, 
                                         model.data = list('x1' = m, 'x2' = u, 'y' = rnaseq),
                                         var.names = list('x1' = 'm', 'x2' = 'u', 'y' = 'rnaseq'))
m.u.temp <- m.u.regressions %>% unnest(regressions)
m.u.regressions <- m.u.temp; rm(m.u.temp)
save(m.u.regressions, file = paste0(project.dir, '/data/regressions/BRCA/27K/m_u_regressions.Rdata'))

write_tsv(m.u.regressions, paste0(project.dir, '/data/regressions/BRCA/27K/m_u_regressions.tsv'))

################################
format_partial_r_squared <- function(regressions, var.names){
  # regressions <- cn.beta.regressions
  # var.names = list('x1' = 'cn', 'x2' = 'beta', 'y' = 'rnaseq')
  
  get_partial_r_squared <- function(cpg.transcript, full.regression, conjugate.regression){
    cpg.transcript.full <- cpg.transcript[cpg.transcript$regression == full.regression, ]
    full.residual <- cpg.transcript.full$'residual_ss'
    
    cpg.transcript <- cpg.transcript %>% column_to_rownames('regression')
    partial.r_squared <- (cpg.transcript[conjugate.regression, 'residual_ss'] - full.residual) /
      cpg.transcript[conjugate.regression, 'residual_ss']
    
    cpg.transcript <- cpg.transcript[names(conjugate.regression), ]
    cpg.transcript$'partial.r_squared' <- partial.r_squared
    cpg.transcript <- cpg.transcript %>% rownames_to_column('regression')
    
    cpg.transcript
  }
  
  rank_r_squared <- function(regressions, reg.name, partial = F){
    if(!partial){
      reg <- regressions %>% 
        group_by(cpg.transcript) %>%
        filter(regression == reg.name) %>%
        summarise('r_squared' = first(r_squared)) %>%
        select(cpg.transcript, r_squared)
      reg <- reg[order(reg$r_squared, decreasing = T), ]
    }else{
      reg <- regressions %>% 
        group_by(cpg.transcript) %>%
        filter(regression == reg.name) %>%
        summarise('partial.r_squared' = first(partial.r_squared)) %>%
        select(cpg.transcript, partial.r_squared)
      reg <- reg[order(reg$partial.r_squared, decreasing = T), ]
    }
    
    reg.rank <- 1:nrow(reg)
    names(reg.rank) <- reg$cpg.transcript
    reg.rank
  }
  
  #compose strings for regressions
  full.regression <- 
    paste0(var.names['y'], ' ~ ', var.names['x1'], ' + ', var.names['x2'], ' + ', var.names['x1'], ':', var.names['x2'])
  conjugate.regression <- 
    c(paste0(var.names['y'], ' ~ ', var.names['x2'], ' + ', var.names['x1'], ':', var.names['x2']),
      paste0(var.names['y'], ' ~ ', var.names['x1'], ' + ', var.names['x1'], ':', var.names['x2']),
      paste(var.names['y'], '~', var.names['x1'], '+', var.names['x2']))
  names(conjugate.regression) <- 
    c(paste(var.names['y'], '~', var.names['x1']),
      paste(var.names['y'], '~', var.names['x2']),
      paste0(var.names['y'], ' ~ ', var.names['x1'], ':', var.names['x2']))
  
  regressions <- regressions %>% filter(comp != '(Intercept)')
  regressions$cpg.transcript <- paste0(regressions$probeID, '-', regressions$transcript)
  
  r_squareds <- regressions %>%
    group_by(cpg.transcript, regression) %>%
    summarise('r_squared' = first(r_squared), 'residual_ss' = first(residual_ss)) %>%
    select(cpg.transcript, regression, r_squared, residual_ss)
  r_squareds.list <- r_squareds %>% 
    group_by(cpg.transcript) %>% 
    group_split()
  r_squareds.list <- lapply(r_squareds.list, get_partial_r_squared, full.regression, conjugate.regression)
  r_squareds <- bind_rows(r_squareds.list)
  
  r_squareds$full.r_squared.rank <- rank_r_squared(regressions, full.regression)[r_squareds$cpg.transcript]
  
  r_squareds
}

m.u.regressions <- read_tsv(paste0(project.dir, '/data/regressions/BRCA/27K/m_u_regressions.tsv'))
m.u.r_squareds <- format_partial_r_squared(regressions = m.u.regressions, 
                                           var.names = list('x1' = 'm', 'x2' = 'u', 'y' = 'rnaseq'))
write_tsv(m.u.r_squareds, paste0(project.dir, '/data/regressions/BRCA/27K/m_u_r_squareds.tsv'))
m.u.r_squareds$regression <- factor(m.u.r_squareds$regression,
                                        levels = c('rnaseq ~ m', 'rnaseq ~ u', 'rnaseq ~ m:u'),
                                        ordered = T)
m.u.r_squareds %>% ggplot(aes(x = full.r_squared.rank, y = r_squared, fill = regression)) + 
  geom_bar(position="stack", stat="identity")
m.u.r_squareds %>% ggplot(aes(x = full.r_squared.rank, y = partial.r_squared, fill = regression)) + 
  geom_bar(position="stack", stat="identity")


cn.beta.regressions <- read_tsv(paste0(project.dir, '/data/regressions/BRCA/27K/cn_beta_regressions.tsv'))
cn.beta.r_squareds <- format_partial_r_squared(regressions = cn.beta.regressions, 
                                           var.names = list('x1' = 'cn', 'x2' = 'beta', 'y' = 'rnaseq'))
write_tsv(cn.beta.r_squareds, paste0(project.dir, '/data/regressions/BRCA/27K/cn_beta_r_squareds.tsv'))
cn.beta.r_squareds$regression <- factor(cn.beta.r_squareds$regression,
                                        levels = c('rnaseq ~ cn', 'rnaseq ~ beta', 'rnaseq ~ cn:beta'),
                                        ordered = T)

cn.beta.r_squareds %>% ggplot(aes(x = full.r_squared.rank, y = r_squared, fill = regression)) + 
  geom_bar(position="stack", stat="identity")
cn.beta.r_squareds %>% ggplot(aes(x = full.r_squared.rank, y = partial.r_squared, fill = regression)) + 
  geom_bar(position="stack", stat="identity")