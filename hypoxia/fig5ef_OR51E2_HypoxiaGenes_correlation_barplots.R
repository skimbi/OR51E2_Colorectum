setwd('~/plc/single-cell/merged/Processing')
library(dplyr)
library(stringr)
library(tibble)
library(ggplot2)
library(qs)
library(glue)
library(Seurat)
library(devEMF)
library(edgeR)

### Loading seurat object
## Seurat object with all kinds of cells
all.sr <- qread('allPublic_all_afterProcessing_simply_annotated.qs')
mes.sr <- qread('allPublic_mes_afterRPCA_afterRemovingDoublet_fully_annotated.qs')
table(all.sr$celltype.simple)
table(all.sr$sample.id)

all.sr@meta.data[all.sr@meta.data=='Tumor'] <- 'Cancer'
all.sr$isNormal <- '.'
all.sr@meta.data[all.sr@meta.data$condition=='Normal', 'isNormal'] <- 'Normal'
all.sr@meta.data[all.sr@meta.data$condition%in%c('Polyp','Cancer'), 'isNormal'] <- 'Polyp/Cancer'
all.sr$isNormal <- factor(all.sr$isNormal, levels=c('Normal','Polyp/Cancer'))

mes.sr@meta.data[mes.sr@meta.data=='Tumor'] <- 'Cancer'
mes.sr$isNormal <- '.'
mes.sr@meta.data[mes.sr@meta.data$condition=='Normal', 'isNormal'] <- 'Normal'
mes.sr@meta.data[mes.sr@meta.data$condition%in%c('Polyp','Cancer'), 'isNormal'] <- 'Polyp/Cancer'
mes.sr$isNormal <- factor(mes.sr$isNormal, levels=c('Normal','Polyp/Cancer'))

## Transfer of mesenchymal detail cell types
all(rownames(mes.sr@meta.data)%in%rownames(all.sr@meta.data))   # TRUE
all.sr$celltype.detailed <- all.sr$celltype.simple
all.sr$celltype.detailed <- as.character(all.sr$celltype.detailed)
mes.sr$celltype.detailed <- as.character(mes.sr$celltype.detailed)
all.sr@meta.data[colnames(mes.sr), 'celltype.detailed'] <- mes.sr@meta.data$celltype.detailed
all.sr$celltype.coi <- all.sr$celltype.detailed
all.sr@meta.data[all.sr@meta.data$celltype.detailed%in%c('Smooth muscle cell', 'Contractile pericyte', 'Myofibroblast (RSPO2+)'),'celltype.coi'] <- 'COI'
all.sr@meta.data[all.sr@meta.data$celltype.simple=='Mesenchymal' & !(all.sr@meta.data$celltype.detailed%in%c('Smooth muscle cell', 'Contractile pericyte', 'Myofibroblast (RSPO2+)')),'celltype.coi'] <- 'Non-COI'

mes.sr$celltype.detailed <- as.factor(mes.sr$celltype.detailed)
all.sr$celltype.detailed <- as.factor(all.sr$celltype.detailed)
all.sr$celltype.coi <- as.factor(all.sr$celltype.coi)
table(all.sr$celltype.detailed)
table(all.sr$celltype.coi)

## Subset with OR51E2 expression in mesenchymal cells
coi.sr <- subset(all.sr, subset=celltype.coi=='COI')
coi.sr <- subset(coi.sr, subset=sample.id%in%names(which(table(as.character(coi.sr$sample.id))>=15)))  # 4906 cells
coi.sample <- unique(coi.sr$sample.id)
all.coi <- subset(all.sr, subset=sample.id%in%coi.sample)

coi.or <- subset(coi.sr, subset=OR51E2>0)
or.sample <- unique(coi.or$sample.id)
all.or <- subset(all.coi, subset=sample.id%in%or.sample)

normal <- unique(all.coi@meta.data[all.coi@meta.data$isNormal=='Normal','sample.id'])
tumor <- unique(all.coi@meta.data[all.coi@meta.data$isNormal=='Polyp/Cancer','sample.id'])
tissue.types <- c(rep('normal',length(normal)), rep('tumor',length(tumor)))
names(tissue.types) <- c(normal, tumor)


### Pseudobulk samples
## Gene lists
setwd('~/plc/single-cell/network')

cont.genes <- c('ACTN4','ACTN1','KRAS','MYH11','MYLK','PIP5K1B','ARHGEF7','WASL','PPP1R12C','MRVI1','FLNC','PLEC','SPTAN1','TPM1','LMOD1')

hif.Epithelial.genes <- c('TNF','TFF3','MUC3A','ABCB1','ENTPD1','NT5E','CD55','NTN1','ADORA2B','CAV1','CLDN1','CXCR4','STEAP4','CXCL1')
hif.Immune.genes <- c('ITGB2','IL22','CXCL2','CCL20','TREM1','TLR4','IL10','CCR9','ALDH1A2','CXCL8','TNF','FOXP3','ALDOA','PGK1','PKM','KCNK5')

## Pseudobulk object
makePseudo <- function(srob, group.by) {
  pseudo.raw <- AggregateExpression(srob, assays='RNA', return.seurat=F, group.by=group.by)$RNA %>% as.matrix()
  y <- DGEList(counts=pseudo.raw)
  y <- calcNormFactors(y, method='TMM')
  cpm.tmm <- edgeR::cpm(y, normalized.lib.sizes=TRUE, log=FALSE)
  pseudo.tmm <- as.data.frame(log2(cpm.tmm + 1))
  return(pseudo.tmm)
}


## Functions
eachGene <- function(ref, gene, ct) {
  samples <- sample.ct[sample.ct$celltype==ct,'sample']
  id.1 <- str_split(samples, '_', simplify=T)[,1]
  id.2 <- str_split(samples, '_', simplify=T)[,2]
  samples.2 <- paste0(id.2,':',id.1)
  if (ref=='or51e2') {
    temp <- data.frame(ref=as.numeric(pseudo.goi['OR51E2',paste0(samples,'_COI')]),
                       goi=as.numeric(pseudo.goi[gene,paste0(samples,'_',ct)]), study=id.2, row.names=samples)
    temp$donor <- sample.donor[id.1,'Individual_ID']
    temp$type <- tissue.types[samples.2]
  }
  if (ref=='cont') {
    temp <- data.frame(ref=as.numeric(pseudo.goi['Contraction_genes',paste0(samples,'_COI')]),
                       goi=as.numeric(pseudo.goi[gene,paste0(samples,'_',ct)]), study=id.2, row.names=samples)
    temp$donor <- sample.donor[id.1,'Individual_ID']
    temp$type <- tissue.types[samples.2]
  }
  assign(glue('{gene}.{ct}'), temp, globalenv())
}

getBeta <- function(gene, ct) {
  temp <- get(glue('{gene}.{ct}'))
  overlap.donor <- length(temp$donor)>length(unique(temp$donor))
  multi.type <- length(unique(temp$type))>1
  if (sum(temp$goi)==0) {
    coef <- NA
    pval <- NA
    low.CI <- NA
    high.CI <- NA
  } else if (!overlap.donor & !multi.type) {
    fit <- lm(data=temp, formula=goi ~ ref)
    coef <- summary(fit)$coefficients[2, 'Estimate']
    pval <- summary(fit)$coefficients[2, 'Pr(>|t|)']
    se <- summary(fit)$coefficients[2, 'Std. Error']
    df <- if (inherits(fit, 'lm')) df.residual(fit) else summary(fit)$coefficients[2, 'df']
    low.CI <- coef - qt(0.975, df) * se
    high.CI <- coef + qt(0.975, df) * se
    print(glue('# samples: {nrow(temp)} / # donors: {length(unique(temp$donor))}'))
  } else if (!overlap.donor & multi.type) {
    fit <- lm(data=temp, formula=goi ~ ref + type)
    coef <- summary(fit)$coefficients[2, 'Estimate']
    pval <- summary(fit)$coefficients[2, 'Pr(>|t|)']
    se <- summary(fit)$coefficients[2, 'Std. Error']
    df <- if (inherits(fit, 'lm')) df.residual(fit) else summary(fit)$coefficients[2, 'df']
    low.CI <- coef - qt(0.975, df) * se
    high.CI <- coef + qt(0.975, df) * se
    print(glue('# samples: {nrow(temp)} / # donors: {length(unique(temp$donor))}'))
  } else if (overlap.donor & !multi.type) {
    fit <- lmer(data=temp, formula=goi ~ ref + (1 | donor))
    coef <- summary(fit)$coefficients[2, 'Estimate']
    pval <- summary(fit)$coefficients[2, 'Pr(>|t|)']
    se <- summary(fit)$coefficients[2, 'Std. Error']
    df <- if (inherits(fit, 'lm')) df.residual(fit) else summary(fit)$coefficients[2, 'df']
    low.CI <- coef - qt(0.975, df) * se
    high.CI <- coef + qt(0.975, df) * se
    print(glue('# samples: {nrow(temp)} / # donors: {length(unique(temp$donor))}'))
  } else if (overlap.donor & multi.type) {
    fit <- lmer(data=temp, formula=goi ~ ref + type +(1 | donor))
    coef <- summary(fit)$coefficients[2, 'Estimate']
    pval <- summary(fit)$coefficients[2, 'Pr(>|t|)']
    se <- summary(fit)$coefficients[2, 'Std. Error']
    df <- if (inherits(fit, 'lm')) df.residual(fit) else summary(fit)$coefficients[2, 'df']
    low.CI <- coef - qt(0.975, df) * se
    high.CI <- coef + qt(0.975, df) * se
    print(glue('# samples: {nrow(temp)} / # donors: {length(unique(temp$donor))}'))
  }
  
  if (is.na(coef)) {
    partial.r <- NA
  } else {
    t.value <- coef / se
    partial.r <- t.value / sqrt(t.value^2 + df)
  }
  
  return(c(coef, pval, low.CI, high.CI, partial.r))
}

getCor <- function(ct) {
  genes <- get(glue('hif.{ct}.genes'))
  temp <- data.frame(coef=rep('.',length(genes)), P=rep('.',length(genes)), row.names=genes)
  for (gene in genes) {
    stat <- getBeta(gene, ct)
    temp[gene,'coef'] <- stat[1]
    temp[gene,'P'] <- stat[2]
    temp[gene,'low.CI'] <- stat[3]
    temp[gene,'high.CI'] <- stat[4]
    temp[gene,'partial.r'] <- stat[5]
  }
  temp$coef <- as.numeric(temp$coef)
  temp$P <- as.numeric(temp$P)
  temp$partial.r <- as.numeric(temp$partial.r)
  temp$BH <- p.adjust(temp$P, method='BH')
  
  cut <- 0.05
  temp$isSignif.P <- ifelse(temp$P<cut, glue('P < {cut}'), glue('P >= {cut}'))
  temp$isSignif.P <- factor(temp$isSignif.P, levels=c(glue('P < {cut}'), glue('P >= {cut}')))
  temp$isSignif.BH <- ifelse(temp$BH<cut, glue('P < {cut}'), glue('P >= {cut}'))
  temp$isSignif.BH <- factor(temp$isSignif.BH, levels=c(glue('P < {cut}'), glue('P >= {cut}')))
  temp <- temp %>% rownames_to_column('gene')
  
  return(temp)
}

assoc.test <- function(LODO, ref, samples.OR51E2, celltype) {
  if (samples.OR51E2==TRUE) {
    all.coi <- all.or
  }
  if (LODO=='None') {pseudo.coi <- makePseudo(all.coi, group.by=c('sample.id','celltype.coi'))} else {
    test.coi <- subset(all.coi, subset=study!=LODO)
    pseudo.coi <- makePseudo(test.coi, group.by=c('sample.id','celltype.coi'))
  }
  pseudo.sr <- pseudo.coi
  
  pseudo.goi <- pseudo.sr[c('OR51E2',cont.genes,hif.Epithelial.genes,hif.Immune.genes),]
  pseudo.cont <- apply(pseudo.sr[c(cont.genes),],2,mean) %>% t() %>% as.data.frame()
  rownames(pseudo.cont) <- 'Contraction_genes'
  pseudo.goi <<- rbind(pseudo.goi, pseudo.cont)
  
  ## Processing dataframe
  sample.ct <- as.data.frame(str_split(colnames(pseudo.goi), '_', simplify=T))
  sample.ct <<- data.frame(sample=paste0(sample.ct$V1,'_',sample.ct$V2), celltype=sample.ct$V3)
  sample.donor <<- read.csv('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/single-cell_sample_donor_match.csv', header=T) %>% column_to_rownames('Sample_ID')
  
  hif.celltype.genes <- get(glue('hif.{celltype}.genes'))
  for (hif.gene in hif.celltype.genes) {
    eachGene(ref, hif.gene, celltype)
  }
  
  assoc.df <- getCor(celltype)
  assoc.df$LODO <- ifelse(LODO=='None', 'Whole_dataset', glue('Without_{LODO}'))
  assoc.df$LODO <- ifelse(samples.OR51E2==T, paste0(assoc.df$LODO,'_OR'), paste0(assoc.df$LODO,'_All'))
  assoc.df$sample.pool <- ifelse(samples.OR51E2==T, 'OR', 'All')
  return(assoc.df)
}


assoc.plot <- function(assoc.df) {
  corplot <- ggplot(assoc.df, aes(x=coef, y=reorder(gene, coef), fill=isSignif.P)) +
    theme_bw() +
    geom_bar(stat='identity') +
    #geom_errorbar(aes(xmin=low.CI, xmax=high.CI), orientation='y', width=0.3, linewidth=0.4) +
    scale_fill_manual(values=c('P < 0.05'='#fb736d', 'P >= 0.05'='grey40')) +
    theme(axis.title.y=element_blank()) +
    xlab('Regression coefficient') +
    theme(text=element_text(size=9))
}

## Testing Associations
# All samples in contractile mesenchymal cells
assoc.epi.whole <- assoc.test('None', 'or51e2', T, 'Epithelial')
plot.epi.whole <- assoc.plot(assoc.epi.whole)

assoc.immune.whole <- assoc.test('None', 'or51e2', T, 'Immune')
plot.immune.whole <- assoc.plot(assoc.immune.whole)

assoc.epi.GutCellAtlas <- assoc.test('GutCellAtlas', 'or51e2', T, 'Epithelial')
plot.epi.GutCellAtlas <- assoc.plot(assoc.epi.GutCellAtlas)

assoc.immune.GutCellAtlas <- assoc.test('GutCellAtlas', 'or51e2', T, 'Immune')
plot.immune.GutCellAtlas <- assoc.plot(assoc.immune.GutCellAtlas)

assoc.epi.GSE132465 <- assoc.test('GSE132465', 'or51e2', T, 'Epithelial')
plot.epi.GSE132465 <- assoc.plot(assoc.epi.GSE132465)

assoc.immune.GSE132465 <- assoc.test('GSE132465', 'or51e2', T, 'Immune')
plot.immune.GSE132465 <- assoc.plot(assoc.immune.GSE132465)

assoc.epi.GSE201348 <- assoc.test('GSE201348', 'or51e2', T, 'Epithelial')
plot.epi.GSE201348 <- assoc.plot(assoc.epi.GSE201348)

assoc.immune.GSE201348 <- assoc.test('GSE201348', 'or51e2', T, 'Immune')
plot.immune.GSE201348 <- assoc.plot(assoc.immune.GSE201348)


assoc.epi.whole.all <- assoc.test('None', 'or51e2', F, 'Epithelial')
plot.epi.whole.all <- assoc.plot(assoc.epi.whole)

assoc.immune.whole.all <- assoc.test('None', 'or51e2', F, 'Immune')
plot.immune.whole.all <- assoc.plot(assoc.immune.whole)

assoc.epi.GutCellAtlas.all <- assoc.test('GutCellAtlas', 'or51e2', F, 'Epithelial')
plot.epi.GutCellAtlas.all <- assoc.plot(assoc.epi.GutCellAtlas)

assoc.immune.GutCellAtlas.all <- assoc.test('GutCellAtlas', 'or51e2', F, 'Immune')
plot.immune.GutCellAtlas.all <- assoc.plot(assoc.immune.GutCellAtlas)

assoc.epi.GSE132465.all <- assoc.test('GSE132465', 'or51e2', F, 'Epithelial')
plot.epi.GSE132465.all <- assoc.plot(assoc.epi.GSE132465)

assoc.immune.GSE132465.all <- assoc.test('GSE132465', 'or51e2', F, 'Immune')
plot.immune.GSE132465.all <- assoc.plot(assoc.immune.GSE132465)

assoc.epi.GSE201348.all <- assoc.test('GSE201348', 'or51e2', F, 'Epithelial')
plot.epi.GSE201348.all <- assoc.plot(assoc.epi.GSE201348)

assoc.immune.GSE201348.all <- assoc.test('GSE201348', 'or51e2', F, 'Immune')
plot.immune.GSE201348.all <- assoc.plot(assoc.immune.GSE201348)



assoc.epi.merged <- rbind(assoc.epi.whole, assoc.epi.GutCellAtlas, assoc.epi.GSE132465, assoc.epi.GSE201348,
                          assoc.epi.whole.all, assoc.epi.GutCellAtlas.all, assoc.epi.GSE132465.all, assoc.epi.GSE201348.all)
assoc.epi.merged$gene <- factor(assoc.epi.merged$gene, levels=dplyr::arrange(assoc.epi.whole, coef)$gene)
assoc.immune.merged <- rbind(assoc.immune.whole, assoc.immune.GutCellAtlas, assoc.immune.GSE132465, assoc.immune.GSE201348,
                             assoc.immune.whole.all, assoc.immune.GutCellAtlas.all, assoc.immune.GSE132465.all, assoc.immune.GSE201348.all)
assoc.immune.merged$gene <- factor(assoc.immune.merged$gene, levels=dplyr::arrange(assoc.immune.whole, coef)$gene)

plot.epi.merged <- ggplot(assoc.epi.merged, aes(x=coef, y=gene, color=LODO)) +
  theme_bw(base_size=16) +
  geom_vline(xintercept=0, color='grey60') +
  geom_point(stat='identity') +
  #scale_fill_manual(values=c('P < 0.05'='#fb736d', 'P >= 0.05'='grey40')) +
  theme(axis.title.y=element_blank()) +
  xlab('Regression coefficient') +
  theme(text=element_text(size=9))

plot.immune.merged <- ggplot(assoc.immune.merged, aes(x=coef, y=gene, color=LODO)) +
  theme_bw(base_size=16) +
  geom_vline(xintercept=0, color='grey60') +
  geom_point(stat='identity') +
  #scale_fill_manual(values=c('P < 0.05'='#fb736d', 'P >= 0.05'='grey40')) +
  theme(axis.title.y=element_blank()) +
  xlab('Regression coefficient') +
  theme(text=element_text(size=9))



library(devEMF)
### Saving plots
## Main figures
emf('~/plc/Revision_figures/figures/Fig5/fig5e_OR51E2_Hypoxia_genes_Epithelial_barplot.emf', width=90, height=80, units='mm', coordDPI=500, emfPlus=FALSE)
plot.epi.whole
dev.off()

emf('~/plc/Revision_figures/figures/Fig5/fig5f_OR51E2_Hypoxia_genes_Immune_barplot.emf', width=90, height=80, units='mm', coordDPI=500, emfPlus=FALSE)
plot.immune.whole
dev.off()

## LODO figures
emf('~/plc/Revision_figures/figures/Suppl_fig5/suppl_fig5d_LODO_OR51E2_Hypoxia_genes_Epithelial_barplot.emf', width=110, height=80, units='mm', coordDPI=500, emfPlus=FALSE)
plot.epi.merged
dev.off()

emf('~/plc/Revision_figures/figures/Suppl_fig5/suppl_fig5e_LODO_OR51E2_Hypoxia_genes_Immune_barplot.emf', width=110, height=80, units='mm', coordDPI=500, emfPlus=FALSE)
plot.immune.merged
dev.off()
