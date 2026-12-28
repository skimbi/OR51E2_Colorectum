setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Processing')
library(Seurat)
library(dplyr)
library(stringr)
library(tibble)
library(qs)
library(ggplot2)
library(patchwork)
library(glue)
library(devEMF)
library(lmerTest)


### Loading a seurat object
mes <- qread('allPublic_mes_afterRPCA_afterRemovingDoublet_fully_annotated.qs')
mes$celltype.simple <- as.factor(mes$celltype.simple)
mes$celltype.detailed <- as.factor(mes$celltype.detailed)
mes$sample.id <- as.factor(mes$sample.id)
mes$study.condition <- as.factor(mes$study.condition)
mes$sampleID.celltype <- paste0(mes$sample.id,'_',mes$celltype.detailed)

mes@meta.data[mes@meta.data=='Tumor'] <- 'Cancer'
mes$isNormal <- '.'
mes@meta.data[mes@meta.data$condition=='Normal', 'isNormal'] <- 'Normal'
mes@meta.data[mes@meta.data$condition%in%c('Polyp','Cancer'), 'isNormal'] <- 'Polyp/Cancer'
mes$isNormal <- factor(mes$isNormal, levels=c('Normal','Polyp/Cancer'))

## Subsetting
mes <- subset(mes, subset=celltype.detailed%in%c('Contractile pericyte','Smooth muscle cell','Myofibroblast (RSPO2+)'))
sort(table(mes$sample.id))

mes <- subset(mes, subset=sample.id%in%names(which(table(as.character(mes$sample.id))>=15)))  # 4906 cells


### OR51E2 expression levels
## Pseudobulk expressions
pseudo.raw <- AggregateExpression(mes, return.seurat=F, group.by=c('sample.id','isNormal'))$RNA %>% as.matrix()
y <- DGEList(counts=pseudo.raw)
y <- calcNormFactors(y, method='TMM')
cpm.tmm <- edgeR::cpm(y, normalized.lib.sizes=TRUE, log=FALSE)
pseudo.tmm <- as.data.frame(t(log2(cpm.tmm + 1)))

pseudo.all.or <- pseudo.tmm[c('OR51E2','MEF2A')] %>% rownames_to_column('pseudo.id')
pseudo.all.or$isNormal <- str_split(pseudo.all.or$pseudo.id, '_', simplify=T)[,3]
pseudo.all.or$study <- str_split(pseudo.all.or$pseudo.id, '_', simplify=T)[,2]
pseudo.all.or$sample.id <- str_split(pseudo.all.or$pseudo.id, '_', simplify=T)[,1]

# Whole dataset
emf('~/plc/Revision_figures/figures/Fig3/fig3f_coi_or51e2_expression_whole.emf', width=140, height=90, units='mm', coordDPI=500, emfPlus=FALSE)
ggplot(pseudo.all.or, aes(x = isNormal, y = OR51E2)) +
  geom_violin(aes(fill = isNormal), trim = FALSE, scale = "width") +
  geom_boxplot(aes(group = isNormal), fill='white', width = 0.4, position = position_dodge(width = 0.9)) +
  labs(fill='Tissue type', x=NULL, y='OR51E2 expression level') +
  theme_classic(base_size=18)
dev.off()

# GSE132465
pseudo.gse132465.or <- pseudo.all.or[str_detect(pseudo.all.or$pseudo.id, 'GSE132465'),]

emf('~/plc/Revision_figures/figures/Fig3/fig3f_coi_or51e2_expression_gse132465.emf', width=140, height=90, units='mm', coordDPI=500, emfPlus=FALSE)
ggplot(pseudo.gse132465.or, aes(x = isNormal, y = OR51E2)) +
  geom_violin(aes(fill = isNormal), trim = FALSE, scale = "width") +
  geom_boxplot(aes(group = isNormal), fill='white', width = 0.4, position = position_dodge(width = 0.9)) +
  labs(fill='Tissue type', x=NULL, y='OR51E2 expression level') +
  theme_classic(base_size=18)
dev.off()

# GSE201348
pseudo.gse201348.or <- pseudo.all.or[str_detect(pseudo.all.or$pseudo.id, 'GSE201348'),]

emf('~/plc/Revision_figures/figures/Fig3/fig3f_coi_or51e2_expression_gse201348.emf', width=140, height=90, units='mm', coordDPI=500, emfPlus=FALSE)
ggplot(pseudo.gse201348.or, aes(x = isNormal, y = OR51E2)) +
  geom_violin(aes(fill = isNormal), trim = FALSE, scale = "width") +
  geom_boxplot(aes(group = isNormal), fill='white', width = 0.4, position = position_dodge(width = 0.9)) +
  labs(fill='Tissue type', x=NULL, y='OR51E2 expression level') +
  theme_classic(base_size=18)
dev.off()


### Linear mixed effect models
## Donor information
sample.donor <- read.csv('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/single-cell_sample_donor_match.csv', header=T) %>% column_to_rownames('Sample_ID')
pseudo.all.or$donor.id <- sample.donor[pseudo.all.or$sample.id,'Individual_ID']

pseudo.all.or$isNormal <- factor(pseudo.all.or$isNormal)
pseudo.all.or$study <- factor(pseudo.all.or$study)
pseudo.all.or$sample.id <- factor(pseudo.all.or$sample.id)
pseudo.all.or$donor.id <- factor(pseudo.all.or$donor.id)

## LMM test
# Whole
fit.whole <- lmer(data=pseudo.all.or, formula=OR51E2 ~ isNormal + (1 | donor.id))
summary(fit.whole)
contest1D(fit.whole, c(0, 1), confint=T)

# GSE132465
pseudo.gse132465.or <- pseudo.all.or[str_detect(pseudo.all.or$pseudo.id, 'GSE132465'),]

fit.gse132465 <- lm(data=pseudo.gse132465.or, formula=OR51E2 ~ isNormal)
summary(fit.gse132465)
confint(fit.gse132465)

# GSE201348
pseudo.gse201348.or <- pseudo.all.or[str_detect(pseudo.all.or$pseudo.id, 'GSE201348'),]

fit.gse201348 <- lmer(data=pseudo.gse201348.or, formula=OR51E2 ~ isNormal + (1 | donor.id))
summary(fit.gse201348)
contest1D(fit.gse201348, c(0,1), confint=T)

