library(qs)
library(Seurat)
library(lmerTest)
library(ggplot2)
library(patchwork)
library(dplyr)
library(devEMF)


### Loading
setwd('~/plc/single-cell/merged/Processing')
set.seed(214)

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

## Modifying celltypes
mes$celltype.or51e2 <- '.'
mes$celltype.or51e2[which(mes$celltype.detailed%in%c('Contractile pericyte','Smooth muscle cell','Myofibroblast (RSPO2+)'))] <- 'Positive'
mes$celltype.or51e2[which(!(mes$celltype.detailed%in%c('Contractile pericyte','Smooth muscle cell','Myofibroblast (RSPO2+)')))] <- 'Negative'

## Subsetting
mes <- subset(mes, subset=celltype.or51e2=='Positive')
sort(table(mes$sample.id))

mes.or <- subset(mes, subset=sample.id%in%names(which(table(as.character(mes$sample.id))>=15)))   # 4906 cells
Idents(mes.or) <- 'isNormal'

table(mes.or$study)
mes.or.gse132465 <- subset(mes.or, subset=study=='GSE132465')
mes.or.gse201348 <- subset(mes.or, subset=study=='GSE201348')

### ATP synthase genes
## Loading 15 contractility-related genes
module.genes <- c('ACTN4','ACTN1','KRAS','MYH11','MYLK','PIP5K1B','ARHGEF7','WASL','PPP1R12C','MRVI1','FLNC','PLEC','SPTAN1','TPM1','LMOD1')

## Calculating module scores
mes.or <- AddModuleScore(mes.or, features=list(module.genes), name='module_genes',ctrl = 100)
mes.or.gse132465 <- AddModuleScore(mes.or.gse132465, features=list(module.genes), name='module_genes',ctrl = 100)
mes.or.gse201348 <- AddModuleScore(mes.or.gse201348, features=list(module.genes), name='module_genes',ctrl = 100)

## Pseudobulk
# mes.or
colnames(mes.or[[]])
table(mes.or$study)
sample.donor <- read.csv('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/single-cell_sample_donor_match.csv', header=T) %>% column_to_rownames('Sample_ID')

pb.all <- mes.or@meta.data %>% group_by(sample.id, isNormal, study) %>%summarise(score = mean(module_genes1)) %>% mutate(donor=sample.donor[str_split(sample.id,':',simplify=T)[,2],'Individual_ID'])
pb.all$isNormal <- factor(pb.all$isNormal)
pb.all$study <- factor(pb.all$study)
pb.all$donor <- factor(pb.all$donor)

plot.all <- ggplot(pb.all, aes(x = isNormal, y = score)) +
  geom_violin(aes(fill = isNormal), trim = FALSE, scale = "width") +
  geom_boxplot(aes(group = isNormal), fill='white', width = 0.4, position = position_dodge(width = 0.9)) +
  labs(fill='Tissue type', x=NULL, y='Contractility gene score') +
  theme_classic(base_size=17)

fit.all <- lmer(data=pb.all, formula=score ~ isNormal + (1 | donor))
summary(fit.all)
contest1D(fit.all, c(0, 1), confint=T)



# GSE132465
pb.gse132465 <- mes.or.gse132465@meta.data %>% group_by(sample.id, isNormal, study) %>%summarise(score = mean(module_genes1)) %>% mutate(donor=sample.donor[str_split(sample.id,':',simplify=T)[,2],'Individual_ID'])
pb.gse132465$isNormal <- factor(pb.gse132465$isNormal)
pb.gse132465$study <- factor(pb.gse132465$study)
pb.gse132465$donor <- factor(pb.gse132465$donor)

plot.gse132465 <- ggplot(pb.gse132465, aes(x = isNormal, y = score)) +
  geom_violin(aes(fill = isNormal), trim = FALSE, scale = "width") +
  geom_boxplot(aes(group = isNormal), fill='white', width = 0.4, position = position_dodge(width = 0.9)) +
  labs(fill='Tissue type', x=NULL, y='Contractility gene score') +
  theme_classic(base_size=17)

fit.gse132465 <- lm(data=pb.gse132465, formula=score ~ isNormal)
summary(fit.gse132465)
confint(fit.gse132465)

# GSE201348
pb.gse201348 <- mes.or.gse201348@meta.data %>% group_by(sample.id, isNormal, study) %>%summarise(score = mean(module_genes1)) %>% mutate(donor=sample.donor[str_split(sample.id,':',simplify=T)[,2],'Individual_ID'])
pb.gse201348$isNormal <- factor(pb.gse201348$isNormal)
pb.gse201348$study <- factor(pb.gse201348$study)
pb.gse201348$donor <- factor(pb.gse201348$donor)

plot.gse201348 <- ggplot(pb.gse201348, aes(x = isNormal, y = score)) +
  geom_violin(aes(fill = isNormal), trim = FALSE, scale = "width") +
  geom_boxplot(aes(group = isNormal), fill='white', width = 0.4, position = position_dodge(width = 0.9)) +
  labs(fill='Tissue type', x=NULL, y='Contractility gene score') +
  theme_classic(base_size=17)

fit.gse201348 <- lmer(data=pb.gse201348, formula=score ~ isNormal + (1 | donor))
summary(fit.gse201348)
contest1D(fit.gse201348, c(0, 1), confint=T)




### Saving plots
emf('~/plc/Revision_figures/figures/Fig5/fig5b_contractility_genes_expression_change_violinplots.emf', width=330, height=90, units='mm', coordDPI=500, emfPlus=FALSE)
plot.all + plot.gse132465 + plot.gse201348 + plot_layout(ncol=3, guides="collect")
dev.off()
