setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Processing')
library(Seurat)
library(WGCNA)
library(hdWGCNA)
library(dplyr)
library(stringr)
library(tibble)
library(qs)
library(ggplot2)
library(patchwork)
library(glue)

set.seed(214)
enableWGCNAThreads(nThreads=12)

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

## Modifying celltypes
mes$celltype.or51e2 <- '.'
mes$celltype.or51e2[which(mes$celltype.detailed%in%c('Contractile pericyte','Smooth muscle cell','Myofibroblast (RSPO2+)'))] <- 'Positive'
mes$celltype.or51e2[which(!(mes$celltype.detailed%in%c('Contractile pericyte','Smooth muscle cell','Myofibroblast (RSPO2+)')))] <- 'Negative'

## Subsetting
mes <- subset(mes, subset=celltype.or51e2=='Positive')
mes <- subset(mes, subset=isNormal=='Normal')
sort(table(mes$sample.id))

mes.wgcna <- subset(mes, subset=sample.id%in%names(which(table(as.character(mes$sample.id))>=15)))  # 4716 cells

#### WGCNA with PSEUDOBULK ####
## Processing
mes.wgcna <- SetupForWGCNA(mes.wgcna,
                           gene_select='fraction',
                           fraction=0.03,
                           wgcna_name='wgcna')

## TMM normalization
pseudo.raw <- AggregateExpression(mes.wgcna, return.seurat=F, group.by=c('sample.id'))$RNA %>% as.matrix()
y <- DGEList(counts=pseudo.raw)
y <- calcNormFactors(y, method='TMM')
cpm.tmm <- edgeR::cpm(y, normalized.lib.sizes=TRUE, log=FALSE)
pseudo.tmm <- as.data.frame(t(log2(cpm.tmm + 1)))
pseudo.tmm <- pseudo.tmm[,mes.wgcna@misc$wgcna$wgcna_genes]

mes.pseudo <- SetDatExpr(mes.wgcna, mat=pseudo.tmm)
exp.pseudo <- mes.pseudo@misc[["wgcna"]][["datExpr"]] %>% as.data.frame()

mes.pseudo <- TestSoftPowers(mes.pseudo, networkType='signed', corFnc='bicor')
plot_list <- PlotSoftPowers(mes.pseudo)
wrap_plots(plot_list, ncol=2)

mes.pseudo.network <- ConstructNetwork(mes.pseudo,
                                        tom_name='pseudobulk',
                                        corType='bicor',
                                        overwrite_tom=T,
                                        soft_power=28,
                                        minModuleSize=10,
                                        deepSplit=4,
                                        mergeCutHeight=0.2,
                                        networkType='signed',
                                        randomSeed=214)

jpeg('~/plc/Figures/Suppl_Fig5/suppl_fig5a_hdWGCNA_dendrogram.png', width=180, height=120, units='mm', res=500)
PlotDendrogram(mes.pseudo.network)
dev.off()

mod.pseudo.network <- GetModules(mes.pseudo.network)
sort(table(mod.pseudo.network$module), decreasing=T)
mod.pseudo.network['OR51E2',2]
write.table(mod.pseudo.network[,c(1,2)], '/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/WGCNA_result_all_modules_geneList.txt', col.names=F, row.names=F, sep='\t', quote=F)

or.module <- mod.pseudo.network[mod.pseudo.network$module=='brown',]
or.posCor <- NULL
or.negCor <- NULL
for (gene in setdiff(or.module$gene_name, 'OR51E2')) {
  cor.temp <- cor(exp.pseudo[,'OR51E2'], exp.pseudo[,gene])
  if (cor.temp > 0) {or.posCor <- append(or.posCor, gene)}
  if (cor.temp < 0) {or.negCor <- append(or.negCor, gene)}
}

or.module$correlation <- ifelse(or.module$gene_name%in%or.posCor, 'Pos', 'Neg')

writeLines(or.module$gene_name, glue('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/hdWGCNA_normal_pseudo_tmm_brown_module.txt'))
writeLines(or.posCor, glue('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/hdWGCNA_normal_pseudo_tmm_brown_module_posCor.txt'))

write.table(exp.pseudo, '/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/hdWGCNA_normal_pseudo_tmm_expression_matrix.txt', col.names=T, row.names=T, sep='\t', quote=F)
qsave(mes.pseudo.network, '/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/allPublic_hdWGCNAed_seuratObject_brown_115.qs')
