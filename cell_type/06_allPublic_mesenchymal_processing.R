setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Processing')
library(Seurat)
library(SingleCellExperiment)
library(scDblFinder)
library(ggplot2)
library(qs)
library(dplyr)
library(stringr)
library(BiocParallel)
library(RColorBrewer)


### Loading an object
mes.sr <- qread('allPublic_mesenchymal.qs')
sort(table(mes.sr$study.condition))
sort(table(mes.sr$sample.id))
above5.samples <- names(table(mes.sr$sample.id)[table(mes.sr$sample.id)>5])
mes.sr <- subset(mes.sr, subset=sample.id%in%above5.samples)


### Processing
## Splitting into layers
mes.sr[['RNA']] <- split(mes.sr[['RNA']], f=mes.sr[['study.condition']][,'study.condition'])

## Dimension reduction
mes.sr <- NormalizeData(mes.sr)
mes.sr <- FindVariableFeatures(mes.sr, nfeatures=3000)
mes.sr <- ScaleData(mes.sr)
mes.sr <- RunPCA(mes.sr)

ElbowPlot(mes.sr, reduction='pca', ndims=30)
gc()

## Clustering without integration
mes.sr <- FindNeighbors(mes.sr, reduction='pca', dims=1:18)
mes.sr <- FindClusters(mes.sr, resolution=0.8)
mes.sr$ident <- mes.sr$seurat_clusters
mes.sr <- RunUMAP(mes.sr, reduction='pca', dims=1:18, reduction.name='umap.unintegrated')

## Checking batch effects
setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Output')
DimPlot(mes.sr, reduction='umap.unintegrated', raster=F) + theme(legend.position='none') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCluster_beforeRPCA.png', width=700, height=600, unit='px', bg='transparent', scale=3)
DimPlot(mes.sr, reduction='umap.unintegrated', group.by='study') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byStudy_beforeRPCA.png', width=500, height=350, unit='px', bg='transparent', scale=4)
DimPlot(mes.sr, reduction='umap.unintegrated', group.by='condition') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCondition_beforeRPCA.png', width=450, height=350, unit='px', bg='transparent', scale=4)
gc()


### Integration
## RPCA
mes.sr <- IntegrateLayers(mes.sr, method=RPCAIntegration, orig.reduction='pca', new.reduction='integrated.rpca')
mes.sr[['RNA']] <- JoinLayers(mes.sr[['RNA']]) 
gc()

## Clustering with integration
mes.sr <- FindNeighbors(mes.sr, reduction='integrated.rpca', dims=1:30)
mes.sr <- FindClusters(mes.sr, resolution=3)
mes.sr$ident <- mes.sr$seurat_clusters
mes.sr <- RunUMAP(mes.sr, reduction='integrated.rpca', dims=1:30, reduction.name='umap.rpca')
gc()

mes.sr@reductions$umap.rpca@key <- 'UMAP_'
colnames(mes.sr@reductions$umap.rpca@cell.embeddings) <- c('UMAP_1','UMAP_2')

## Checking results
setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Output')
DimPlot(mes.sr, reduction='umap.rpca', raster=F) + theme(legend.position='none') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCluster_afterRPCA.png', width=700, height=600, unit='px', bg='transparent', scale=3)
DimPlot(mes.sr, reduction='umap.rpca', raster=F, label=T) + theme(legend.position='none') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCluster_withLabel_afterRPCA.png', width=700, height=600, unit='px', bg='transparent', scale=3)
DimPlot(mes.sr, reduction='umap.rpca', group.by='study')
ggsave('allPublic_mes_umap_byStudy_afterRPCA.png', width=500, height=350, unit='px', bg='transparent', scale=4)
DimPlot(mes.sr, reduction='umap.rpca', group.by='condition')
ggsave('allPublic_mes_umap_byCondition_afterRPCA.png', width=450, height=350, unit='px', bg='transparent', scale=4)


### Distribution of OR51E2 gene
setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Output/')
## OR51E2
FeaturePlot(mes.sr, reduction='umap.rpca', features='OR51E2', raster=F, label=F, order=T)
ggsave('allPublic_mes_featplot_OR51E2_noLabel.png', width=700, height=600, unit='px', bg='transparent', scale=2)
FeaturePlot(mes.sr, reduction='umap.rpca', features='OR51E2', raster=F, label=T, order=T)
ggsave('allPublic_mes_featplot_OR51E2_withLabel.png', width=700, height=600, unit='px', bg='transparent', scale=2)
FeaturePlot(mes.sr, reduction='umap.rpca', features='OR51E2', raster=F, label=T, order=T, split.by='condition')
ggsave('allPublic_mes_featplot_OR51E2_splitbyCondition_withLabel.png', width=2000, height=600, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features='OR51E2') + theme(legend.position='none')
ggsave('allPublic_mes_vlnplot_OR51E2.png', width=700, height=400, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features='OR51E2', split.by='condition') + theme(legend.position='none')
ggsave('allPublic_mes_vlnplot_OR51E2_splitByCondition.png', width=700, height=400, unit='px', bg='transparent', scale=2)


### Manual removal of doublet clusters after cell type annotation (not shown)
mes.sr <- subset(mes.sr, subset=RNA_snn_res.3!=35)
mes.sr <- subset(mes.sr, subset=RNA_snn_res.3!=36)
mes.sr <- subset(mes.sr, subset=RNA_snn_res.3!=37)
mes.sr <- subset(mes.sr, subset=RNA_snn_res.3!=38)
mes.sr <- subset(mes.sr, subset=RNA_snn_res.3!=40)

### Re-processing
## Splitting into layers
mes.sr[['RNA']] <- split(mes.sr[['RNA']], f=mes.sr[['study.condition']][,'study.condition'])

## Dimension reduction
mes.sr <- NormalizeData(mes.sr)
mes.sr <- FindVariableFeatures(mes.sr, nfeatures=3000)
mes.sr <- ScaleData(mes.sr)
mes.sr <- RunPCA(mes.sr)

ElbowPlot(mes.sr, reduction='pca', ndims=30)
gc()

## Clustering without integration
mes.sr <- FindNeighbors(mes.sr, reduction='pca', dims=1:18)
mes.sr <- FindClusters(mes.sr, resolution=1)
mes.sr$ident <- mes.sr$seurat_clusters
mes.sr <- RunUMAP(mes.sr, reduction='pca', dims=1:18, reduction.name='umap.unintegrated')

## Checking batch effects
setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Output')
DimPlot(mes.sr, reduction='umap.unintegrated', raster=F) + theme(legend.position='none') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCluster_beforeRPCA_afterRemovingDoublet.png', width=700, height=600, unit='px', bg='transparent', scale=3)
DimPlot(mes.sr, reduction='umap.unintegrated', group.by='study') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byStudy_beforeRPCA_afterRemovingDoublet.png', width=500, height=350, unit='px', bg='transparent', scale=4)
DimPlot(mes.sr, reduction='umap.unintegrated', group.by='condition') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCondition_beforeRPCA_afterRemovingDoublet.png', width=450, height=350, unit='px', bg='transparent', scale=4)
gc()


### Integration
## RPCA
mes.sr <- IntegrateLayers(mes.sr, method=RPCAIntegration, orig.reduction='pca', new.reduction='integrated.rpca')
mes.sr[['RNA']] <- JoinLayers(mes.sr[['RNA']]) 
gc()

## Clustering with integration
mes.sr <- FindNeighbors(mes.sr, reduction='integrated.rpca', dims=1:30)
mes.sr <- FindClusters(mes.sr, resolution=3)
mes.sr$ident <- mes.sr$seurat_clusters
mes.sr <- RunUMAP(mes.sr, reduction='integrated.rpca', dims=1:30, reduction.name='umap.rpca')
gc()

mes.sr@reductions$umap.rpca@key <- 'UMAP_'
colnames(mes.sr@reductions$umap.rpca@cell.embeddings) <- c('UMAP_1','UMAP_2')


## Checking results
setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Output')
DimPlot(mes.sr, reduction='umap.rpca', raster=F) + theme(legend.position='none') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCluster_afterRPCA_afterRemovingDoublet.png', width=700, height=600, unit='px', bg='transparent', scale=3)
DimPlot(mes.sr, reduction='umap.rpca', raster=F, label=T) + theme(legend.position='none') + xlab('UMAP_1') + ylab('UMAP_2')
ggsave('allPublic_mes_umap_byCluster_withLabel_afterRPCA_afterRemovingDoublet.png', width=700, height=600, unit='px', bg='transparent', scale=3)
DimPlot(mes.sr, reduction='umap.rpca', group.by='study')
ggsave('allPublic_mes_umap_byStudy_afterRPCA_afterRemovingDoublet.png', width=500, height=350, unit='px', bg='transparent', scale=4)
DimPlot(mes.sr, reduction='umap.rpca', group.by='condition')
ggsave('allPublic_mes_umap_byCondition_afterRPCA_afterRemovingDoublet.png', width=450, height=350, unit='px', bg='transparent', scale=4)


### OR51E2 distribution
setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Output/')
FeaturePlot(mes.sr, reduction='umap.rpca', features='OR51E2', raster=F, label=F, order=T)
ggsave('allPublic_mes_featplot_OR51E2_noLabel.png', width=700, height=600, unit='px', bg='transparent', scale=2)
FeaturePlot(mes.sr, reduction='umap.rpca', features='OR51E2', raster=F, label=T, order=T)
ggsave('allPublic_mes_featplot_OR51E2_withLabel.png', width=700, height=600, unit='px', bg='transparent', scale=2)
FeaturePlot(mes.sr, reduction='umap.rpca', features='OR51E2', raster=F, label=T, order=T, split.by='condition')
ggsave('allPublic_mes_featplot_OR51E2_splitbyCondition_withLabel.png', width=2000, height=600, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features='OR51E2') + theme(legend.position='none')
ggsave('allPublic_mes_vlnplot_OR51E2.png', width=700, height=400, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features='OR51E2', split.by='condition') + theme(legend.position='none')
ggsave('allPublic_mes_vlnplot_OR51E2_splitByCondition.png', width=700, height=400, unit='px', bg='transparent', scale=2)


### Cell type annotation
## Stromal cells
# Stromal 1
stromal1.genes <- c('ADAMDEC1','ADAM28','CCL8','CCL13','SFTA1P')
FeaturePlot(mes.sr, reduction='umap.rpca', features=stromal1.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_stromal1.png', width=1500, height=1800, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=stromal1.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_stromal1.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 1,15,21,28,29,38

# Stromal 2
stromal2.genes <- c('CDH13','PLK2','F3','PTPRE')
FeaturePlot(mes.sr, reduction='umap.rpca', features=stromal2.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_stromal2.png', width=1500, height=1200, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=stromal2.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_stromal2.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 16,26

# Stromal 3
stromal3.genes <- c('C7','KCNN3','JAM2')
FeaturePlot(mes.sr, reduction='umap.rpca', features=stromal3.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_stromal3.png', width=1500, height=1200, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=stromal3.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_stromal3.png', width=1800, height=400, unit='px', bg='transparent', scale=3)
# cluster 11

# Transitional Stromal 3 (C3+)
stromal3.trans.genes <- c('C3','MFAP5','FBN1','SFRP2')
FeaturePlot(mes.sr, reduction='umap.rpca', features=stromal3.trans.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_stromal3_trans.png', width=1500, height=1200, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=stromal3.trans.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_stromal3_trans.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 2,3,4,5,6,9,14,19,24,34,37

## Myofibroblast
# Myofibroblast (general)
myof.genes <- c('ACTA2','TAGLN','DCN','NPNT','HHIP','SOSTDC1')
FeaturePlot(mes.sr, reduction='umap.rpca', features=myof.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_myof.png', width=1500, height=1800, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=myof.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_myof.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 25

# Myofibroblast (RSPO2+)
myof.genes3 <- c('ACTA2','RSPO2','HHIP','NPNT')
FeaturePlot(mes.sr, reduction='umap.rpca', features=myof.genes3, raster=F, order=T)
ggsave('allPublic_mes_featplot_myof_rspo2.png', width=1500, height=1200, unit='px', bg='transparent', scale=3)
VlnPlot(mes.sr, features=myof.genes3)
ggsave('allPublic_mes_vlnplot_myof_rspo2.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 27

## Pericyte
# Pericyte (general)
peri.genes <- c('NOTCH3','PDGFRB','CD36','ARHGDIB','STEAP4')
FeaturePlot(mes.sr, reduction='umap.rpca', features=peri.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_pericyte.png', width=1500, height=1800, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=peri.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_pericyte.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 12

# Contractile pericyte
contractile.genes <- c('NOTCH3','PDGFRB','PLN','NET1','RERGL','KCNA5')
FeaturePlot(mes.sr, reduction='umap.rpca', features=contractile.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_contractile_pericyte.png', width=1500, height=1800, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=contractile.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_contractile_pericyte.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 13,33

## SMC
smc.genes <- c('ACTA2','MYH11','TAGLN','DES','ACTG2','CHRM2','PART1','LBR','ENAH','HACD1','MTCL1','NCAM1')
FeaturePlot(mes.sr, reduction='umap.rpca', features=smc.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_smc.png', width=2900, height=1800, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=smc.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_smc.png', width=2400, height=1200, unit='px', bg='transparent', scale=3)
# cluster 0,7,8,10,17,18,20,22,23,31,35

## ICC
icc.genes <- c('ETV1','FHL2','KIT','SNCA')
FeaturePlot(mes.sr, reduction='umap.rpca', features=icc.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_icc.png', width=1500, height=1200, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=icc.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_icc.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 36

## T reticular & mLTo
tret.mlto.genes <- c('GREM1','PTGDS','CCL21','CCL19','TNFSF11','SLC22A3')
FeaturePlot(mes.sr, reduction='umap.rpca', features=tret.mlto.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_tret_mlto.png', width=1500, height=1800, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=tret.mlto.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_tret_mlto.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 30

## FDC
fdc.genes <- c('CR2','SRGN','FDCSP','CR1')
FeaturePlot(mes.sr, reduction='umap.rpca', features=fdc.genes, raster=F, order=T)
ggsave('allPublic_mes_featplot_fdc.png', width=1500, height=1200, unit='px', bg='transparent', scale=2)
VlnPlot(mes.sr, features=fdc.genes, pt.size=0)
ggsave('allPublic_mes_vlnplot_fdc.png', width=1800, height=800, unit='px', bg='transparent', scale=3)
# cluster 32



### Annotation
mes.sr$celltype.detailed <- '.'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(1,15,21,28,29,38))] <- 'Stromal 1'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(16,26))] <- 'Stromal 2'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(11))] <- 'Stromal 3'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(2,3,4,5,6,9,14,19,24,34,37))] <- 'Transitional Stromal 3'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(25))] <- 'Myofibroblast'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(26))] <- 'Myofibroblast (RSPO2+)'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(12))] <- 'Pericyte'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(13,29))] <- 'Contractile pericyte'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(0,4,7,11,17,19,20,21,25,34))] <- 'Smooth muscle cell'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(36))] <- 'ICC'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(30))] <- 'T reticular & mLTo'
mes.sr$celltype.detailed[which(mes.sr$ident%in%c(32))] <- 'FDC'

## Plotting
DimPlot(mes.sr, reduction='umap.rpca', group.by='celltype.detailed', raster=F) + ggtitle(NULL)
ggsave('allPublic_mes_umap_byCelltype_detailed.png', width=700, height=500,unit='px', bg='transparent', scale=3)

## Saving an object
setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Processing/')
qsave(mes.sr, 'allPublic_mes_afterRPCA_afterRemovingDoublet_fully_annotated.qs')
