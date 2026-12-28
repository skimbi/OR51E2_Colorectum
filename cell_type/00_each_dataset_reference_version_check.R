setwd('/mnt/nas-nepi/nepi_SW/plc/single-cell/')
library(dplyr)
library(stringr)
library(Seurat)
library(SingleCellExperiment)
library(qs)
library(scran)
library(scater)
library(harmony)
library(scDblFinder)
library(BiocParallel)
options(scipen=10)

### Loading seurat objects
gse132465 <- qread('gse132465/gse132465_all_samples_seurat_object_filtered_unprocessed.qs')
gse161277 <- qread('gse161277/gse161277_all_samples_seurat_object_filtered_unprocessed.qs')
gse183916 <- qread('lenos/gse183916_seurat_object_filtered_unprocessed.qs')
gse201348 <- readRDS('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Processing/gse201348_merged_seuratObject_filtered_unprocessed.rds')
gca <- qread('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/merged/Processing/gutcellatlas_subset_seuratObject_filtered_unprocessed.qs')

## gene IDs and name matching
ref120 <- read.table('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/10x_ref/10x_ref_v1.2.0_gene_id_name.txt', header=T)
ref300 <- read.table('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/10x_ref/10x_ref_v3.0.0_gene_id_name.txt', header=T)
ref2020 <- read.table('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/10x_ref/10x_ref_2020-A_gene_id_name.txt', header=T)

length(which(rownames(gse132465)%in%ref120$gene_name))/length(rownames(gse132465))
length(which(rownames(gse132465)%in%ref300$gene_name))/length(rownames(gse132465))
length(which(rownames(gse132465)%in%ref2020$gene_name))/length(rownames(gse132465))

length(which(rownames(gse161277)%in%ref120$gene_name))/length(rownames(gse161277))
length(which(rownames(gse161277)%in%ref300$gene_name))/length(rownames(gse161277))
length(which(rownames(gse161277)%in%ref2020$gene_name))/length(rownames(gse161277))

length(which(rownames(gse183916)%in%ref120$gene_name))/length(rownames(gse183916))
length(which(rownames(gse183916)%in%ref300$gene_name))/length(rownames(gse183916))
length(which(rownames(gse183916)%in%ref2020$gene_name))/length(rownames(gse183916))

length(which(rownames(gse201348)%in%ref120$gene_name))/length(rownames(gse201348))
length(which(rownames(gse201348)%in%ref300$gene_name))/length(rownames(gse201348))
length(which(rownames(gse201348)%in%ref2020$gene_name))/length(rownames(gse201348))

length(which(rownames(gca)%in%ref120$gene_name))/length(rownames(gca))
length(which(rownames(gca)%in%ref300$gene_name))/length(rownames(gca))
length(which(rownames(gca)%in%ref2020$gene_name))/length(rownames(gca))

# GSE132465: ref_v1.2.0
# GSE161277: ref_v3.0.0
# GSE183916: ref_v3.0.0
# GSE201348: ref_v3.0.0
# GutCellAtlas: ref_v3.0.0