setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/')
library(Seurat)
library(Signac)
library(WGCNA)
library(hdWGCNA)
library(dplyr)
library(stringr)
library(tibble)
library(qs)
library(ggplot2)
library(glue)
library(patchwork)
library(TFBSTools)
library(dbplyr)
library(EnsDb.Hsapiens.v86)
library(GeneOverlap)


### Loading materials
## hdWGCNAed Seurat object
mes.or <- qread('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/allPublic_hdWGCNAed_seuratObject_brown_115.qs')

## TF motif dataset based on ChIP-seq evidence
db_file <- "JASPAR2024.sqlite"
db_url <- "https://jaspar2024.elixir.no/download/database/JASPAR2024.sqlite"
download.file(db_url, destfile = db_file, mode = "wb")

pfm_core24 <- getMatrixSet(x=normalizePath(db_file, mustWork=T),
                         opts = list(collection='CORE', type='ChIP-seq', species=9606, all_versions=F))
pfm_core.list <- as.list(pfm_core24)
tf.list <- purrr::map(1:length(pfm_core.list), function(i){pfm_core.list[[i]]@name}) %>% unlist()
dups <- which(duplicated(tf.list))   # No dups
tf.list[dups]


### TF motif enrichment
## Putting TF motif information into the seurat object
mes.or <- MotifScan(mes.or,
                    species_genome='hg38',
                    pfm=pfm_core24,
                    EnsDb=EnsDb.Hsapiens.v86)
dim(GetMotifMatrix(mes.or))
motif.matrix <- GetMotifMatrix(mes.or) %>% as.data.frame()

## Updating TF target gene names
# Updating whole gene set
target_genes <- GetMotifTargets(mes.or)
motif.names <- mes.or@misc$motifs$motif_df[,1:2] %>% unique()
rownames(motif.names) <- NULL
motif.names <- motif.names %>% column_to_rownames('motif_ID')
adds <- data.frame(motif_name=c())
target_genes_new <- motif.names[names(target_genes),'motif_name']
target_genes_new[1] <- 'EWSR1-FLI1'
target_genes_new[216] <- 'CTCF'
target_genes_new[217] <- 'JUND'
target_genes_new[218] <- 'SREBF1'
names(target_genes) <- target_genes_new

target.uniq <- unique(purrr::map(1:length(target_genes), function(i){target_genes[[i]]}) %>% unlist())

names(mes.or@misc$motifs$motif_targets) <- target_genes_new
mes.or <- OverlapModulesMotifs(mes.or)

motif.allModules <- as.data.frame(mes.or@misc$wgcna$motif_module_overlaps)
motif.allModules <- motif.allModules[str_detect(motif.allModules$Significance, '\\*'),]

motif.brown <- motif.allModules[motif.allModules$module=='brown',] %>% arrange(fdr)
rownames(motif.brown) <- NULL


### Recording target genes for each TF
brown.genes <- mes.or@misc$wgcna$wgcna_modules[mes.or@misc$wgcna$wgcna_modules$module=='brown', 'gene_name']

motif.brown$target_genes <- '.'
for (tf in motif.brown$tf) {
  temp.target <- mes.or@misc[["motifs"]][["motif_targets"]][[tf]]
  temp.target.brown <- sort(intersect(temp.target, brown.genes))
  motif.brown[motif.brown$tf==tf,'target_genes'] <- paste(temp.target.brown, collapse=' | ')
}

qsave(mes.or, '/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/allPublic_hdWGCNAed_motifed_seuratObject_brown_115.qs')
write.table(motif.brown, '/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/motifs_for_or51e2_module_brown.txt', col.names=T, row.names=F, sep='\t', quote=F)

