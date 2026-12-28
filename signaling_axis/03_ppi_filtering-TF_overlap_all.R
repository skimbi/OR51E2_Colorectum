setwd('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/ppi')
library(Seurat)
library(qs)
library(dplyr)
library(stringr)
library(tibble)


### Loading an seurat object
mes.or <- qread('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/allPublic_hdWGCNAed_motifed_seuratObject_brown_115.qs')
DimPlot(mes.or, reduction='umap.rpca', group.by='celltype.detailed')
#ggsave('Output/OR51E2-positive_umap.png', width=950, height=600, unit='px', bg='transparent', scale=2)

### TFs for each cell type
## Loading motif analysis results
motif.brown <- read.table('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/network/motifs_for_or51e2_module_brown.txt', header=T, sep='\t') %>% arrange(fdr)
motif.brown <- motif.brown[str_detect(motif.brown$Significance, '\\*'),]

## Refining TF names
df.temp1 <- as.data.frame(str_split(motif.brown$tf, pattern='\\(', simplify=T))
tf.temp1 <- df.temp1$V1
df.temp2 <- as.data.frame(str_split(tf.temp1, pattern='::', simplify=T))
tf.temp2 <- c(df.temp2$V1, df.temp2$V2, df.temp2$V3)
unique(tf.temp2)
tf.temp2 <- tf.temp2[nchar(tf.temp2)>0]
tf.brown <- unique(toupper(tf.temp2))
tf.brown <- intersect(tf.brown, rownames(mes.or@assays$RNA$counts))   # 149 TFs

rm(df.temp1, df.temp2, tf.temp1, tf.temp2)

## Cell proportion
prop.tf <- DotPlot(mes.or, features=tf.brown, group.by='celltype.detailed')$data[,c(3,4,2)]
prop.tf.cp <- prop.tf[prop.tf$id=='Contractile pericyte',]
prop.tf.myo <- prop.tf[prop.tf$id=='Myofibroblast (RSPO2+)',]
prop.tf.smc <- prop.tf[prop.tf$id=='Smooth muscle cell',]

## Specifying TFs for cell types
tf.cp <- as.character(prop.tf.cp[prop.tf.cp$pct.exp>=10,1])
tf.myo <- as.character(prop.tf.myo[prop.tf.myo$pct.exp>=10,1])
tf.smc <- as.character(prop.tf.smc[prop.tf.smc$pct.exp>=10,1])
tf.all <- intersect(intersect(tf.cp, tf.myo), tf.smc)
motif.brown.filt <- motif.brown[motif.brown$tf%in%tf.all,]

#-------------------------------------------

### 1st filtering
## Candidates before filtering
before1 <- read.csv('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/ppi/All/ppi_1st_all_beforeFilter.csv', header=T)[,3]
before1 <- before1[before1!='OR51E2']

## Checking expression
# Cell proportion
prop.before1 <- DotPlot(mes.or, features=before1, group.by='celltype.detailed')$data[,c(3,4,2)]
prop.before1.cp <- prop.before1[prop.before1$id=='Contractile pericyte',]
prop.before1.myo <- prop.before1[prop.before1$id=='Myofibroblast (RSPO2+)',]
prop.before1.smc <- prop.before1[prop.before1$id=='Smooth muscle cell',]

## Classfying
# Contractile pericyte
after1.pos.cp <- as.character(prop.before1.cp[prop.before1.cp$pct.exp>=3,1])

# Myofibroblast (RSPO2+)
after1.pos.myo <- as.character(prop.before1.myo[prop.before1.myo$pct.exp>=3,1])

# Smooth muscle cell
after1.pos.smc <- as.character(prop.before1.smc[prop.before1.smc$pct.exp>=3,1])

# For all cell types
after1.pos.all <- intersect(intersect(after1.pos.cp, after1.pos.myo), after1.pos.smc)

## Results
# Visualization
#FeaturePlot(mes.or, reduction='umap.rpca', features=after1.pos.all, order=T)
#ggsave('Output/OR51E2-positive_featplot_1st_CP-positive.png', width=2200, height=1800, unit='px', bg='transparent', scale=2)

# Saving
first <- data.frame(genes=after1.pos.all)

write.table(first, '/mnt/nepi3_22TB/nepi_SW/plc/single-cell/ppi/All/ppi_1st_afterFilter.txt', col.names=T, row.names=F, sep='\t', quote=F)


#-------------------------------------------

### 2nd filtering
## Candidates before filtering
before2 <- read.csv('/mnt/nepi3_22TB/nepi_SW/plc/single-cell/ppi/All/ppi_2nd_beforeFilter.csv', header=T)[,3]
before2 <- setdiff(before2, c(after1.pos.all, 'OR51E2'))


## Checking expression
# Cell proportion
prop.before2 <- DotPlot(mes.or, features=before2, group.by='celltype.detailed')$data[,c(3,4,2)]
prop.before2.cp <- prop.before2[prop.before2$id=='Contractile pericyte',]
prop.before2.myo <- prop.before2[prop.before2$id=='Myofibroblast (RSPO2+)',]
prop.before2.smc <- prop.before2[prop.before2$id=='Smooth muscle cell',]

## Classfying
# Contractile pericyte
after2.pos.cp <- as.character(prop.before2.cp[prop.before2.cp$pct.exp>=3,1])

# Myofibroblast (RSPO2+)
after2.pos.myo <- as.character(prop.before2.myo[prop.before2.myo$pct.exp>=3,1])

# Smooth muscle cell
after2.pos.smc <- as.character(prop.before2.smc[prop.before2.smc$pct.exp>=3,1])

# For all cell types
after2.pos.all <- intersect(intersect(after2.pos.cp, after2.pos.myo), after2.pos.smc)

## Results
# Visualization
FeaturePlot(mes.or, reduction='umap.rpca', features=after2.pos.all, order=T)
ggsave('Output/OR51E2-positive_featplot_2nd_CP-positive.png', width=2200, height=1800, unit='px', bg='transparent', scale=2)

# Saving
second <- data.frame(genes=after2.pos.all)

write.table(second, '/mnt/nepi3_22TB/nepi_SW/plc/single-cell/ppi/All/ppi_2nd_afterFilter.txt', col.names=T, row.names=F, sep='\t', quote=F)
