setwd('~/plc/single-cell/network/')
library(dplyr)
library(tibble)
library(ggplot2)
library(devEMF)

pos <- read.csv('metascape_final_results_brown_posCor.csv') %>%
  dplyr::select(GO,Description,LogP,X.GeneInGO,X.GeneInGOAndHitList,Log.q.value.,GROUP_ID) %>% 
  dplyr::rename(InList=X.GeneInGO, InTerm=X.GeneInGOAndHitList) %>% 
  dplyr::mutate(negLogP=-LogP, negLogQ=-Log.q.value., GeneRatio=InTerm/InList)
pos.top.qval <- pos %>% dplyr::group_by(GROUP_ID) %>% dplyr::summarise(negLogQ=max(negLogQ))
pos.top <- right_join(pos, pos.top.qval)
pos.top.filtered <- pos.top %>% dplyr::filter(negLogQ>-log10(0.05)) %>% dplyr::arrange(desc(negLogQ))
pos.top.filtered <- pos.top %>% dplyr::arrange(desc(negLogQ))
pos.top.filtered$direction <- 'Positive'


top.filtered <- pos.top.filtered
top.filtered <- top.filtered[-which(duplicated(paste0(top.filtered$direction,'_',top.filtered$GROUP_ID))),]

### Dot plot
emf('/mnt/nepi3_22TB/nepi_SW/plc/Revision_figures/figures/Fig4/fig4a_hdWGCNA_module_brown_metascape_result.emf', width=230, height=100, units='mm', coordDPI=500, emfPlus=FALSE)
ggplot(top.filtered, aes(x=negLogQ, y=reorder(Description, negLogQ), color=negLogQ, size=GeneRatio)) +
  geom_point() +
  labs(x="-log10(q-value)", y=NULL, title="KEGG Pathway", color='-log10(q-value)', size='Gene ratio') +
  coord_cartesian(xlim=c(0,4.5)) +
  #scale_size_continuous(limits=c(0,0.4), breaks=c(0.1,0.2,0.3,0.4)) +
  theme_bw(base_size=16)
dev.off()
