library(ggplot2)
library(dplyr)
library(readxl)
library(ggsignif)
library(devEMF)
library(plotrix)
library(ggpubr)
library(qs)
library(coin)
library(emmeans)
library(afex)

### Load files
dirdata <- 'C:/Users/user/OneDrive - postech.ac.kr/PLC_CRC/analysis'
dirfig <- 'C:/Users/user/OneDrive - postech.ac.kr/PLC_CRC/submit_final/[261202] BMC Cancer/revision/Figure'

df.npc <- read_excel(file.path(dirdata, "mRNA.xlsx"))
df.np <- read_excel(file.path(dirdata, "all_n84.xlsx"))
df.p <- read_excel(file.path(dirdata, "polyp_long.xlsx"))
df.ffq <- read_excel(file.path(dirdata, "ffq_sas.xlsx"))

df.npc <- left_join(df.npc, df.ffq, by = "id")