### psbP start to Finish
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("ggtree")
install_github("helixcn/phylotools")
install.packages(c("rgbif","taxize", "dplyr", "stringr", "tibble"))

install.packages("seqinr")
library(seqinr)
library(dplyr)
library(stringr)
library(tidyr)
library(tidyverse) ## Ran
library(ggtree)
library(ggplot2)
library(phytools)
library(ape) #Ran
library(RColorBrewer)
library(tidytree)
library(ggnewscale)
library(geiger)
library(patchwork)
library(grantham)
library(phylotools)
library(rotl)
library(taxize)
library(tibble)
library(rgbif)

### Sequence Cleaning ####
# uniprot sequence data read in and filtered then seperated into Euk and Prok#

psbP <- phylotools::read.fasta(file = "FINAL_Protein_Sequence_Data/ALL_Photosynthesizers/Sequence_Data/uniprotkb_psbP_2025_01_15.fasta", clean_name = FALSE)

## filtering by names and sequence lengths
psbP <- psbP %>% dplyr::mutate(os = str_extract(seq.name, "OS=\\s*(.*?) (.*?) "),
                               os = str_replace(os ,"OS=","" ),
                               genus = str_extract(os, "(.*?) "))
dim(psbP)
psbP_sub_r <- psbP %>%  filter(##Need to remove Uncharacteized proteins and Duplicates of sequences.
  grepl('PSBP', seq.name)|
    grepl('PsbP', seq.name)|
    grepl('psbp', seq.name)|
    grepl('psbP', seq.name))


psbP_sub_r$count <- nchar(psbP_sub_r$seq.text)
ggplot(psbP_sub_r, aes(count))+
  geom_histogram()
# psbP_sub_r <- psbP_sub_r [!duplicated(psbP_sub_r[c("os","seq.text")]),] ## 
dim(psbP_sub_r)

psbP_sub3 <- psbP_sub_r %>% filter(!grepl("(Fragment)",seq.name)) 
psbP_sub3 <- psbP_sub3 %>% filter(!grepl("like",seq.name)) 
psbP_sub3 <- psbP_sub3 %>% filter(!grepl("domain-containing",seq.name)) 

dim(psbP_sub3)

quantile(psbP_sub3$count, probs = 0.95)
quantile(psbP_sub3$count, probs = 0.05)
psbP_sub3 <- psbP_sub3 %>% subset(count >= 163 & count < 323) 
psbP_sub_r <- psbP_sub3

dim(psbP_sub_r)
dim(psbP_sub3)

ggplot(psbP_sub_r, aes(count))+
  geom_histogram()


### Parsing into Euk and Prok #####

# ---- INPUT: Vector of species names ----
species_names.psbp <- as.vector(psbP_sub_r$os)
species_seq.psbp <- as.vector(psbP_sub_r$seq.nam)

# ---- Step 1: Extract unique genera with first representative ----
species_df.psbp <- tibble(original_name = species_names.psbp) %>%
  mutate(genus = word(original_name, 1),
         seq.name = species_seq.psbp) 

# --- Step 4: Apply to unique genus entries ---
results.psbp <- purrr::map_dfr(species_df.psbp$original_name, get_gbif_taxonomy) ### Needs internet to run! Is API pulling data

# --- Step 5: Combine with original dataset ---
final_df.psbp <- cbind(species_df.psbp, results.psbp) #### or should I use this as the "cleaning step". if unassigne it gets lost...
### Save to excell Fix and reload
# write.csv(results.psbp, "Taxonomy/psbp_taxonomy_temp.csv")
final_df.psbp <- read.csv("Taxonomy/psbp_taxonomy.csv", header = TRUE)
psbP_sub_r_2 <- cbind(psbP_sub_r,final_df.psbp) # Let the unlabled filter themselves out.

#### Splitting Organisms ####
psbP_sub_euk <- psbP_sub_r_2 %>% select(1,2,3,4,5,9,10,11,12,13) %>% filter( kingdom %in% c("Plantae", "Chromista","Protozoa","Archaea"))
psbP_sub_prok <- psbP_sub_r_2 %>% select(1,2,3,4,5,9,10,11,12,13) %>% filter( kingdom %in% c("Bacteria"))
### Write sequences to fasta file and Run in the sequence alignment and trees.
dat2fasta(psbP_sub_euk, outfile = "Split_Euk_Prok_analysis/psbp_sub_euk.fasta") ## 
dat2fasta(psbP_sub_prok, outfile = "Split_Euk_Prok_analysis/psbp_sub_prok.fasta") ## 

#### From here I need to read in the phylogenetic trees and the 'raw' sequence alignments.####
psbp.tree.euk <- read.tree("Split_Euk_Prok_analysis/ASR/PSBP/psbp_euk_asr_01202026.treefile")
psbp.tree.euk$tip.label <- gsub(",","_", psbp.tree.euk$tip.label)
psbp.tree.euk$tip.label <- gsub(":","_", psbp.tree.euk$tip.label)
psbp.tree.euk$tip.label <- gsub("[()]","_", psbp.tree.euk$tip.label)
psbp.tree.euk$tip.label <- gsub("\\[|]","_", psbp.tree.euk$tip.label)
psbp.tree.euk$tip.label <- gsub("'","_", psbp.tree.euk$tip.label)
psbp.tree.euk$tip.label <- gsub("-","_", psbp.tree.euk$tip.label)
psbp.tree.euk$tip.label <- gsub("=","_", psbp.tree.euk$tip.label)

psbp.tree.euk$os <- str_extract(psbp.tree.euk$tip.label, "OS_(.*?)_(.*?)_")
psbp.tree.euk$os <- str_replace(psbp.tree.euk$os ,"OS_","" )
psbp.tree.euk$os <- str_replace(psbp.tree.euk$os ,"_$","" )

d_p_euk = data.frame( label = psbp.tree.euk$tip.label,label2 = psbp.tree.euk$os)

psbp.aln.euk <- readLines("Split_Euk_Prok_analysis/seq_alignments/aligned/psbp_euk_out_r.aln")

spchan_euk <- read.csv("../AG2PI_Phylogenetics/hbond_plant_data070112026/Outlining_waters_5XNL.csv", header =TRUE) ##spinich
head(spchan_euk)

spchanP_euk <- spchan_euk %>% filter(subunit == "P")
spchanP_euk <- spchanP_euk[order(spchanP_euk$site), ]


psbp.window.euk <- spchanP_euk$update
psbp.window.prok <- spchanP_prok$update
## make name edits such that the rownames and everything are correct
## run the aln_clean for both euk and prok
  psbp.aln.clean.euk <- aln_clean(psbp.aln.euk,"psbp_", 1363, psbp.tree.euk, as.numeric(psbp.window.euk)) ## 
  rownames(psbp.aln.clean.euk) <-  gsub(",","_", rownames(psbp.aln.clean.euk))
  rownames(psbp.aln.clean.euk) <-  gsub(":","_", rownames(psbp.aln.clean.euk))
  rownames(psbp.aln.clean.euk) <-  gsub("[()]","_", rownames(psbp.aln.clean.euk))
  rownames(psbp.aln.clean.euk) <-  gsub("\\[|]","_", rownames(psbp.aln.clean.euk))
  rownames(psbp.aln.clean.euk) <-  gsub("'","_", rownames(psbp.aln.clean.euk))
  rownames(psbp.aln.clean.euk) <-  gsub("-","_", rownames(psbp.aln.clean.euk))
  rownames(psbp.aln.clean.euk) <-  gsub("=","_", rownames(psbp.aln.clean.euk))
psbp.aln.clean.prok <- aln_clean(psbp.aln.prok,"psbp_", 1366, psbp.tree.prok, as.numeric(psbp.window.prok)) ##


rownames(psbp.aln.clean.euk) == psbp.tree.euk$tip.label
rownames(psbp.aln.clean.euk) %in% psbp.tree.euk$tip.label




eukpsbp <- ggtree(psbp.tree.euk) %<+% d_p_euk +
  geom_tiplab(aes(label = label2 ), size = 1)



GHEAT(eukpsbp, psbp.aln.clean.euk, offset = 0.5, width =1, font.size = 4, colnames_angle =-90 , hjust = 0,colnames_position= "top", colnames = TRUE, colnames_offset_y = 0)+
  scale_fill_manual( values = c('white',"#ff1122","#ff1166", "#1133bb","#1144ff","#1166ff", "#6e8","#7e8","#8e8","#9e8","#ae8","#be8","#ce8", "#b84","#d84","#f61","#f64","#f84","#fa4","#fa6","#fa8","#000"), name = "Amino Acid", breaks = c("-","D","E","H","K","R","T","C","Y","N","G","S","Q","M","P","W","I","A","V","L","F","X"),labels= c("-","Aspartic Acid","Glutamic Acid","Histidine","Lysine","Arginine","Tryptophan","Cysteine","Tyrosine","Asparagine","Glycine","Serine","Glutamine","Methionine","Proline","Tryptophan","Isolucine","Alanine","Valine","Leucine","Phenylalanine","X")) + ggtree::vexpand(.15, +1)


ggtree(psbp.tree.euk)%<+%  d_p_euk+
  geom_tiplab(size = 0.5 , hjust = -0.5)+
  geom_text(aes(label = node), hjust = +1,size = 5, color = "red") ### Change Nodes
# "-","Aspartic Acid","Glutamic Acid","Histidine","Lysine","Arginine","Tryptophan","Cysteine","Tyrosine","Asparagine","Glycine","Serine","Glutamine","Methionine","Proline","Tryptophan","Isolucine","Alanine","Valine","Leucine","Phenylalanine","X"
### The fact that there are substantial gaps at all respcetive sites imlys that the conservation of sites is not actually all that conserved. That there is a gap becasue the alignemtn it not clear leading to a gap, but the reality is there is such a great AA change that there may actually be hella functionally differnt AA at the site.
  psbp_sub <- extract.clade(psbp.tree.euk, 661)
  
  psbp.aln.clean.euk$os <-  str_extract(row.names(psbp.aln.clean.euk), "OS_(.*?)_(.*?)_")
psbp.aln.clean.euk$os <- str_replace(psbp.aln.clean.euk$os ,"OS_","" )
psbp.aln.clean.euk$g <- str_replace(psbp.aln.clean.euk$os ,"_(.*?)_","" )
  psbp.aln.clean.euk.2 <- psbp.aln.clean.euk %>% distinct(g,psbp_707,psbp_710,psbp_719,psbp_720,psbp_924,psbp_925,psbp_926,psbp_977,psbp_980,psbp_986,psbp_987,psbp_1039,psbp_1197,psbp_1198,psbp_1223, .keep_all = TRUE) %>% select(!c(os,g)) %>% as.data.frame()
  dim(psbp.aln.clean.euk.2)
  str(psbp.aln.clean.euk)
  
  keep.tip.p <- rownames(psbp.aln.clean.euk.2)
  tips_to_drop.p <- setdiff(psbp_sub$tip.label, keep.tip.p)
  pruned_tree.p <- drop.tip(psbp_sub, tip = tips_to_drop.p)
  names(psbp.aln.clean.euk.2) <- c("51_L_c",
                                   "54_L_p",
                                   "56_L_c",
                                   "57_L_c",
                                   "96_N_c",
                                   "97_N_c",
                                   "98_N_c",
                                   "100_N_p",
                                   "103_N_c",
                                   "104_N_c",
                                   "105_N_c",
                                   "140_L_c",
                                   "166_L_p",
                                   "167_L_p",
                                   "170_L_c")
  
  
  

eukpsbp_sub <- ggtree(psbp_sub) %<+% d_p_euk +
  geom_tiplab(aes(label = label2 ), size = 2)

GHEAT(eukpsbp_sub, psbp.aln.clean.euk.2, offset = 0.5, width =1, font.size = 4, colnames_angle =-90 , hjust = 0,colnames_position= "top", colnames = TRUE, colnames_offset_y = 0)+
  scale_fill_manual( values = c('white',"#ff1122","#ff1166", "#1133bb","#1144ff","#1166ff", "#6e8","#7e8","#8e8","#9e8","#ae8","#be8","#ce8", "#b84","#d84","#f61","#f64","#f84","#fa4","#fa6","#fa8","#000"), name = "Amino Acid", breaks = c("-","D","E","H","K","R","T","C","Y","N","G","S","Q","M","P","W","I","A","V","L","F","X"),labels= c("-","Aspartic Acid","Glutamic Acid","Histidine","Lysine","Arginine","Tryptophan","Cysteine","Tyrosine","Asparagine","Glycine","Serine","Glutamine","Methionine","Proline","Tryptophan","Isolucine","Alanine","Valine","Leucine","Phenylalanine","X")) + ggtree::vexpand(.15, +1)


eukpsbp_sub2 <- ggtree(pruned_tree.p) %<+% d_p_euk +
  geom_tiplab(aes(label = label2 ), size = 2.5)

 GHEAT(eukpsbp_sub2, psbp.aln.clean.euk.2, offset = 0.5, width =1, font.size = 4, colnames_angle = 90 , hjust = 0,colnames_position= "top", colnames = TRUE, colnames_offset_y = 0)+
  scale_fill_manual( values = c('white',"#ff1122","#ff1166", "#1133bb","#1144ff","#1166ff", "#6e8","#7e8","#8e8","#9e8","#ae8","#be8","#ce8", "#b84","#d84","#f61","#f64","#f84","#fa4","#fa6","#fa8","#000"), name = "Amino Acid", breaks = c("-","D","E","H","K","R","T","C","Y","N","G","S","Q","M","P","W","I","A","V","L","F","X"),labels= c("-","Aspartic Acid (D)","Glutamic Acid (E)","Histidine (H)","Lysine (K)","Arginine (R)","Threonine (T)","Cysteine (C)","Tyrosine (Y)","Asparagine (N)","Glycine (G)","Serine (S)","Glutamine (Q)","Methionine (M)","Proline (P)","Tryptophan (W)","Isoleucine (I)","Alanine (A)","Valine (V)","Leucine (L)","Phenylalanine (F)","X")) + ggtree::vexpand(.15, +1)

# Rotating plot for improved presentation viewing
p2 <- p +
  coord_flip() +
  theme(legend.position = "right")

psbp.aln.clean.euk.2[
  grepl("Chlamydomonas", rownames(psbp.aln.clean.euk.2)),
]
psbp.aln.clean.euk[
  grepl("5XNL", rownames(psbp.aln.clean.euk)),
]

psbp.aln.clean.euk.2 %>% group_by(os) %>% count()
Bpsbp.tree.euk.LINA_SUB <- drop.tip(psbp.tree.euk,trim.internal = TRUE, interactive = TRUE )





#### phylogenetic signal euk ##### 
#check tree root ...997
psbp.tree.euk <- reroot(tree = psbp.tree.euk, node.number = 997, position = NULL, interactive = FALSE)
psbp.tree.euk <- multi2di(di2multi(psbp.tree.euk, tol = 0)) ### create a true bifurcating tree.

plot.phylo(psbp.tree.euk)
ggtree(psbp.tree.euk) %<+%  psbP_sub_euk +
  geom_tiplab(size = 1.5, hjust = -0.5)+
  geom_text(aes(label = node), hjust = +1,size = 3)+
  geom_tippoint(aes (color = kingdom))


psbp.626 <- site_sub(psbp.aln.clean.euk,1)
psbp.636 <- site_sub(psbp.aln.clean.euk,2)
psbp.700 <- site_sub(psbp.aln.clean.euk,3)
psbp.703 <- site_sub(psbp.aln.clean.euk,4)
psbp.705 <- site_sub(psbp.aln.clean.euk,5)
psbp.707 <- site_sub(psbp.aln.clean.euk,6)
psbp.710 <- site_sub(psbp.aln.clean.euk,7)
psbp.719 <- site_sub(psbp.aln.clean.euk,8)
psbp.721 <- site_sub(psbp.aln.clean.euk,9)
psbp.723 <- site_sub(psbp.aln.clean.euk,10)
psbp.977 <- site_sub(psbp.aln.clean.euk,11)
psbp.1030 <- site_sub(psbp.aln.clean.euk,12)
psbp.1033 <- site_sub(psbp.aln.clean.euk,13)
psbp.1036 <- site_sub(psbp.aln.clean.euk,14)
psbp.1038 <- site_sub(psbp.aln.clean.euk,15)
psbp.1039 <- site_sub(psbp.aln.clean.euk,16)
psbp.1063 <- site_sub(psbp.aln.clean.euk,17)
psbp.1077 <- site_sub(psbp.aln.clean.euk,18)
psbp.1151 <- site_sub(psbp.aln.clean.euk,19)
psbp.1153 <- site_sub(psbp.aln.clean.euk,20)
psbp.1197 <- site_sub(psbp.aln.clean.euk,21)
psbp.1198 <- site_sub(psbp.aln.clean.euk,22)

### Testing for Phylogenetic signal
###### psbp.626 ######

fit.geiger.ER.psbp.626 <- fitDiscrete(psbp.tree.euk,psbp.626, model = c("ER")) ## 
fit.geiger.ARD.psbp.626 <- fitDiscrete(psbp.tree.euk,psbp.626, model = c("ARD"))
fit.geiger.ERl.psbp.626 <- fitDiscrete(psbp.tree.euk,dat = psbp.626, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.626 <- fitDiscrete(psbp.tree.euk,psbp.626, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.626, main = "fitDiscrete model = \"ER psbp.626\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.626, main = "fitDiscrete model = \"ER psbp.626\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.626, main = "fitDiscrete model = \"ARD psbp.626\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.626, main = "fitDiscrete model = \"ARD l psbp.626\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.636 ######                                                                          
fit.geiger.ER.psbp.636 <- fitDiscrete(psbp.tree.euk,psbp.636, model = c("ER")) ## 
fit.geiger.ARD.psbp.636 <- fitDiscrete(psbp.tree.euk,psbp.636, model = c("ARD"))
fit.geiger.ERl.psbp.636 <- fitDiscrete(psbp.tree.euk,dat = psbp.636, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.636 <- fitDiscrete(psbp.tree.euk,psbp.636, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.636, main = "fitDiscrete model = \"ER psbp.636\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.636, main = "fitDiscrete model = \"ER psbp.636\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.636, main = "fitDiscrete model = \"ARD psbp.636\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.636, main = "fitDiscrete model = \"ARD l psbp.636\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.700 ######                                                                          
fit.geiger.ER.psbp.700 <- fitDiscrete(psbp.tree.euk,psbp.700, model = c("ER")) ## 
fit.geiger.ARD.psbp.700 <- fitDiscrete(psbp.tree.euk,psbp.700, model = c("ARD"))
fit.geiger.ERl.psbp.700 <- fitDiscrete(psbp.tree.euk,dat = psbp.700, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.700 <- fitDiscrete(psbp.tree.euk,psbp.700, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.700, main = "fitDiscrete model = \"ER psbp.700\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.700, main = "fitDiscrete model = \"ER psbp.700\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.700, main = "fitDiscrete model = \"ARD psbp.700\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.700, main = "fitDiscrete model = \"ARD l psbp.700\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.703 ######                                                                          
fit.geiger.ER.psbp.703 <- fitDiscrete(psbp.tree.euk,psbp.703, model = c("ER")) ## 
fit.geiger.ARD.psbp.703 <- fitDiscrete(psbp.tree.euk,psbp.703, model = c("ARD"))
fit.geiger.ERl.psbp.703 <- fitDiscrete(psbp.tree.euk,dat = psbp.703, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.703 <- fitDiscrete(psbp.tree.euk,psbp.703, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.703, main = "fitDiscrete model = \"ER psbp.703\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.703, main = "fitDiscrete model = \"ER psbp.703\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.703, main = "fitDiscrete model = \"ARD psbp.703\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.703, main = "fitDiscrete model = \"ARD l psbp.703\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.705 ######
fit.geiger.ER.psbp.705 <- fitDiscrete(psbp.tree.euk,psbp.705, model = c("ER")) ## 
fit.geiger.ARD.psbp.705 <- fitDiscrete(psbp.tree.euk,psbp.705, model = c("ARD"))
fit.geiger.ERl.psbp.705 <- fitDiscrete(psbp.tree.euk,dat = psbp.705, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.705 <- fitDiscrete(psbp.tree.euk,psbp.705, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.705, main = "fitDiscrete model = \"ER psbp.705\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.705, main = "fitDiscrete model = \"ER psbp.705\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.705, main = "fitDiscrete model = \"ARD psbp.705\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.705, main = "fitDiscrete model = \"ARD l psbp.705\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.707 ###### 
fit.geiger.ER.psbp.707 <- fitDiscrete(psbp.tree.euk,psbp.707, model = c("ER")) ## 
fit.geiger.ARD.psbp.707 <- fitDiscrete(psbp.tree.euk,psbp.707, model = c("ARD"))
fit.geiger.ERl.psbp.707 <- fitDiscrete(psbp.tree.euk,dat = psbp.707, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.707 <- fitDiscrete(psbp.tree.euk,psbp.707, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.707, main = "fitDiscrete model = \"ER psbp.707\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.707, main = "fitDiscrete model = \"ER psbp.707\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.707, main = "fitDiscrete model = \"ARD psbp.707\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.707, main = "fitDiscrete model = \"ARD l psbp.707\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.710 ######   
fit.geiger.ER.psbp.710 <- fitDiscrete(psbp.tree.euk,psbp.710, model = c("ER")) ## 
fit.geiger.ARD.psbp.710 <- fitDiscrete(psbp.tree.euk,psbp.710, model = c("ARD"))
fit.geiger.ERl.psbp.710 <- fitDiscrete(psbp.tree.euk,dat = psbp.710, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.710 <- fitDiscrete(psbp.tree.euk,psbp.710, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.710, main = "fitDiscrete model = \"ER psbp.710\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.710, main = "fitDiscrete model = \"ER psbp.710\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.710, main = "fitDiscrete model = \"ARD psbp.710\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.710, main = "fitDiscrete model = \"ARD l psbp.710\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.719 ######     
fit.geiger.ER.psbp.719 <- fitDiscrete(psbp.tree.euk,psbp.719, model = c("ER")) ## 
fit.geiger.ARD.psbp.719 <- fitDiscrete(psbp.tree.euk,psbp.719, model = c("ARD"))
fit.geiger.ERl.psbp.719 <- fitDiscrete(psbp.tree.euk,dat = psbp.719, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.719 <- fitDiscrete(psbp.tree.euk,psbp.719, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.719, main = "fitDiscrete model = \"ER psbp.719\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.719, main = "fitDiscrete model = \"ER psbp.719\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.719, main = "fitDiscrete model = \"ARD psbp.719\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.719, main = "fitDiscrete model = \"ARD l psbp.719\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.721 ######      
fit.geiger.ER.psbp.721 <- fitDiscrete(psbp.tree.euk,psbp.721, model = c("ER")) ## 
fit.geiger.ARD.psbp.721 <- fitDiscrete(psbp.tree.euk,psbp.721, model = c("ARD"))
fit.geiger.ERl.psbp.721 <- fitDiscrete(psbp.tree.euk,dat = psbp.721, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.721 <- fitDiscrete(psbp.tree.euk,psbp.721, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.721, main = "fitDiscrete model = \"ER psbp.721\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.721, main = "fitDiscrete model = \"ER psbp.721\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.721, main = "fitDiscrete model = \"ARD psbp.721\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.721, main = "fitDiscrete model = \"ARD l psbp.721\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.723 ###### 
fit.geiger.ER.psbp.723 <- fitDiscrete(psbp.tree.euk,psbp.723, model = c("ER")) ## 
fit.geiger.ARD.psbp.723 <- fitDiscrete(psbp.tree.euk,psbp.723, model = c("ARD"))
fit.geiger.ERl.psbp.723 <- fitDiscrete(psbp.tree.euk,dat = psbp.723, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.723 <- fitDiscrete(psbp.tree.euk,psbp.723, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.723, main = "fitDiscrete model = \"ER psbp.723\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.723, main = "fitDiscrete model = \"ER psbp.723\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.723, main = "fitDiscrete model = \"ARD psbp.723\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.723, main = "fitDiscrete model = \"ARD l psbp.723\"", show.zeros = FALSE, cex.traits = 1.5)
###### psbp.977 ######    
fit.geiger.ER.psbp.977 <- fitDiscrete(psbp.tree.euk,psbp.977, model = c("ER")) ## 
fit.geiger.ARD.psbp.977 <- fitDiscrete(psbp.tree.euk,psbp.977, model = c("ARD"))
fit.geiger.ERl.psbp.977 <- fitDiscrete(psbp.tree.euk,dat = psbp.977, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.977 <- fitDiscrete(psbp.tree.euk,psbp.977, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.977, main = "fitDiscrete model = \"ER psbp.977\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.977, main = "fitDiscrete model = \"ER psbp.977\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.977, main = "fitDiscrete model = \"ARD psbp.977\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.977, main = "fitDiscrete model = \"ARD l psbp.977\"", show.zeros = FALSE, cex.traits = 1.5)                                                                      
###### psbp.1030 ######      
fit.geiger.ER.psbp.1030 <- fitDiscrete(psbp.tree.euk,psbp.1030, model = c("ER")) ## 
fit.geiger.ARD.psbp.1030 <- fitDiscrete(psbp.tree.euk,psbp.1030, model = c("ARD"))
fit.geiger.ERl.psbp.1030 <- fitDiscrete(psbp.tree.euk,dat = psbp.1030, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1030 <- fitDiscrete(psbp.tree.euk,psbp.1030, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1030, main = "fitDiscrete model = \"ER psbp.1030\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1030, main = "fitDiscrete model = \"ER psbp.1030\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1030, main = "fitDiscrete model = \"ARD psbp.1030\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1030, main = "fitDiscrete model = \"ARD l psbp.1030\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1033 ######     
fit.geiger.ER.psbp.1033 <- fitDiscrete(psbp.tree.euk,psbp.1033, model = c("ER")) ## 
fit.geiger.ARD.psbp.1033 <- fitDiscrete(psbp.tree.euk,psbp.1033, model = c("ARD"))
fit.geiger.ERl.psbp.1033 <- fitDiscrete(psbp.tree.euk,dat = psbp.1033, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1033 <- fitDiscrete(psbp.tree.euk,psbp.1033, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1033, main = "fitDiscrete model = \"ER psbp.1033\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1033, main = "fitDiscrete model = \"ER psbp.1033\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1033, main = "fitDiscrete model = \"ARD psbp.1033\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1033, main = "fitDiscrete model = \"ARD l psbp.1033\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1036 ######     
fit.geiger.ER.psbp.1036 <- fitDiscrete(psbp.tree.euk,psbp.1036, model = c("ER")) ## 
fit.geiger.ARD.psbp.1036 <- fitDiscrete(psbp.tree.euk,psbp.1036, model = c("ARD"))
fit.geiger.ERl.psbp.1036 <- fitDiscrete(psbp.tree.euk,dat = psbp.1036, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1036 <- fitDiscrete(psbp.tree.euk,psbp.1036, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1036, main = "fitDiscrete model = \"ER psbp.1036\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1036, main = "fitDiscrete model = \"ER psbp.1036\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1036, main = "fitDiscrete model = \"ARD psbp.1036\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1036, main = "fitDiscrete model = \"ARD l psbp.1036\"", show.zeros = FALSE, cex.traits = 1.5)                                                                     
###### psbp.1038 ######      
fit.geiger.ER.psbp.1038 <- fitDiscrete(psbp.tree.euk,psbp.1038, model = c("ER")) ## 
fit.geiger.ARD.psbp.1038 <- fitDiscrete(psbp.tree.euk,psbp.1038, model = c("ARD"))
fit.geiger.ERl.psbp.1038 <- fitDiscrete(psbp.tree.euk,dat = psbp.1038, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1038 <- fitDiscrete(psbp.tree.euk,psbp.1038, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1038, main = "fitDiscrete model = \"ER psbp.1038\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1038, main = "fitDiscrete model = \"ER psbp.1038\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1038, main = "fitDiscrete model = \"ARD psbp.1038\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1038, main = "fitDiscrete model = \"ARD l psbp.1038\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1039 ######    
fit.geiger.ER.psbp.1039 <- fitDiscrete(psbp.tree.euk,psbp.1039, model = c("ER")) ## 
fit.geiger.ARD.psbp.1039 <- fitDiscrete(psbp.tree.euk,psbp.1039, model = c("ARD"))
fit.geiger.ERl.psbp.1039 <- fitDiscrete(psbp.tree.euk,dat = psbp.1039, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1039 <- fitDiscrete(psbp.tree.euk,psbp.1039, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1039, main = "fitDiscrete model = \"ER psbp.1039\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1039, main = "fitDiscrete model = \"ER psbp.1039\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1039, main = "fitDiscrete model = \"ARD psbp.1039\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1039, main = "fitDiscrete model = \"ARD l psbp.1039\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1063 ######     
fit.geiger.ER.psbp.1063 <- fitDiscrete(psbp.tree.euk,psbp.1063, model = c("ER")) ## 
fit.geiger.ARD.psbp.1063 <- fitDiscrete(psbp.tree.euk,psbp.1063, model = c("ARD"))
fit.geiger.ERl.psbp.1063 <- fitDiscrete(psbp.tree.euk,dat = psbp.1063, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1063 <- fitDiscrete(psbp.tree.euk,psbp.1063, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1063, main = "fitDiscrete model = \"ER psbp.1063\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1063, main = "fitDiscrete model = \"ER psbp.1063\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1063, main = "fitDiscrete model = \"ARD psbp.1063\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1063, main = "fitDiscrete model = \"ARD l psbp.1063\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1077 ######      
fit.geiger.ER.psbp.1077 <- fitDiscrete(psbp.tree.euk,psbp.1077, model = c("ER")) ## 
fit.geiger.ARD.psbp.1077 <- fitDiscrete(psbp.tree.euk,psbp.1077, model = c("ARD"))
fit.geiger.ERl.psbp.1077 <- fitDiscrete(psbp.tree.euk,dat = psbp.1077, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1077 <- fitDiscrete(psbp.tree.euk,psbp.1077, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1077, main = "fitDiscrete model = \"ER psbp.1077\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1077, main = "fitDiscrete model = \"ER psbp.1077\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1077, main = "fitDiscrete model = \"ARD psbp.1077\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1077, main = "fitDiscrete model = \"ARD l psbp.1077\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1151 ######     
fit.geiger.ER.psbp.1151 <- fitDiscrete(psbp.tree.euk,psbp.1151, model = c("ER")) ## 
fit.geiger.ARD.psbp.1151 <- fitDiscrete(psbp.tree.euk,psbp.1151, model = c("ARD"))
fit.geiger.ERl.psbp.1151 <- fitDiscrete(psbp.tree.euk,dat = psbp.1151, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1151 <- fitDiscrete(psbp.tree.euk,psbp.1151, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1151, main = "fitDiscrete model = \"ER psbp.1151\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1151, main = "fitDiscrete model = \"ER psbp.1151\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1151, main = "fitDiscrete model = \"ARD psbp.1151\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1151, main = "fitDiscrete model = \"ARD l psbp.1151\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1153 ######      
fit.geiger.ER.psbp.1153 <- fitDiscrete(psbp.tree.euk,psbp.1153, model = c("ER")) ## 
fit.geiger.ARD.psbp.1153 <- fitDiscrete(psbp.tree.euk,psbp.1153, model = c("ARD"))
fit.geiger.ERl.psbp.1153 <- fitDiscrete(psbp.tree.euk,dat = psbp.1153, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1153 <- fitDiscrete(psbp.tree.euk,psbp.1153, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1153, main = "fitDiscrete model = \"ER psbp.1153\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1153, main = "fitDiscrete model = \"ER psbp.1153\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1153, main = "fitDiscrete model = \"ARD psbp.1153\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1153, main = "fitDiscrete model = \"ARD l psbp.1153\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1197 ######     
fit.geiger.ER.psbp.1197 <- fitDiscrete(psbp.tree.euk,psbp.1197, model = c("ER")) ## 
fit.geiger.ARD.psbp.1197 <- fitDiscrete(psbp.tree.euk,psbp.1197, model = c("ARD"))
fit.geiger.ERl.psbp.1197 <- fitDiscrete(psbp.tree.euk,dat = psbp.1197, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1197 <- fitDiscrete(psbp.tree.euk,psbp.1197, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1197, main = "fitDiscrete model = \"ER psbp.1197\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1197, main = "fitDiscrete model = \"ER psbp.1197\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1197, main = "fitDiscrete model = \"ARD psbp.1197\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1197, main = "fitDiscrete model = \"ARD l psbp.1197\"", show.zeros = FALSE, cex.traits = 1.5)                                                                    
###### psbp.1198 ######     
fit.geiger.ER.psbp.1198 <- fitDiscrete(psbp.tree.euk,psbp.1198, model = c("ER")) ## 
fit.geiger.ARD.psbp.1198 <- fitDiscrete(psbp.tree.euk,psbp.1198, model = c("ARD"))
fit.geiger.ERl.psbp.1198 <- fitDiscrete(psbp.tree.euk,dat = psbp.1198, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.1198 <- fitDiscrete(psbp.tree.euk,psbp.1198, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.1198, main = "fitDiscrete model = \"ER psbp.1198\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.1198, main = "fitDiscrete model = \"ER psbp.1198\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.1198, main = "fitDiscrete model = \"ARD psbp.1198\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.1198, main = "fitDiscrete model = \"ARD l psbp.1198\"", show.zeros = FALSE, cex.traits = 1.5)                                                                   



#check tree root # by not running this with a root first we end up with a weird issue of needing to dcide a root... Decied eventually...
psbp.tree.prok <- multi2di(di2multi(psbp.tree.prok, tol = 0)) ### create a true bifurcating tree.

plot.phylo(psbp.tree.prok)
ggtree(psbp.tree.prok) %<+%  psbP_sub_prok +
  geom_tiplab(size = 1, hjust = -0.5)+
  geom_text(aes(label = node), hjust = +1,size = 3)+
  geom_tippoint(aes (color = kingdom))


psbp.207 <- site_sub(psbp.aln.clean.prok,1)
psbp.209 <- site_sub(psbp.aln.clean.prok,2)
psbp.214 <- site_sub(psbp.aln.clean.prok,3)
psbp.301 <- site_sub(psbp.aln.clean.prok,4)
psbp.307 <- site_sub(psbp.aln.clean.prok,5)
psbp.342 <- site_sub(psbp.aln.clean.prok,6)
psbp.378 <- site_sub(psbp.aln.clean.prok,7)
psbp.379 <- site_sub(psbp.aln.clean.prok,8)
psbp.380 <- site_sub(psbp.aln.clean.prok,9)
psbp.384 <- site_sub(psbp.aln.clean.prok,10)
psbp.385 <- site_sub(psbp.aln.clean.prok,11)
psbp.389 <- site_sub(psbp.aln.clean.prok,12)
### Testing for Phylogenetic signal
###### psbp.207 ######

fit.geiger.ER.psbp.207 <- fitDiscrete(psbp.tree.prok,psbp.207, model = c("ER")) ## 
fit.geiger.ARD.psbp.207 <- fitDiscrete(psbp.tree.prok,psbp.207, model = c("ARD"))
fit.geiger.ERl.psbp.207 <- fitDiscrete(psbp.tree.prok,dat = psbp.207, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.207 <- fitDiscrete(psbp.tree.prok,psbp.207, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.207, main = "fitDiscrete model = \"ER psbp.207\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.207, main = "fitDiscrete model = \"ER psbp.207\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.207, main = "fitDiscrete model = \"ARD psbp.207\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.207, main = "fitDiscrete model = \"ARD l psbp.207\"", show.zeros = FALSE, cex.traits = 1.5)


###### psbp.209 ######

fit.geiger.ER.psbp.209 <- fitDiscrete(psbp.tree.prok,psbp.209, model = c("ER")) ## 
fit.geiger.ARD.psbp.209 <- fitDiscrete(psbp.tree.prok,psbp.209, model = c("ARD"))
fit.geiger.ERl.psbp.209 <- fitDiscrete(psbp.tree.prok,psbp.209, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.209 <- fitDiscrete(psbp.tree.prok,psbp.209, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.209, main = "fitDiscrete model = \"ER psbp.209\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.209, main = "fitDiscrete model = \"ER psbp.209\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.209, main = "fitDiscrete model = \"ARD psbp.209\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.209, main = "fitDiscrete model = \"ARD l psbp.209\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.214 #######         
fit.geiger.ER.psbp.214 <- fitDiscrete(psbp.tree.prok,psbp.214, model = c("ER")) ## 
fit.geiger.ARD.psbp.214 <- fitDiscrete(psbp.tree.prok,psbp.214, model = c("ARD"))
fit.geiger.ERl.psbp.214 <- fitDiscrete(psbp.tree.prok,psbp.214, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.214 <- fitDiscrete(psbp.tree.prok,psbp.214, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.214, main = "fitDiscrete model = \"ER psbp.214\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.214, main = "fitDiscrete model = \"ER psbp.214\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.214, main = "fitDiscrete model = \"ARD psbp.214\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.214, main = "fitDiscrete model = \"ARD l psbp.214\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.301 #######                                                               
fit.geiger.ER.psbp.301 <- fitDiscrete(psbp.tree.prok,psbp.301, model = c("ER")) ## 
fit.geiger.ARD.psbp.301 <- fitDiscrete(psbp.tree.prok,psbp.301, model = c("ARD"))
fit.geiger.ERl.psbp.301 <- fitDiscrete(psbp.tree.prok,psbp.301, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.301 <- fitDiscrete(psbp.tree.prok,psbp.301, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.301, main = "fitDiscrete model = \"ER psbp.301\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.301, main = "fitDiscrete model = \"ER psbp.301\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.301, main = "fitDiscrete model = \"ARD psbp.301\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.301, main = "fitDiscrete model = \"ARD l psbp.301\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.307 #######

fit.geiger.ER.psbp.307 <- fitDiscrete(psbp.tree.prok,psbp.307, model = c("ER")) ## 
fit.geiger.ARD.psbp.307 <- fitDiscrete(psbp.tree.prok,psbp.307, model = c("ARD"))
fit.geiger.ERl.psbp.307 <- fitDiscrete(psbp.tree.prok,psbp.307, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.307 <- fitDiscrete(psbp.tree.prok,psbp.307, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.307, main = "fitDiscrete model = \"ER psbp.307\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.307, main = "fitDiscrete model = \"ER psbp.307\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.307, main = "fitDiscrete model = \"ARD psbp.307\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.307, main = "fitDiscrete model = \"ARD l psbp.307\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.342 #######

fit.geiger.ER.psbp.342 <- fitDiscrete(psbp.tree.prok,psbp.342, model = c("ER")) ## 
fit.geiger.ARD.psbp.342 <- fitDiscrete(psbp.tree.prok,psbp.342, model = c("ARD"))
fit.geiger.ERl.psbp.342 <- fitDiscrete(psbp.tree.prok,psbp.342, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.342 <- fitDiscrete(psbp.tree.prok,psbp.342, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.342, main = "fitDiscrete model = \"ER psbp.342\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.342, main = "fitDiscrete model = \"ER psbp.342\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.342, main = "fitDiscrete model = \"ARD psbp.342\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.342, main = "fitDiscrete model = \"ARD l psbp.342\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.378 #######

fit.geiger.ER.psbp.378 <- fitDiscrete(psbp.tree.prok,psbp.378, model = c("ER")) ## 
fit.geiger.ARD.psbp.378 <- fitDiscrete(psbp.tree.prok,psbp.378, model = c("ARD"))
fit.geiger.ERl.psbp.378 <- fitDiscrete(psbp.tree.prok,psbp.378, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.378 <- fitDiscrete(psbp.tree.prok,psbp.378, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.378, main = "fitDiscrete model = \"ER psbp.378\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.378, main = "fitDiscrete model = \"ER psbp.378\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.378, main = "fitDiscrete model = \"ARD psbp.378\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.378, main = "fitDiscrete model = \"ARD l psbp.378\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.379 #######

fit.geiger.ER.psbp.379 <- fitDiscrete(psbp.tree.prok,psbp.379, model = c("ER")) ## 
fit.geiger.ARD.psbp.379 <- fitDiscrete(psbp.tree.prok,psbp.379, model = c("ARD"))
fit.geiger.ERl.psbp.379 <- fitDiscrete(psbp.tree.prok,psbp.379, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.379 <- fitDiscrete(psbp.tree.prok,psbp.379, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.379, main = "fitDiscrete model = \"ER psbp.379\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.379, main = "fitDiscrete model = \"ER psbp.379\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.379, main = "fitDiscrete model = \"ARD psbp.379\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.379, main = "fitDiscrete model = \"ARD l psbp.379\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.380 #######

fit.geiger.ER.psbp.380 <- fitDiscrete(psbp.tree.prok,psbp.380, model = c("ER")) ## 
fit.geiger.ARD.psbp.380 <- fitDiscrete(psbp.tree.prok,psbp.380, model = c("ARD"))
fit.geiger.ERl.psbp.380 <- fitDiscrete(psbp.tree.prok,psbp.380, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.380 <- fitDiscrete(psbp.tree.prok,psbp.380, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.380, main = "fitDiscrete model = \"ER psbp.380\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.380, main = "fitDiscrete model = \"ER psbp.380\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.380, main = "fitDiscrete model = \"ARD psbp.380\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.380, main = "fitDiscrete model = \"ARD l psbp.380\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.384 #######

fit.geiger.ER.psbp.384 <- fitDiscrete(psbp.tree.prok,psbp.384, model = c("ER")) ## 
fit.geiger.ARD.psbp.384 <- fitDiscrete(psbp.tree.prok,psbp.384, model = c("ARD"))
fit.geiger.ERl.psbp.384 <- fitDiscrete(psbp.tree.prok,psbp.384, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.384 <- fitDiscrete(psbp.tree.prok,psbp.384, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.384, main = "fitDiscrete model = \"ER psbp.384\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.384, main = "fitDiscrete model = \"ER psbp.384\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.384, main = "fitDiscrete model = \"ARD psbp.384\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.384, main = "fitDiscrete model = \"ARD l psbp.384\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.385 #######

fit.geiger.ER.psbp.385 <- fitDiscrete(psbp.tree.prok,psbp.385, model = c("ER")) ## 
fit.geiger.ARD.psbp.385 <- fitDiscrete(psbp.tree.prok,psbp.385, model = c("ARD"))
fit.geiger.ERl.psbp.385 <- fitDiscrete(psbp.tree.prok,psbp.385, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.385 <- fitDiscrete(psbp.tree.prok,psbp.385, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.385, main = "fitDiscrete model = \"ER psbp.385\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.385, main = "fitDiscrete model = \"ER psbp.385\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.385, main = "fitDiscrete model = \"ARD psbp.385\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.385, main = "fitDiscrete model = \"ARD l psbp.385\"", show.zeros = FALSE, cex.traits = 1.5)

###### psbp.389 #######

fit.geiger.ER.psbp.389 <- fitDiscrete(psbp.tree.prok,psbp.389, model = c("ER")) ## 
fit.geiger.ARD.psbp.389 <- fitDiscrete(psbp.tree.prok,psbp.389, model = c("ARD"))
fit.geiger.ERl.psbp.389 <- fitDiscrete(psbp.tree.prok,psbp.389, model = c("ER"), transform = "lambda") ## 
fit.geiger.ARDl.psbp.389 <- fitDiscrete(psbp.tree.prok,psbp.389, model = c("ARD"), transform = "lambda") ## 
plot(fit.geiger.ER.psbp.389, main = "fitDiscrete model = \"ER psbp.389\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ERl.psbp.389, main = "fitDiscrete model = \"ER psbp.389\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARD.psbp.389, main = "fitDiscrete model = \"ARD psbp.389\"", show.zeros = FALSE, cex.traits = 0.9)
plot(fit.geiger.ARDl.psbp.389, main = "fitDiscrete model = \"ARD l psbp.389\"", show.zeros = FALSE, cex.traits = 1.5)

## All of these have low spontaneous mutation rates with little selection. I believe it is necessary to set a real root for the tree. except site 301, very strong rates both ways between Q and D!