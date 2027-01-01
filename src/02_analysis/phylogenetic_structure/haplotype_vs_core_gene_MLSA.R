library(ggplot2)
library(ggtree)
library(phangorn)
library(dplyr)
library(treeio)
library(ape)
library(viridis)
library(ggnewscale)

########################
# Load necessary files #
########################

# Meta file
#meta <- read.table('data/meta/meta_clade.csv', sep=',', header = T)
meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)

#clades <- read.table('data/meta/clades.csv', sep=',', header = T)

#meta <- merge(meta, clades)

# Concatenation of 4 Chr loci
chr.tree <- read.tree('data/tanglegram/chr.meta.unique.treefile')
chr.tree <- midpoint(chr.tree)

# Concatenation of 4 Sym loci
sym.tree <- read.tree('data/tanglegram/sym.meta.unique.treefile')
sym.tree <- midpoint(sym.tree)

# Core conserved 107 genes MLSA in the chromosome
chr.mlsa <- read.iqtree('data/core_genes_MLSA/CHR/filterPy.partition.rxml.treefile')

# Core conserved 21 genes MLSA in the symICEs
sym.mlsa <- read.iqtree('data/core_genes_MLSA/SYM/partitions.txt.treefile')

# Another Meta for assisting the function
symHapList = unique(meta$SYM_haplotype)

####################################
# Visualize both SYM and CHR trees #
####################################
chr.mlsa@phylo <- midpoint(chr.mlsa@phylo)
sym.mlsa@phylo <- midpoint(sym.mlsa@phylo)

# Need to update the tip-labels so that all tip labels have the same strain name formate, not the strain code
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '62-1')] <- '05LoS24R8_1'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '15-2')] <- '05LoS21R6_41'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == 'inoc4-2')] <- '05LoS21R5_36'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '17')] <- '05LoS21R1_14'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '48-1')] <- '05LoS25R5_28'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == 'inoc2')] <- '05LoS24R3_28'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == 'inoc1')] <- '05LoS24R3_29'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '21')] <- '05LoS21R3_23'

sym.mlsa@phylo$tip.label[which(sym.mlsa@phylo$tip.label == '3')] <- '05LoS23R5_4'
sym.mlsa@phylo$tip.label[which(sym.mlsa@phylo$tip.label == '2')] <- '05LoS24R3_28'
sym.mlsa@phylo$tip.label[which(sym.mlsa@phylo$tip.label == '1')] <- '05LoS24R3_29'


# check if tips from phylogeny are absent/mismatch from the meta file
for (i in chr.mlsa@phylo$tip.label){
  if (!(i %in% meta$Strain)){
    print(i)
  }
}

for (i in sym.mlsa@phylo$tip.label){
  if (!(i %in% meta$Strain)){
    print(i)
  }
}

# Drop tips that is too long and not in the meta
chr.mlsa <- drop.tip(chr.mlsa, c("19AcNV333.3.1", "19AcAm127.2.1"))
#chr.mlsa@phylo <- drop.tip(chr.mlsa@phylo, '19AcNV333.3.1')
#chr.mlsa@phylo <- drop.tip(chr.mlsa@phylo, '19AcAm127.2.1')

################################################################
# Subset meta file and create separate dataframe for histogram #
################################################################

meta_matrix <- meta[,c('Strain', 'Site', 'Host', 'CHR_haplotype', 'SYM_haplotype', 'ani.spp')]
meta_matrix$ani.spp <- as.character(meta_matrix$ani.spp)
rownames(meta_matrix) <- meta_matrix$Strain

CHR_dominance_list <- c('K1_R1_I1_G1', 'K1_R1_I3_G1', 'K1_R3_I1_G1', 'K1_R1_I6_G1', 'K18_R1_I1_G1', 'K21_R23_I55_G4')
SYM_dominance_list <- c('D12_A1_L1_Z1', 'D16_A14_L1_Z6', 'D53_A9_L7_Z3', 'D23_A21_L1_Z3', 'D8_A28_L17_Z3')

# Plot tree with associated matrix
meta_matrix.site <- as.data.frame(meta_matrix[,'Site'])
meta_matrix.host <- as.data.frame(meta_matrix[,'Host'])
meta_matrix.clade <- as.data.frame(meta_matrix[,'ani.spp'])


colnames(meta_matrix.site) <- 'Sample\nSite'
colnames(meta_matrix.host) <- 'Host'
colnames(meta_matrix.clade) <- 'ANI'
meta_matrix.clade$ANI <- as.character(meta_matrix.clade$ANI)

rownames(meta_matrix.site) <- rownames(meta_matrix)
rownames(meta_matrix.host) <- rownames(meta_matrix)
rownames(meta_matrix.clade) <- rownames(meta_matrix)

################################
#  Set color 
################################

locationcolors <- c("BMR"='#B03060', "UCR"='darkorange3', "MOT"="#CD1076", "SDM"="lightsalmon", "CLA"="dodgerblue",
                    "ANZ"="orange", "YUC"="deepskyblue", "WHT"="dodgerblue4", "GUA"="springgreen", "GP"="#FFD700",  
                    "PIS"="#A020F0", "HR"="burlywood1",  "BCR"="#6A5ACD", "SR"='#FF3020',  "SCI"="turquoise1", "MLR"="slategray1", "GOR"="#FF1493")

hostcolors <- species_colors <- c("A. heermannii"= "#E69F00",  "A. parviflorus"= "#56B4E9",  "A. strigosus"  = "#009E73",                    
                                  "A. americanus"= "#F0E442",   "A. argophyllus var. niveus"= "dodgerblue4",  "A. dendroideus var. dendroideus" = "#D55E00", 
                                  "A. glaber"= "#CC79A7", "A. grandiflorus var. grandiflorus"="turquoise1", "A. niveus"="#6A5ACD") 

######################################
# Ornamentation of the CHR MLSA tree #
######################################

ggtree(chr.mlsa) %<+% meta_matrix +
  geom_tippoint(aes(color=ani.spp)) +
  geom_tiplab(size = 2)


t1 <- ggtree(chr.mlsa) %<+% meta_matrix 
#t1 <- ggtree(chr.mlsa@phylo, layout='circular') %<+% meta_matrix 
  #geom_tippoint(aes(fill=Site), shape=21) +
  #geom_tiplab() +
  #ggplot2::xlim(0, 0.5)
t1$data$bootstrap <- '0'
t1$data[which(t1$data$SH_aLRT >= 80 & t1$data$UFboot  >= 95),]$bootstrap <- '1'

t1 <- t1 + geom_tree(aes(color=bootstrap == '1')) +
  scale_color_manual(name='Bootstrap', values=setNames( c('black', 'grey'), c(T,F)), guide = "none") +
  new_scale_color() +
  geom_tippoint(aes(subset=c(CHR_haplotype %in% CHR_dominance_list), color=CHR_haplotype)) +
  geom_treescale() +
  new_scale_fill()

t1_mat1 <- gheatmap(t1, meta_matrix.site, width=0.05, offset=0.015, colnames_angle=90, colnames_offset_y = 10,
                    colnames_position='top', custom_column_labels='Sampling\nSite') +
  scale_fill_manual(values=locationcolors, na.value = 'white', name="Locations") +
  new_scale_fill()

t1_mat1 <- gheatmap(t1_mat1, meta_matrix.host, width=0.05, offset=0.035, colnames_angle=90, colnames_offset_y = 10,
                    colnames_position='top', custom_column_labels='Host') +
  scale_fill_manual(values=hostcolors, na.value = 'white', name="Host") +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  vexpand(0.02) +
  new_scale_fill()

gheatmap(t1_mat1, meta_matrix.clade, width=0.05, offset=0.060, colnames_angle=90, colnames_offset_y = 10,
         colnames_position='top', custom_column_labels='Host') +
  #scale_fill_manual(values=hostcolors, na.value = 'white', name="Host") +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  vexpand(0.02) +
  new_scale_fill()


t1_mat1

ggsave("Results/core_chr_mlsa.pdf", width = 8, heigh = 12)

######################################
# Ornamentation of the SYM MLSA tree #
######################################

ggtree(sym.mlsa) %<+% meta +
  geom_tippoint(aes(color=sym.clade)) +
  geom_tiplab(size = 2) 


t2 <- ggtree(sym.mlsa) %<+% meta_matrix 
#geom_tippoint(aes(fill=Site), shape=21) +
#geom_tiplab() +
#ggplot2::xlim(0, 0.5)
t2$data$bootstrap <- '0'
t2$data[which(t2$data$SH_aLRT >= 70 & t2$data$UFboot  >= 70),]$bootstrap <- '1'

t2 <- t2 + geom_tree(aes(color=bootstrap == '1')) +
  scale_color_manual(name='Bootstrap', values=setNames( c('black', 'grey'), c(T,F)), guide = "none") +
  new_scale_color() +
  geom_tippoint(aes(subset=c(SYM_haplotype %in% SYM_dominance_list), color=SYM_haplotype)) +
  geom_treescale() +
  new_scale_fill()

t2

t2_mat1 <- gheatmap(t2, meta_matrix.site, width=0.05, offset=0.005, colnames_angle=90, colnames_offset_y = 10,
                    colnames_position='top', custom_column_labels='Sampling\nSite') +
  scale_fill_manual(values=locationcolors, na.value = 'white', name="Locations") +
  new_scale_fill()

t2_mat1 <- gheatmap(t2_mat1, meta_matrix.host, width=0.05, offset=0.008, colnames_angle=90,  colnames_offset_y = 10,
                    colnames_position='top', custom_column_labels='Host') +
  scale_fill_manual(values=hostcolors, na.value = 'white', name="Host") +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  new_scale_fill()

t2_mat1

ggsave("Results/core_sym_mlsa.pdf", width = 8, heigh = 12)


#######################
# Community phylogeny #
#######################

###################################
# Phylogenetic Diversity Estimate #
###################################

library(geiger)
library(ggtree)
library(phangorn)
library(ggplot2)

######################
# PD for cgMLSA tree #
######################

# Visualize the tree
t1 <- ggtree(chr.mlsa)  %<+%  meta
t2 <- t1 + geom_tippoint(aes(color=CHR.clade), size=2, show.legend=T) 
#t2 + geom_tiplab(aes(subset=(grepl('novel I', CHR.clade, fixed=T)==T)))

# PD for whole tree
sum(chr.mlsa@phylo$edge.length)

# PD for all sites
sites <- unique(meta$Site)
sites.pd <- data.frame(site = c('All'), pd=c(1.637928), N=c(chr.mlsa@phylo$Nnode), proportion = 1)

for (s in sites){
  meta.site <-  meta[which(meta$Site == s), ]
  rownames(meta.site) <- meta.site$Strain
  if (dim(meta.site)[1] > 1) {
    pruned.tree <- treedata(chr.mlsa@phylo, meta.site, warnings=F)$phy
    pd.site <- sum(pruned.tree$edge.length)
    proportion <- pd.site / 1.637928
    sites.pd[nrow(sites.pd)+1, ] <- c(s, as.numeric(pd.site), as.numeric(dim(meta.site)[1]), proportion)
  } else {
    sites.pd[nrow(sites.pd)+1, ] <- c(s, NA, NA, NA)
  }
}

sites.pd

p.pd <- ggplot(sites.pd, aes(x=site, y=as.numeric(proportion))) + 
  geom_bar(stat='identity') +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  ggtitle('Phylogenetic Diversity') +
  xlab('Sampling Site') + ylab('Faith\'s PD')

p.pd

# Increased sample size in each sampling sites do not increase PD
sites.pd <- sites.pd[-1,]
ggplot(sites.pd, aes(x=as.numeric(N), y=as.numeric(pd))) +
  geom_point() +
  geom_text(aes(label=site), nudge_y = 0.015, hjust = 0.5) +
  xlab("Ssmple size, N") + ylab('Relative PD') + ggtitle("Phylogenetic Diversity and Sample Size")

ggsave('Results/pd_n.pdf', width=8, height=8)

cor.test(as.numeric(sites.pd$N), as.numeric(sites.pd$pd), )

# statistics
mean(as.numeric(sites.pd[which(sites.pd$site %in% c('CLA', 'SDM', 'BMR') ),]$pd))
mean(as.numeric(sites.pd[which(sites.pd$site %in% c('PIS', 'ANZ', 'GP', 'SR') ),]$pd))



sites.pd[which(sites.pd$N < 30 ),]
mean(as.numeric(sites.pd[which(sites.pd$N < 30 ),]$pd))

#######################
# PD for symMLSA tree #
#######################

# Visualize the tree
t1 <- ggtree(sym.mlsa)  %<+%  meta
t2 <- t1 + geom_tippoint(aes(color=CHR.clade), size=2, show.legend=T) 
t2
#t2 + geom_tiplab(aes(subset=(grepl('novel I', CHR.clade, fixed=T)==T)))

# PD for whole tree
sum(sym.mlsa@phylo$edge.length)

# PD for all sites
sites <- unique(meta$Site)
sites.pd <- data.frame(site = c('All'), pd=c(0.6300315), N=c(sym.mlsa@phylo$Nnode))

for (s in sites){
  meta.site <-  meta[which(meta$Site == s), ]
  rownames(meta.site) <- meta.site$Strain
  if (dim(meta.site)[1] > 1) {
    pruned.tree <- treedata(sym.mlsa@phylo, meta.site, warnings=F)$phy
    pd.site <- sum(pruned.tree$edge.length)
    sites.pd[nrow(sites.pd)+1, ] <- c(s, as.numeric(pd.site), as.numeric(dim(meta.site)[1]))
  } else {
    sites.pd[nrow(sites.pd)+1, ] <- c(s, NA, NA)
  }
}

sites.pd

p.pd <- ggplot(sites.pd, aes(x=site, y=as.numeric(pd))) + 
  geom_bar(stat='identity') +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  ggtitle('Phylogenetic Diversity') +
  xlab('Sampling Site') + ylab('Faith\'s PD')

p.pd

# Increased sample size in each sampling sites do not increase PD
sites.pd <- sites.pd[-1,]
plot(sites.pd$N, sites.pd$pd)
cor.test(as.numeric(sites.pd$N), as.numeric(sites.pd$pd))

####################################################################
# Comparison of core genes MLSAS and 4-genes haplotype cophylogeny #
####################################################################

####################################
# Function to generate tanglegrams #
####################################

makeTanglegram <- function(chrHaplotype, title){   
  meta2 <- meta
  # Need to update the meta file so that no dominant CHR missed
  for (symhap in symHapList){
    if (chrHaplotype %in% meta[which(meta$SYM_haplotype == symhap), 'CHR_haplotype']){
      meta[which(meta$SYM_haplotype == symhap),]$CHR_haplotype = chrHaplotype
    }
  }
  # Attach meta with tree dataframe
  t1 <-ggtree(chr.tree)  %<+%  meta2[,2:28]
  t2 <- ggtree(sym.tree)  %<+%  meta[,2:28] 
  
  d1 <- t1$data
  d2 <- t2$data
  d1$tree <-'t1'
  d2$tree <-'t2'
  
  d2$x <- max(d2$x) - d2$x + max(d1$x) + 0.05
  pp <- t1 + geom_tree(data=d2)
  
  dd <- bind_rows(d1, d2) %>% 
    filter(isTip == TRUE)
  
  
  dd1 <- as.data.frame(dd) 

  
  dd1$dom <- 0
  dd1[which(dd1$CHR_haplotype == chrHaplotype),]$dom <- chrHaplotype
  
  # Tangleram for Haplotype "K1_R1_I1_G1"
  hap1_tree <- dd1[which(dd1$CHR_haplotype == chrHaplotype), c('label', 'x', 'y', 'tree')]
  hap1_tree.repeat <- hap1_tree[2:dim(hap1_tree)[1], ]
  hap1_tree.repeat$x <- hap1_tree[which(hap1_tree$tree == 't1'), 'x']
  hap1_tree.repeat$y <- hap1_tree[which(hap1_tree$tree == 't1'), 'y']
  hap1_tree <- rbind(hap1_tree, hap1_tree.repeat)
  pp + geom_line(aes(x, y, group=label), data=hap1_tree, color='grey') + 
    ggtitle(title)
}