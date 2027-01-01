#####################
# Epidemic Genotype #
#####################

#####################################
# Plotting final tree with outgroup #
#####################################

# Dec 19, 2022

library(ggtree)
library(ggplot2)
library(phangorn)
library(ggnewscale)
library(treeio)
library(viridis)
library(dplyr)
library(tidyr)


# Run from the repository root

locationcolors <- c("BMR"='#B03060', "UCR"='darkorange3', "MOT"="#CD1076", "SDM"="lightsalmon", "CLA"="dodgerblue",
                    "ANZ"="orange", "YUC"="deepskyblue", "WHT"="dodgerblue4", "GUA"="springgreen", "GP"="#FFD700",  
                    "PIS"="#A020F0", "HR"="burlywood1",  "BCR"="#6A5ACD", "SR"='#FF3020',  "SCI"="turquoise1", "MLR"="slategray1", "GOR"="#FF1493")

hostcolors <- species_colors <- c("A. heermannii"= "#E69F00",  "A. parviflorus"= "#56B4E9",  "A. strigosus"  = "#009E73",                    
                                  "A. americanus"= "#F0E442",   "A. argophyllus var. niveus"= "dodgerblue4",  "A. dendroideus var. dendroideus" = "#D55E00", 
                                  "A. glaber"= "#CC79A7", "A. grandiflorus var. grandiflorus"="turquoise1", "A. niveus"="#6A5ACD") 

chr.tree <- read.iqtree('data/tree/chr.concatenated.partitions.rxml.treefile')

#chr.tree <- read.iqtree('data/tanglegram/chr.meta.unique.treefile')
chr.tree@phylo <- midpoint(chr.tree@phylo)

# anotate tree figures to visualize the other meta information
#meta <- read.table('data/tree/meta_clade_ncbi.csv', sep=',', header=T)
#meta <- read.table('data/meta/meta_clade.csv', sep=',', header = T)
meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)


# check if tips from phylogeny are absent/mismatch from the meta file
for (i in chr.tree@phylo$tip.label){
  if (!(i %in% meta$Strain)){
    print(i)
  }
}

# associated matrix
meta_matrix <- meta[,c('Strain', 'Site', 'Host', 'ani.spp', 'taxonomy')]
rownames(meta_matrix) <- meta_matrix$Strain
meta_matrix <- meta_matrix[,-1]
#meta_matrix[which(meta_matrix$Source != 'NCBI'),]$Source 
head(meta_matrix)
# - Show bootstrap value, need a way to incorporate sym.tree$node.label
# - Add Site+Host info

# Ornamentation of the tree
t1 <- ggtree(chr.tree) %<+% meta

#geom_tippoint(aes(color = Site)) #+
#geom_tiplab(aes(label=SYM_haplotype), size=1, check.overlap=T) 

# Plot tree with associated matrix
meta_matrix.site <- as.data.frame(meta_matrix[,'Site'])
meta_matrix.host <- as.data.frame(meta_matrix[,'Host'])
meta_matrix.clade <- as.data.frame(meta_matrix[,'ani.spp'])
meta_matrix.source <- as.data.frame(meta_matrix[,'Source'])

colnames(meta_matrix.site) <- 'Sample\nSite'
colnames(meta_matrix.host) <- 'Host'
colnames(meta_matrix.clade) <- 'ANI'
colnames(meta_matrix.source) <- 'Source'

rownames(meta_matrix.site) <- rownames(meta_matrix)
rownames(meta_matrix.host) <- rownames(meta_matrix)
rownames(meta_matrix.clade) <- rownames(meta_matrix)
rownames(meta_matrix.source) <- rownames(meta_matrix)

# Long tree for saving into a PDF

t1 <- ggtree(chr.tree) %<+% meta
t1$data$bootstrap <- '0'
t1$data[which(t1$data$SH_aLRT >= 80 & t1$data$UFboot  >= 95),]$bootstrap <- '1'

#t1_tips <- t1 + geom_tree(aes(color=bootstrap == '1')) +
#  scale_color_manual(name='Bootstrap', values=setNames( c('black', 'grey'), c(T,F)), guide = "none") +
#  geom_tippoint(aes(fill=as.character(ani.spp)), shape=21, name='ANI cluster') + 
#  #geom_tiplab(align = T, linetype = "dotted", linesize = 0.1, size=2.5, hjust = -0.1) +
#  new_scale_fill()

t1_tips <- t1 + 
  geom_tree(aes(color = bootstrap == '1')) +
  scale_color_manual(values = c('TRUE' = 'black', 'FALSE' = 'grey'), guide = "none") +
  #geom_tippoint(aes(fill = as.character(ani.spp)), shape = 21, stroke=0) +
  geom_tippoint(
    aes(fill = factor(ani.spp, levels = sort(unique(as.numeric(ani.spp))))), shape = 21, stroke = 0) +
  # Set the NA value to 'transparent' or NA here
  scale_fill_discrete(na.value = "transparent", name = "ANI cluster") +   new_scale_fill()

t1_tips + geom_tiplab(aes(label=ani.spp))

t1_mat1 <- gheatmap2(t1_tips, meta_matrix.site, width=0.05, offset=0.015, colnames_angle=90, 
                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Sampling\nSite') +
  scale_fill_manual(values=locationcolors, na.value = 'white', name="Sampling Site") +
  #scale_fill_viridis_d(option="A", name="Sample\nSite (population)") +
  new_scale_fill()

t1_mat1 <- gheatmap2(t1_mat1, meta_matrix.host, width=0.05, offset=0.025,colnames_angle=90,
                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Host') +
  scale_fill_manual(values=hostcolors, na.value = 'white', name="Host") +
  #scale_fill_viridis_d(option="C", name="Host") +
  scale_y_continuous(expand=c(0.03, 0.3))


#t1_mat1 <- gheatmap2(t1_mat1, meta_matrix.clade, width=0.05, offset=0.035, colnames_angle=90,
#         colnames_offset_y=10, colnames_position='top', custom_column_labels='Clade') +
#  scale_fill_viridis_d(option="B", name="Clade") +
#  scale_y_continuous(expand=c(0.03, 0.3)) + 
#  new_scale_fill()

#t1_mat1 <- gheatmap(t1_mat1, meta_matrix.host, width=0.05, offset=0.035,colnames_angle=90,
#                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Host') +
#  scale_fill_viridis_d(option="C", name="Host") +
#  scale_y_continuous(expand=c(0.03, 0.3))

t_mat1 <- t1_mat1 + theme(legend.key.size = unit(1,"line"))

t_mat1 + geom_treescale()

# Plot tree for CHR 
pdf(file = "Results/mlsa_4gene_v2.chr.pdf",   # The directory you want to save the file in
    width = 12, # The width of the plot in inches
    height = 16) # The height of the plot in inches

t_mat1 + geom_treescale()
dev.off()


#  Sym Tree without the tiplabs
sym.mlsa <- read.iqtree("data/tree/sym.concatenated.partitions.rxml.treefile")
#sym.mlsa <- read.iqtree('data/core_genes_MLSA/SYM/partitions.txt.treefile')
#sym.mlsa <- read.iqtree('data/tanglegram/sym.meta.unique.treefile')

sym.mlsa@phylo

drop_list <- c()

for ( i in sym.mlsa@phylo$tip.label){
  if (!(i %in% meta$Strain)){
    drop_list <- c(i, drop_list)
  } else if ( is.na(meta[which(meta$Strain == i),]$Host) ) {
    drop_list <- c(i, drop_list)
  }
}

sym.mlsa <- drop.tip(sym.mlsa, drop_list)
sym.mlsa@phylo <- midpoint(sym.mlsa@phylo)

t1 <- ggtree(sym.mlsa) %<+% meta
t1$data$bootstrap <- '0'
t1$data[which(t1$data$SH_aLRT >= 80 & t1$data$UFboot  >= 95),]$bootstrap <- '1'

SYM_dominance_list <- c('D12_A1_L1_Z1', 'D16_A14_L1_Z6', 'D53_A9_L7_Z3', 'D23_A21_L1_Z3', 'D8_A28_L17_Z3')

t1_tips <- t1 + geom_tree(aes(color=bootstrap == '1')) +
  scale_color_manual(name='Bootstrap', values=setNames( c('black', 'grey'), c(T,F)), guide = "none") +
  new_scale_color() +
  #geom_tippoint(aes(fill=as.character(ani.spp)), shape=21) + 
  geom_tippoint(aes(x=x+0.005, subset=c(SYM_haplotype %in% SYM_dominance_list), color=SYM_haplotype)) +
  # Set the NA value to 'transparent' or NA here
  scale_fill_discrete(na.value = "transparent", name = "ANI cluster") +   new_scale_fill()


t1_mat1 <- gheatmap2(t1_tips, meta_matrix.site, width=0.05, offset=0.015, colnames_angle=90, 
                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Sampling\nSite') +
  #scale_fill_viridis_d(option="A", name="Sample\nSite (population)") +
  scale_fill_manual(values=locationcolors, na.value = 'white', name="Sampling Site") +
  new_scale_fill()

t1_mat1 <- gheatmap2(t1_mat1, meta_matrix.host, width=0.05, offset=0.020, colnames_angle=90,
                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Host') +
  #scale_fill_viridis_d(option="B", name="Clade") +
  scale_fill_manual(values=hostcolors, na.value = 'white', name="Host") +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  new_scale_fill()

#t1_mat1 <- gheatmap(t1_mat1,meta_matrix.clade, meta_matrix.host, width=0.05, offset=0.035,colnames_angle=90,
#                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Host') +
#  scale_fill_viridis_d(option="C", name="Host") +
#  scale_y_continuous(expand=c(0.03, 0.3))

t_mat1 <- t1_mat1 + theme(legend.key.size = unit(1,"line"))

t_mat1 + geom_treescale() #+ 
  geom_tiplab(aes(subset = label %in% check_list), size = 3, color="blue")

ggsave('Results/sym_cg_tree_host_site.pdf', width = 16, height = 16)

check_list <- c("19AcS142.2.1", "05LoS21R6_43", "11LoS33_4", "19AcS213.4.1", "19AcS5.1.1", "19AcGLB197.3.1",
                "19AcGLB10.2.1","19AcGLB196.3.1", "19AcGLBFCO1.1.1", "19AcAm129.2.1", "19AcAm211.3.1",
                "19AcAm206.2.1", "19AcAM288.1.1", "19AcAM304.3.1", "19AcAm128.2.1", "19AcPa284.3.1",
                "19AcPa151.1.1", "19AcPa177.1.1", "19AcPa173.2.1")


for (i in check_list){
  if (!(i %in% sym.mlsa@phylo$tip.label)){
    print(i)
  }
}


pdf(file = "Results/mlsa_4gene.v2.sym.pdf",   # The directory you want to save the file in
    width = 12, # The width of the plot in inches
    height = 16) # The height of the plot in inches

t_mat1 + geom_treescale()
dev.off()


# Circular tree
t1 <- ggtree(chr.tree, layout="fan") %<+% meta
t1$data$bootstrap <- '0'
t1$data[which(t1$data$SH_aLRT >= 70 & t1$data$UFboot  >= 70),]$bootstrap <- '1'

t1_tips <- t1 + geom_tree(aes(color=bootstrap == '1')) +
  scale_color_manual(name='Bootstrap', values=setNames( c('black', 'grey'), c(T,F)), guide = "none") +
  geom_tippoint(aes(fill=Source), shape=21) + 
  new_scale_fill() + geom_treescale(x=0.32, y=310, offset=5)  


t1_mat1 <- gheatmap(t1_tips, meta_matrix.site, width=0.1, offset=0.0, colnames_angle=80, 
                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Site') +
  scale_fill_viridis_d(option="A", name="Sample\nSite (population)") +
  new_scale_fill()

t1_mat1 <- gheatmap(t1_mat1, meta_matrix.clade, width=0.1, offset=0.02, colnames_angle=80,
                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Clade') +
  scale_fill_viridis_d(option="H", name="Clade") +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  new_scale_fill()

t1_mat1 <- gheatmap(t1_mat1, meta_matrix.host, width=0.1, offset=0.04,colnames_angle=80,
                    colnames_offset_y=10, colnames_position='top', custom_column_labels='Host') +
  scale_fill_viridis_d(option="G", name="Host") +
  scale_y_continuous(expand=c(0.03, 0.3))

t_mat1 <- t1_mat1 + theme(legend.key.size = unit(1,"line"))
t_mat1 


#########################
# Tree with ref strains #
#########################

chr.tree <- read.iqtree('data/taxonomy/with_ncbi.partition.raxml.treefile.tree')


# check if all genomes were included in ANI analysis 
drop_tips <- c()

for (i in chr.tree@phylo$tip.label) {
  if (!(i %in% meta.ani[which(meta.ani$species != 'NA'),]$Strain )) {
    drop_tips <- c(drop_tips, i)
  }
}

chr.tree <- drop.tip(chr.tree, drop_tips)
chr.tree@phylo <- midpoint(chr.tree@phylo)

meta <- read.table('data/meta/meta_clade.csv', sep=',', header = T)
ani <- read.table('data/taxonomy/combinedani.tab.table.out.sorted.withspecies.tsv', header=T)
ani.spp <- ani[, c("strain1", "species")]

meta.ani <- merge(meta, ani.spp, by.x = "Strain", by.y='strain1', all=T)
meta.ani$species <- as.character(meta.ani$species)


#write.csv(meta.ani, 'data/meta/meta_ncbi_ani.csv', row.names = F, quote = F)

(t <- ggtree(chr.tree, layout='circular', size=.2) %<+% meta.ani +
  geom_tippoint(aes(color=factor(species, levels = sort(unique(as.numeric(species)))), x=x+ 0.0005), show.legend = F, stroke=0) +
  scale_color_discrete(na.value = "transparent", name = "ANI cluster") +
  geom_tiplab(size=3, align = T, linetype=NA) +
  geom_treescale() +
  vexpand(0.01)  + hexpand(0.05)
)



t@data$bootstrap <- '0'
t@data[which(t$data$SH_aLRT >= 80 & t$data$UFboot  >= 95),]$bootstrap <- '1'

t + new_scale_color() +
  geom_tree(aes(color=bootstrap == '1')) +
  scale_color_manual(name='Bootstrap', values=setNames( c('black', 'grey70'), c(T,F)), guide = "none")



ggsave('Results/taxonomy_tree_ani.v2.pdf', width = 18, height = 20)




epidemic <- c("K1_R1_I1_G1", "K1_R1_I3_G1", "K1_R3_I1_G1")
meta.ani$dominant <- NA
meta.ani[which(meta.ani$CHR_haplotype == "K1_R1_I1_G1"),]$dominant <- '"K1_R1_I1_G1'
meta.ani[which(meta.ani$CHR_haplotype == "K1_R1_I3_G1"),]$dominant <- '"K1_R1_I3_G1'
meta.ani[which(meta.ani$CHR_haplotype == "K1_R3_I1_G1"),]$dominant <- '"K1_R3_I1_G1'

ggtree(chr.tree, layout='circular', size=.2) %<+% meta.ani +
  geom_tippoint(aes(color=species, x=x+ 0.0005), show.legend=F) +
  geom_tiplab(aes(label=dominant), size=2)



# Getting maximum distance 
chr.tree <- read.iqtree('data/taxonomy/with_ncbi.partition.raxml.treefile.tree')
chr.mlsa@phylo <- midpoint(chr.tree@phylo)

meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)



chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '62-1')] <- '05LoS24R8_1'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '15-2')] <- '05LoS21R6_41'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == 'inoc4-2')] <- '05LoS21R5_36'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '17')] <- '05LoS21R1_14'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '48-1')] <- '05LoS25R5_28'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == 'inoc2')] <- '05LoS24R3_28'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == 'inoc1')] <- '05LoS24R3_29'
chr.mlsa@phylo$tip.label[which(chr.mlsa@phylo$tip.label == '21')] <- '05LoS21R3_23'

# check if tips from phylogeny are absent/mismatch from the meta file

drop_list <- c()
for (i in chr.mlsa@phylo$tip.label){
  if (!(i %in% meta$Strain)){
    drop_list <- c(i, drop_list)
  } else if (startsWith(i, "B_")){
    drop_list <- c(i, drop_list)
  } else if (is.na(meta[which(meta$Strain == i),]$ani.spp)){
    drop_list <- c(i, drop_list)
  } else if (is.na(meta[which(meta$Strain == i),]$Host)){
    drop_list <- c(i, drop_list)
  }
}

chr.mlsa <- drop.tip(chr.mlsa, drop_list)



meta_matrix <- meta[,c('Strain', 'Site', 'Host', 'CHR_haplotype', 'SYM_haplotype', 'ani.spp')]
meta_matrix$ani.spp <- as.character(meta_matrix$ani.spp)
rownames(meta_matrix) <- meta_matrix$Strain

CHR_dominance_list <- c('K1_R1_I1_G1', 'K1_R1_I3_G1', 'K1_R3_I1_G1', 'K1_R1_I6_G1', 'K18_R1_I1_G1', 'K21_R23_I55_G4')
SYM_dominance_list <- c('D12_A1_L1_Z1', 'D16_A14_L1_Z6', 'D53_A9_L7_Z3', 'D23_A21_L1_Z3', 'D8_A28_L17_Z3')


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

ggtree(chr.mlsa) %<+% meta_matrix +
  geom_tippoint(aes(color=ani.spp)) +
  geom_tiplab(size = 2)

t1 <- ggtree(chr.mlsa) %<+% meta_matrix #+
  #geom_tiplab(size=2, aes(x=x+0.01))

t1$data$bootstrap <- '0'
t1$data[which(t1$data$SH_aLRT >= 80 & t1$data$UFboot  >= 95),]$bootstrap <- '1'

t2 <- t1 + geom_tree(aes(color=bootstrap == '1')) +
  scale_color_manual(name='Bootstrap', values=setNames( c('black', 'grey'), c(T,F)), guide = "none") +
  new_scale_color() +
  geom_tippoint(aes(x=x+0.005, subset=c(CHR_haplotype %in% CHR_dominance_list), color=CHR_haplotype)) +
  geom_treescale() +
  new_scale_fill()

t2

t1_mat1 <- gheatmap(t2, meta_matrix.site, width=0.05, offset=0.015, colnames_angle=90, colnames_offset_y = 10,
                    colnames_position='top', custom_column_labels='Sampling\nSite') +
  scale_fill_manual(values=locationcolors, na.value = 'white', name="Locations") +
  new_scale_fill()

t1_mat1 <- gheatmap(t1_mat1, meta_matrix.host, width=0.05, offset=0.035, colnames_angle=90, colnames_offset_y = 10,
                    colnames_position='top', custom_column_labels='Host') +
  scale_fill_manual(values=hostcolors, na.value = 'white', name="Host") +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  vexpand(0.02) +
  new_scale_fill()

t1_mat2 <- gheatmap(t1_mat1, meta_matrix.clade, width=0.05, offset=0.060, colnames_angle=90, colnames_offset_y = 10,
         colnames_position='top', custom_column_labels='ANI') +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  vexpand(0.02) +
  new_scale_fill()


baps <- read.csv('data/rhierbaps_df.csv')
head(baps)

for (i in chr.mlsa@phylo$tip.label){
  if (!(i %in% baps$Isolate)){
    print(i)
  }
}



baps.meta <- as.data.frame(baps[,c('level.1')])
row.names(baps.meta) <- baps$Isolate
colnames(baps.meta) <- c('Cluster')
baps.meta$Cluster <- as.character(baps.meta$Cluster)


gheatmap(t1_mat2, baps.meta, width=0.025, offset=0.080, colnames_angle=90, 
         colnames_offset_y = 10, colnames_position='top') +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  vexpand(0.02) +
  new_scale_fill()


ggsave('Results/cg_mlsa_ani_baps.pdf', width = 16, height = 16)


# Another way to visualize
library(dplyr)
library(tidyr)
library(ggnewscale)


baps.wide <- baps %>%
  distinct(Isolate, level.1, level.2) %>% 
  mutate(
    Cluster = as.character(level.1),
    Sub_cluster = as.character(level.2),
    Presence = "Present"
  ) %>%
  pivot_wider(
    id_cols = c(Isolate, Cluster), 
    names_from = Sub_cluster, 
    values_from = Presence, 
    values_fill = "Absent",    
    values_fn = ~first(.x)     
  ) %>%
  as.data.frame()

row.names(baps.wide) <- baps.wide$Isolate
baps.wide$Isolate <- NULL

df_cluster <- baps.wide[, "Cluster", drop = FALSE]
df_subclusters <- baps.wide[, !colnames(baps.wide) %in% "Cluster", drop = FALSE]

t1_mat3 <- gheatmap(t1_mat2, df_cluster, width=0.05, offset=0.080, 
               colnames_angle=90, colnames_offset_y = 10, colnames_position='top') +
  scale_y_continuous(expand=c(0.03, 0.3)) + 
  vexpand(0.02) +
  new_scale_fill() 

# 6. Add the nested Sub-clusters presence/absence heatmap next to it
gheatmap(t1_mat3, df_subclusters, width=0.3, offset=0.15, 
               colnames_angle=90, colnames_offset_y = 10, colnames_position='top') +
  scale_fill_manual(name = "Sub-cluster", 
                    values = c("Present" = "black", "Absent" = "white")) 

