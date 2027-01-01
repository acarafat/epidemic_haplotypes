################
# SNP analysis #
################
library("ggrepel")
library("adegenet")
library("ggplot2")
library('cluster')
library('ggnewscale')
# Load

chr.snp <- fasta2genlight('data/core_gene_alignments/chr_107_gene.aln.fasta', snpOnly=T)
sym.snp <- fasta2genlight('data/core_gene_alignments/sym_concat.fasta', snpOnly=T)
#meta <- read.table('data/meta/meta_all.csv', sep=',', header = T)
meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T) # use the updated meta with ani species

# Check if all name matchs
for (i in chr.snp$ind.names) {
  if (!(i %in% meta$Strain)){
    print(i)
  }
}

for (i in sym.snp$ind.names) {
  if (!(i %in% meta$Strain)){
    print(i)
  }
}
                   



chr.snp$pop = as.factor(meta[match(chr.snp$ind.names, meta$Strain),]$Site)
sym.snp$pop = as.factor(meta[match(sym.snp$ind.names, meta$Strain),]$Site)

#

locationcolors <- c("BMR"='#B03060', "UCR"='darkorange3', "MOT"="#CD1076", "SDM"="lightsalmon", "CLA"="dodgerblue",
                    "ANZ"="orange", "YUC"="deepskyblue", "WHT"="dodgerblue4", "GUA"="springgreen", "GP"="#FFD700",  
                    "PIS"="#A020F0", "HR"="burlywood1",  "BCR"="#6A5ACD", "SR"='#FF3020',  "SCI"="turquoise1", "MLR"="slategray1", "GOR"="#FF1493")

hostcolors <- species_colors <- c("A. heermannii"= "#E69F00",  "A. parviflorus"= "#56B4E9",  "A. strigosus"  = "#009E73",                    
                                  "A. americanus"= "#F0E442",   "A. argophyllus var. niveus"= "dodgerblue4",  "A. dendroideus var. dendroideus" = "#D55E00", 
                                  "A. glaber"= "#CC79A7", "A. grandiflorus var. grandiflorus"="turquoise1", "A. niveus"="#6A5ACD") 



# Heat map of genotype
#glPlot(chr.snp)
#glPlot(sym.snp)

# PCA
chr.pca <- glPca(chr.snp, nf=10)
sym.pca <- glPca(sym.snp, nf=10)

barplot(100*chr.pca$eig/sum(chr.pca$eig), main="Eigenvalues", col=heat.colors(length(chr.pca$eig)))
barplot(100*sym.pca$eig/sum(chr.pca$eig), main="Eigenvalues", col=heat.colors(length(sym.pca$eig)))

# fast plot
scatter(chr.pca, psi='bottomright')
scatter(sym.pca, psi='bottomright')

# chr detailed plot
chr.pca.dataset = as.data.frame(chr.pca$scores)
chr.pca.dataset$isolates = rownames(chr.pca.dataset)
chr.pca.dataset$pop = as.factor(meta[match(chr.snp$ind.names, meta$Strain),]$Site)
chr.pca.dataset$host = as.factor(meta[match(chr.snp$ind.names, meta$Strain),]$Host)

# Perform K-means clustering on the PCA scores (PC1 and PC2)
k <- 10  # Number of clusters, adjust as needed
set.seed(123)  # For reproducibility
cluster_result <- kmeans(chr.pca.dataset[, c("PC1", "PC2")], centers = k)

# Add cluster labels to chr.pca.dataset
chr.pca.dataset$Cluster <- as.factor(cluster_result$cluster)
chr.pca.dataset$pop <- factor(chr.pca.dataset$pop, 
                              levels = c('MLR', 'BMR', 'HR', 'BCR', 'PIS', 'GUA', 'SR', 'SCI', 'GP', 'SDM', 'CLA', 'GOR', 'UCR', "WHT", "YUC", 'MOT', "ANZ"))



ggplot(chr.pca.dataset, aes(PC1, PC2)) + 
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, color=Cluster),  alpha=0.3, arrow = arrow(length = unit(0.2, "cm")), show.legend=T) +
  #scale_fill_manual(values=hostcolors, na.value = 'white', name="Host") +
  new_scale_fill() +
  geom_point(shape=21, size=3, alpha=0.7, aes(fill=pop)) +
  scale_fill_manual(values=locationcolors, na.value = 'white', name="Sampling Site") #+
  #geom_text_repel(aes(label=pop), max.overlaps = 10)

ggplot(chr.pca.dataset, aes(PC1, PC2, fill=spp)) + 
  #stat_ellipse(aes(fill=Cluster), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2, show.legend = F) +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, alpha=0.3, color=spp), arrow = arrow(length = unit(0.2, "cm")), show.legend=F) +
  geom_point(shape=21, size=3, alpha=0.7) +
  geom_text_repel(aes(label=pop))

# sym detailed plot
sym.pca.dataset = as.data.frame(sym.pca$scores)
sym.pca.dataset$isolates = rownames(sym.pca.dataset)
sym.pca.dataset$pop = as.factor(meta[match(sym.snp$ind.names, meta$Strain),]$Site)
sym.pca.dataset$host = as.factor(meta[match(sym.snp$ind.names, meta$Strain),]$Host)

# Perform K-means clustering on the PCA scores (PC1 and PC2)
k <- 6  # Number of clusters, adjust as needed
cluster_result <- kmeans(sym.pca.dataset[, c("PC1", "PC2")], centers = k)

# Add cluster labels to chr.pca.dataset
sym.pca.dataset$Cluster <- as.factor(cluster_result$cluster)
sym.pca.dataset$pop <- factor(sym.pca.dataset$pop, 
                              levels = c('MLR', 'BMR', 'HR', 'BCR', 'PIS', 'GUA', 'SR', 'SCI', 'GP', 'SDM', 'CLA', 'GOR', 'UCR', "WHT", "YUC", 'MOT', "ANZ"))



ggplot(sym.pca.dataset, aes(PC1, PC2)) + 
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, color=host),  alpha=0.3, arrow = arrow(length = unit(0.2, "cm")), show.legend=T) +
  new_scale_fill() +
  geom_point(shape=21, size=3, alpha=0.7, aes(fill=pop)) +
  scale_fill_manual(values=locationcolors, na.value = 'white', name="Sampling Site")


ggplot(sym.pca.dataset, aes(PC1, PC2, fill=spp)) + 
  #stat_ellipse(aes(fill=Cluster), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2, show.legend = F) +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, alpha=0.3, color=pop), arrow = arrow(length = unit(0.2, "cm")), show.legend=F) +
  geom_point(shape=21, size=3, alpha=0.7, aes(fill=spp)) 
  

ggplot(sym.pca.dataset, aes(PC1, PC2, color = pop)) + 
  #stat_ellipse(aes(fill = Cluster), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2, show.legend = FALSE) +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2, alpha = 0.3, color = pop), arrow = arrow(length = unit(0.2, "cm")), show.legend = FALSE) +
  geom_point(shape = 21, size = 3, alpha = 0.7, aes(fill = pop)) #+


  #scale_color_identity() #+  # Ensures that the color scale is not changed for segments
  #labs(x = "PC1", y = "PC2") +
  #theme_minimal()

#####################
# MSA visualization #
#####################

chr.A <- chr.pca.dataset[which(chr.pca.dataset$PC2 > 10), ]$isolates
chr.B <- chr.pca.dataset[which(chr.pca.dataset$PC1 > 10), ]$isolates
#chr.C <- chr.pca.dataset[which(chr.pca.dataset$PC2 < 0 & chr.pca.dataset$PC1 > 0), ]$isolates
chr.grad <- chr.pca.dataset[which(chr.pca.dataset$PC2 < 0), ]$isolates

sym.A <- sym.pca.dataset[which(sym.pca.dataset$PC1 < -5), ]$isolates
sym.B <- sym.pca.dataset[which(sym.pca.dataset$PC1 > 5 & sym.pca.dataset$PC2 > -4), ]$isolates
sym.C <- sym.pca.dataset[which(sym.pca.dataset$PC1 > 5 & sym.pca.dataset$PC2 < -4), ]$isolates
sym.grad <- sym.pca.dataset[which(sym.pca.dataset$PC2 > 0), ]$isolates

clades <- meta[,c('Strain','Host')]

clades$chr.clade <- NA
clades$sym.clade <- NA

clades[which(clades$Strain %in% chr.A),]$chr.clade <- "A"
clades[which(clades$Strain %in% chr.B),]$chr.clade <- "B"
clades[which(clades$Strain %in% chr.C),]$chr.clade <- "C"
clades[which(clades$Strain %in% chr.D),]$chr.clade <- "D"
clades[which(clades$Strain %in% chr.E),]$chr.clade <- "E"
#clades[which(clades$Strain %in% chr.grad),]$chr.clade <- "grad"

clades[which(clades$Strain %in% sym.A),]$sym.clade <- "A"
clades[which(clades$Strain %in% sym.B),]$sym.clade <- "B"
clades[which(clades$Strain %in% sym.C),]$sym.clade <- "C"
clades[which(clades$Strain %in% sym.grad),]$sym.clade <- "grad"

write.csv(clades, "data/meta/clades.csv", row.names = F, quote = F)

#######
# MSN #
#######
library(poppr)
library(igraph)
library(ape)

chr.popdataset <- read.dna('data/core_gene_alignments/chr_107_gene.aln.fasta', format = "fasta")
chr.popdataset.gi0 <- DNAbin2genind(chr.popdataset)


#meta <- read.table('data/meta/meta_all.csv', sep=',', header = T)
meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)
canariense <- meta[which(meta$ani.spp == 2),]$Strain
not_canariense <- meta[which(meta$ani.spp != 2),]$Strain

# Subset here:
#chr.popdataset.gi <- chr.popdataset.gi0[which(indNames(chr.popdataset.gi0) %in% chr.grad), ]
chr.popdataset.gi <- chr.popdataset.gi0[which(indNames(chr.popdataset.gi0) %in% canariense), ] # subset based on B. canariense vs rest


#meta$cluster <- NA
#meta[which(meta$Strain %in% chr.A),]$cluster <- "A"
#meta[which(meta$Strain %in% chr.B),]$cluster <- "B"
#meta[which(meta$Strain %in% chr.grad),]$cluster <- "C"

##fixing strain names to match the fasta file
meta <- meta[meta$Strain %in% indNames(chr.popdataset.gi), ]
mat <- match(indNames(chr.popdataset.gi), meta$Strain)
meta <- meta[mat, ]

strata(chr.popdataset.gi) <- meta[, c('Site',   'Host')]

locationcolors

setPop(chr.popdataset.gi) <- ~ Host

chr.popdataset.gi_sub <- popsub(chr.popdataset.gi, exclude = character(0))
chr.popdataset.gi_dist <- diss.dist(chr.popdataset.gi_sub, percent = FALSE, mat = FALSE)

min_span_net <- poppr.msn(chr.popdataset.gi_sub, chr.popdataset.gi_dist, 
                          showplot = FALSE, include.ties = TRUE)

the_edges <- E(min_span_net$graph)$weight


pdf("Results/msn_canariense_host.pdf", width=10, height=10)
set.seed(69)
plot_poppr_msn(
  chr.popdataset.gi,
  poppr_msn = min_span_net,
  palette = hostcolors, #locationcolors, hostcolors,
  mlg = F,
  quantiles = FALSE,
  wscale = FALSE,
  layfun = layout_with_lgl,  #layout_with_kk, #layout_with_fr,
  nodescale = 30,
  edge.label = the_edges,
  edge.label.font = 2,
  edge.label.cex = 1,
  edge.lable.family = "Helvetica",
  edge.label.color = "blue",
  inds = '' #MLG
)


dev.off()




#############
# Sym Groups#
#############

sym.popdataset <- read.dna('data/core_gene_alignments/sym_concat.fasta', format = "fasta")
sym.popdataset.gi0 <- DNAbin2genind(sym.popdataset)


meta <- read.table('data/meta/meta_ncbi_ani.csv', sep=',', header = T)
canariense <- meta[which(meta$ani.spp == 2),]$Strain
not_canariense <- meta[which(meta$ani.spp != 2),]$Strain



# Subset here:
#sym.popdataset.gi <- sym.popdataset.gi0[which(indNames(sym.popdataset.gi0) %in% sym.grad), ]
sym.popdataset.gi <- sym.popdataset.gi0[which(indNames(sym.popdataset.gi0) %in% not_canariense), ]

#meta <- read.table('data/meta/meta_all.csv', sep=',', header = T)

#meta$cluster <- NA
#meta[which(meta$Strain %in% chr.A),]$cluster <- "A"
#meta[which(meta$Strain %in% chr.B),]$cluster <- "B"
#meta[which(meta$Strain %in% chr.grad),]$cluster <- "C"

##fixing strain names to match the fasta file
meta <- meta[meta$Strain %in% indNames(sym.popdataset.gi), ]
mat <- match(indNames(sym.popdataset.gi), meta$Strain)
meta <- meta[mat, ]

strata(sym.popdataset.gi) <- meta[, c('Site',   'Host')]

setPop(sym.popdataset.gi) <- ~ Host

sym.popdataset.gi_sub <- popsub(sym.popdataset.gi, exclude = character(0))
sym.popdataset.gi_dist <- diss.dist(sym.popdataset.gi_sub, percent = FALSE, mat = FALSE)

min_span_net <- poppr.msn(sym.popdataset.gi_sub, sym.popdataset.gi_dist, 
                          showplot = FALSE, include.ties = TRUE)

the_edges <- E(min_span_net$graph)$weight

pdf("Results/msn_sym_other_host.pdf", width=10, height=10)
set.seed(69)
plot_poppr_msn(
  sym.popdataset.gi,
  poppr_msn = min_span_net,
  palette = hostcolors,  # hostcolors, locationcolors,
  mlg = F,
  quantiles = FALSE,
  wscale = FALSE,
  layfun = layout_with_lgl,  #layout_with_kk, #layout_with_fr,
  nodescale = 30,
  edge.label = the_edges,
  edge.label.font = 2,
  edge.label.cex = 1,
  edge.lable.family = "Helvetica",
  edge.label.color = "blue",
  inds = ''
)


dev.off()

#################
# Fst analysis #
################

library("hierfstat")


chr.snp <- fasta2DNAbin('data/core_gene_alignments/chr_107_gene.aln.fasta', snpOnly=T)
sym.snp <- fasta2DNAbin('data/core_gene_alignments/sym_concat.fasta', snpOnly=T)
meta <- read.table('data/meta/meta_all.csv', sep=',', header = T)

chr.obj = DNAbin2genind(chr.snp)

chr.obj$pop = as.factor(meta[match(rownames(chr.obj$tab), meta$Strain),]$Site)

chr.obj.pop = genind2genpop(chr.obj)

wc(chr.obj, diploid=F)

basic.stats(chr.obj, diploid=F)

# Unsupervised learning
grp <- find.clusters(obj, max.n.clust=10, n.pca=20, choose.n.clust=F)
dapc1 = dapc(obj, grp$grp, n.pca=20, n.da = 6)
scatter(dapc1)

# Convert gnind to hierfstat format
obj.hf = genind2hierfstat(chr.obj)

# Fst estimation
fst.nei = genet.dist(obj.hf, method='Nei87', diploid=F)
fst.nei

genet.dist(obj.hf, method='Nei87', diploid=F)
genet.dist(obj.hf, method='Dch', diploid=F)
pairwise.neifst(obj.hf,diploid=F)

plot(fst.nei)

bs = basic.stats(obj, diploid=F)
boxplot(bs$perloc[,1:3])

barplot(betas(obj)$betaiovl)

#
# SYM 
#
sym.obj = DNAbin2genind(sym.snp)

sym.obj$pop = as.factor(meta[match(rownames(sym.obj$tab), meta$Strain),]$Site)

sym.obj.pop = genind2genpop(sym.obj)

obj.hf = genind2hierfstat(sym.obj)

# Fst estimation
fst.nei = genet.dist(obj.hf, method='Nei87', diploid=F)
fst.nei



