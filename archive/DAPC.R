############################################
# Identifying genetic clusters 
##########################################
library(ape)        # for DNA alignment and distance calculation
library(phangorn)   # additional phylogenetics functions
library(pheatmap)   # for nice heatmaps
library(ggplot2)  
library(igraph)
library(adegenet)


chr.snp <- read.dna('data/core_gene_alignments/chr_107_gene.aln.fasta', format="fasta")
sym.snp <- fasta2genlight('data/core_gene_alignments/sym_concat.fasta', snpOnly=T)
#snippy.snp <- fasta2genlight('data/gubbins/gubbins_out.filtered_polymorphic_sites.fasta', snpOnly=T)
snippy.snp <- fasta2genlight('data/gubbins/core.aln', snpOnly=T)


# Pairwise genetic distance matrix
dist_mat <- dist.dna(alignment, model = "TN93")
dist_matrix <- as.matrix(dist_mat)

pheatmap(dist_matrix, clustering_method = "complete", 
         main = "Pairwise Distance Heatmap")

# Clustered heatmap (with dendrograms)
pheatmap(dist_matrix,
         clustering_distance_rows = dist_mat,
         clustering_distance_cols = dist_mat,
         clustering_method = "complete",
         main = "Clustered Heatmap of Pairwise Distances"
         )
##############################
# Calculate hamming distance #
##############################
chr.snp <- fasta2genlight('data/core_gene_alignments/chr_107_gene.aln.fasta', snpOnly=T)
sym.snp <- fasta2genlight('data/core_gene_alignments/sym_concat.fasta', snpOnly=T)
snippy.snp <- fasta2genlight('data/gubbins/gubbins_out.filtered_polymorphic_sites.fasta', snpOnly=T)
snippy.snp <- fasta2genlight('data/gubbins/core.all.aln', snpOnly=T)

geno_mat <- as.matrix(snippy.snp)

n_ind <- nrow(geno_mat)
mut_matrix <- matrix(0, n_ind, n_ind)
rownames(mut_matrix) <- rownames(geno_mat)
colnames(mut_matrix) <- rownames(geno_mat)

for (i in 1:n_ind) {
  for (j in 1:n_ind) {
    # Count positions that differ (ignore NA)
    mut_matrix[i, j] <- sum(geno_mat[i, ] != geno_mat[j, ], na.rm = TRUE)
  }
}

# Visualize with pheatmap
pheatmap(mut_matrix,
         cluster_rows = TRUE,   # set FALSE to see raw order
         cluster_cols = TRUE, 
         show_rownames = FALSE, 
         show_colnames = FALSE,
         main = "Pairwise Mutation Differences"
         )


# mut_matrix is symmetric, we only need the lower triangle (or upper)
pairwise_diffs <- mut_matrix[lower.tri(mut_matrix)]

# Plot histogram
hist(pairwise_diffs,
     breaks = 100,                  # number of bins
     col = "skyblue",
     border = "white",
     main = "Histogram of Pairwise SNP Differences",
     xlab = "Number of SNP Differences",
     ylab = "Frequency", 
    xlim = c(0,5000)
     )

adj_matrix <- (mut_matrix < 200) * 1  # convert TRUE/FALSE to 0/1
diag(adj_matrix) <- 0  

g <- graph_from_adjacency_matrix(adj_matrix, mode = "undirected", diag = FALSE)

cl <- cluster_fast_greedy(g)


cluster_sizes <- sizes(cl)
print(cluster_sizes)

df <- data.frame(Cluster = names(cluster_sizes),
                 Size = as.numeric(cluster_sizes))
df <- df[order(-df$Size), ]
df$Cluster <- factor(df$Cluster, levels = df$Cluster)  # preserve order

ggplot(df, aes(x = Cluster, y = Size)) +
  geom_bar(stat = "identity", fill = "skyblue") +
  theme_classic() +
  labs(title = "Cluster Sizes Ordered by Number of Strains",
       x = "Cluster (largest to smallest)",
       y = "Number of strains") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


#########################################################

chr.snp <- fasta2genlight('data/core_gene_alignments/chr_107_gene.aln.fasta', snpOnly=T)
sym.snp <- fasta2genlight('data/core_gene_alignments/sym_concat.fasta', snpOnly=T)
snippy.snp <- fasta2genlight('data/gubbins/gubbins_out.filtered_polymorphic_sites.fasta', snpOnly=T)
meta <- read.table('data/meta/meta_all.csv', sep=',', header = T)


chr.snp$pop = as.factor(meta[match(chr.snp$ind.names, meta$Strain),]$Site)
sym.snp$pop = as.factor(meta[match(sym.snp$ind.names, meta$Strain),]$Site)
snippy.snp$pop = as.factor(meta[match(snippy.snp$ind.names, meta$Strain),]$Site)

# Convert genlight to genind object
chr_allele_counts = tab(chr.snp)

chr.gi <- new("genlight",
              tab = chr_allele_counts,
              loc.names = colnames(allele_counts),
              pop = chr.snp$pop,
              ploidy = rep(1, nrow(allele_counts)),
              position = chr.snp$position
)

sym_allele_counts = tab(sym.snp)

sym.gi <- new("genlight",
              tab = sym_allele_counts,
              loc.names = colnames(allele_counts),
              pop = chr.snp$pop,
              ploidy = rep(1, nrow(allele_counts)),
              position = sym.snp$position
)

snippy_allele_counts = tab(snippy.snp)

snippy.gi <- new("genlight",
              tab = snippy_allele_counts,
              loc.names = colnames(allele_counts),
              pop = chr.snp$pop,
              ploidy = rep(1, nrow(allele_counts)),
              position = snippy.snp$position
)


# ---- checking genlight object and its ploidy (should be haploid) ----
class(chr.gi)         # should be "genlight"
nInd(chr.gi)          # number of individuals
nLoc(chr.gi)          # number of loci
as.matrix(chr.gi)[1:20, 1:5]  # look at the actual SNP data

class(sym.gi)         # should be "genlight"
nInd(sym.gi)          # number of individuals
nLoc(sym.gi)          # number of loci
as.matrix(sym.gi)[1:20, 1:5]  # look at the actual SNP data

class(snippy.gi)         # should be "genlight"
nInd(snippy.gi)          # number of individuals
nLoc(snippy.gi)          # number of loci
as.matrix(sym.gi)[1:20, 1:5]  # look at the actual SNP data



# --- Analysis of core chromosomal genes
snp_mat <- as.matrix(chr.gi)

# Handle missing data if any
for(i in 1:ncol(snp_mat)) {
  snp_mat[is.na(snp_mat[, i]), i] <- mean(snp_mat[, i], na.rm = TRUE)
}

# Calculate eclidean distance
eucl_dist <- dist(snp_mat, method = "euclidean")
eucl_dist_mat <- as.matrix(eucl_dist)
eucl_dist_mat[1:5, 1:5]

# Extract lower triangle distances (exclude diagonal)
dist_values <- eucl_dist_mat[lower.tri(eucl_dist_mat)]

# Convert to data frame for ggplot
dist_df <- data.frame(distance = dist_values)

ggplot(dist_df, aes(x = distance)) +
  geom_histogram(binwidth = diff(range(dist_values)) / 30, fill = "skyblue", color = "black") +
  labs(title = "Distribution of Pairwise Euclidean Distances",
       x = "Euclidean Distance",
       y = "Count") +
  theme_minimal()


##################
# Find clusters  #
##################

# Create adjacency matrix with edges where distance <= 30
adj_mat <- eucl_dist_mat <= 30

# Remove self loops (diagonal TRUEs)
diag(adj_mat) <- FALSE

# Create graph from adjacency matrix
g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected")

# Find connected components (clusters)
clusters <- components(g)

# clusters$membership is a named vector assigning cluster IDs to each strain
print(clusters$membership)
table(clusters$membership)

# Number of clusters
cat("Number of clusters detected:", clusters$no, "\n")


# ----- Relabel cluster based on member size ----

membership <- clusters$membership

# Calculate cluster sizes
cluster_sizes <- table(membership)

# Order clusters by size descending
ordered_clusters <- names(sort(cluster_sizes, decreasing = TRUE))

# Create a named vector to map old cluster IDs → new ordered IDs
new_labels_map <- setNames(seq_along(ordered_clusters), ordered_clusters)

# Map old cluster IDs to new labels
new_membership <- new_labels_map[as.character(membership)]

# Replace cluster membership with new labels
clusters$membership <- new_membership

# Print new membership labels
print(clusters$membership)

# Check sizes of newly labeled clusters
barplot(table(clusters$membership)[1:13])


###################################
# Generate hierarchical clustering with heatmap
######################################

library(pheatmap)
library(RColorBrewer)

# Convert distance matrix to a full matrix if not already
eucl_mat <- as.matrix(eucl_dist_mat)

# Now plot with pheatmap
pheatmap(
  eucl_mat,
  clustering_method = "complete",
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize = 8,
  fontsize_row = 3
)


# --- Analysis of core sym genes
snp_mat <- as.matrix(sym.gi)

# Handle missing data if any
for(i in 1:ncol(snp_mat)) {
  snp_mat[is.na(snp_mat[, i]), i] <- mean(snp_mat[, i], na.rm = TRUE)
}

# Calculate eclidean distance
eucl_dist <- dist(snp_mat, method = "euclidean")
eucl_dist_mat <- as.matrix(eucl_dist)
eucl_dist_mat[1:5, 1:5]

# Extract lower triangle distances (exclude diagonal)
dist_values <- eucl_dist_mat[lower.tri(eucl_dist_mat)]

# Convert to data frame for ggplot
dist_df <- data.frame(distance = dist_values)

ggplot(dist_df, aes(x = distance)) +
  geom_histogram(binwidth = diff(range(dist_values)) / 30, fill = "skyblue", color = "black") +
  labs(title = "Distribution of Pairwise Euclidean Distances",
       x = "Euclidean Distance",
       y = "Count") +
  theme_minimal()

##################
# Find clusters  #
##################

# Create adjacency matrix with edges where distance <= 30
adj_mat <- eucl_dist_mat <= 15

# Remove self loops (diagonal TRUEs)
diag(adj_mat) <- FALSE

# Create graph from adjacency matrix
g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected")

# Find connected components (clusters)
clusters <- components(g)

# clusters$membership is a named vector assigning cluster IDs to each strain
print(clusters$membership)
table(clusters$membership)

# Number of clusters
cat("Number of clusters detected:", clusters$no, "\n")


# ----- Relabel cluster based on member size ----

membership <- clusters$membership

# Calculate cluster sizes
cluster_sizes <- table(membership)

# Order clusters by size descending
ordered_clusters <- names(sort(cluster_sizes, decreasing = TRUE))

# Create a named vector to map old cluster IDs → new ordered IDs
new_labels_map <- setNames(seq_along(ordered_clusters), ordered_clusters)

# Map old cluster IDs to new labels
new_membership <- new_labels_map[as.character(membership)]

# Replace cluster membership with new labels
clusters$membership <- new_membership

# Print new membership labels
print(clusters$membership)

# Check sizes of newly labeled clusters
barplot(table(clusters$membership)[1:13])


###################################
# Generate hierarchical clustering with heatmap
######################################

library(pheatmap)
library(RColorBrewer)

# Convert distance matrix to a full matrix if not already
eucl_mat <- as.matrix(eucl_dist_mat)

# Now plot with pheatmap
pheatmap(
  eucl_mat,
  clustering_method = "complete",
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize = 8,
  fontsize_row = 3
)

# --- Analysis of genomic SNPs, masked recombination sites
snp_mat <- as.matrix(snippy.gi)

# Handle missing data if any
for(i in 1:ncol(snp_mat)) {
  snp_mat[is.na(snp_mat[, i]), i] <- mean(snp_mat[, i], na.rm = TRUE)
}

# Calculate eclidean distance
eucl_dist <- dist(snp_mat, method = "euclidean")
eucl_dist_mat <- as.matrix(eucl_dist)
eucl_dist_mat[1:5, 1:5]

# Extract lower triangle distances (exclude diagonal)
dist_values <- eucl_dist_mat[lower.tri(eucl_dist_mat)]

# Convert to data frame for ggplot
dist_df <- data.frame(distance = dist_values)

ggplot(dist_df, aes(x = distance)) +
  geom_histogram(binwidth = diff(range(dist_values)) / 30, fill = "skyblue", color = "black") +
  labs(title = "Distribution of Pairwise Euclidean Distances",
       x = "Euclidean Distance",
       y = "Count") +
  theme_minimal()

##################
# Find clusters  #
##################

# Create adjacency matrix with edges where distance <= 30
adj_mat <- eucl_dist_mat <= 25

# Remove self loops (diagonal TRUEs)
diag(adj_mat) <- FALSE

# Create graph from adjacency matrix
g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected")

# Find connected components (clusters)
clusters <- components(g)

# clusters$membership is a named vector assigning cluster IDs to each strain
print(clusters$membership)
table(clusters$membership)

# Number of clusters
cat("Number of clusters detected:", clusters$no, "\n")


# ----- Relabel cluster based on member size ----

membership <- clusters$membership

# Calculate cluster sizes
cluster_sizes <- table(membership)

# Order clusters by size descending
ordered_clusters <- names(sort(cluster_sizes, decreasing = TRUE))

# Create a named vector to map old cluster IDs → new ordered IDs
new_labels_map <- setNames(seq_along(ordered_clusters), ordered_clusters)

# Map old cluster IDs to new labels
new_membership <- new_labels_map[as.character(membership)]

# Replace cluster membership with new labels
clusters$membership <- new_membership

# Print new membership labels
print(clusters$membership)

# Check sizes of newly labeled clusters
barplot(table(clusters$membership)[1:13])


###################################
# Generate hierarchical clustering with heatmap
######################################


# Convert distance matrix to a full matrix if not already
eucl_mat <- as.matrix(eucl_dist_mat)

# Now plot with pheatmap
pheatmap(
  eucl_mat,
  clustering_method = "complete",
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize = 8,
  fontsize_row = 3
)

#######################################################
# DAPC: Discriminant analysis of principle components #
#######################################################

library(adegenet)
library(poppr)
library(dartR)


chr.snp <- fasta2genlight('data/core_gene_alignments/chr_107_gene.aln.fasta', snpOnly=T)
sym.snp <- fasta2genlight('data/core_gene_alignments/sym_concat.fasta', snpOnly=T)
meta <- read.table('data/meta/meta_all.csv', sep=',', header = T)


chr.snp$pop = as.factor(meta[match(chr.snp$ind.names, meta$Strain),]$Site)

# Convert genlight to genind object
allele_counts = tab(chr.snp)
#chr.genind <- new("genind",
#                 tab = allele_counts,
#                  loc.names = colnames(allele_counts),
#                  pop = chr.snp$pop,
#                  ploidy = rep(1, nrow(allele_counts)))

chr.gi <- new("genlight",
                  tab = allele_counts,
                  loc.names = colnames(allele_counts),
                  pop = chr.snp$pop,
                  ploidy = rep(1, nrow(allele_counts)),
                  position = chr.snp$position
              )

#chr.gi <- gl2gi(chr.snp)

#tail(chr.snp$ind.names)
#tail(chr.snp$pop)
#meta[which(meta$Strain == 'CW4'),]$Site
##############################
# Conversion to PLINK format #
##############################

# What are the non-clonal sequences?
mlg(chr.genind) # 243 individuals, MLG 201

chr.clonal.genind <- clonecorrect(chr.genind)

chr.clonal.gl <- dartR::gi2gl(chr.clonal.genind)
#chr.clonal.gl@ploidy <- rep(1, 201)

#dartR::gl2faststructure(chr.clonal.gl, outfile='chr.gl', outpath='data/core_genes/', probar=T, verbose=T)
#dartR::gl2plink(x=chr.gl, plink_path = 'plink-1.07-mac-intel/',
#                outpath='data/core_genes/chr_concatenated.plink', outfile="chr.clonal", verbose = TRUE)







# DAPC analysis
grp <- find.clusters(chr.genind, max.n.clust = 40)

dapc1 <- dapc(chr.genind, grp$grp)

scatter(dapc1)

plot(dapc1$tab[,1:2], col=grp$grp)

scatter(dapc1, scree.da=FALSE, bg="white", pch=20, cell=0, cstar=0, solid=.4, cex=3,clab=0, leg=TRUE, txt.leg=paste("Cluster",1:15))

scatter(dapc1,1,1, bg="white",
        scree.da=FALSE, legend=TRUE, solid=.4)

# Use ggplot
tab <- dapc1$tab[,1:2]
tab$Strain <- rownames(tab)
tab <- cbind(tab, grp$grp)
colnames(tab) <- c('PC1', 'PC2', 'Strain', 'Cluster')

tab <- merge(tab, meta)

ggplot(tab, aes(x=PC1, y=PC2, shape=Cluster, color=Site)) + 
  geom_point() +
  scale_shape_manual(values=seq(0,16)) #+
  #stat_ellipse(aes(fill=Cluster), type = "norm", level = 0.95, geom = "polygon", alpha = 0.2, show.legend = F) 

#
#
#

################################################################################################### 
# Following this tutorial:     
# https://green-striped-gecko.github.io/kioloa/session12.html#genetic-distance-and-visualization
################################################################################################### 
library(dartRverse)
library(dartR.popgen)
library(dartR.base)

chr.clonal.gi <- clonecorrect(chr.gi)
chr.clonal.gl <- dartR::gi2gl(chr.clonal.gi)

allele_counts = tab(chr.clonal.gi)
chr.clonal.gl@ploidy <- as.integer(rep(1, nrow(allele_counts)))
chr.clonal.gl@position <- chr.snp$position

nLoc(chr.clonal.gl)
nInd(chr.clonal.gl)
table(pop(chr.clonal.gl)) 

chr.snp.mat <- as.matrix(chr.clonal.gl)


# Calculate distance
D <- gl.dist.ind(chr.clonal.gl)

# Represent visually as a heat map
gl.plot.heatmap(D)

# Undertake a PCA on the raw data
pc <- gl.pcoa(chr.clonal.gl)

# Plot the first two dimensions of the PCA
gl.pcoa.plot(pc,chr.clonal.gl, pop.labels="legend")

# Plot the first and third dimensions of the PCA
gl.pcoa.plot(pc,chr.clonal.gl,xaxis=1,yaxis=3, pop.labels="legend")



#########
# Cluster analysis
# Do later
######

#
# Lets try to run STRUCTURE
#

gl <- chr.clonal.gl[,1:20] # only a subset
#gl <- chr.clonal.gl # full run
#sr <- gl.run.structure(gl, k.range = 2:6, num.k.rep = 5, exec = '/usr/local/Caskroom/miniconda/base/bin/structure' )

# Q matrix
qmatnoad <- gl.plot.structure(sr, K=2, clumpak=T)


#gl <- dartR.data::bandicoot.gl
# Interrogate to see what the data are
#nLoc(gl)
#nInd(gl)
#table(pop(gl))
#
#bc <- bandicoot.gl[,1:10]
#sr <- gl.run.structure(bc, k.range = 2:6, num.k.rep = 5, exec = '/usr/local/Caskroom/miniconda/base/bin/structure' )
#qmatnoad <- gl.plot.structure(sr, K=3, clumpak=T)
gl <- chr.gi[,1:20]


####################
# Clustering plots #
####################

library(vcfR)
library(adegenet)
library(ggplot2)
library(reshape2)

vcf <- read.vcfR(file = 'data/snippy/core.vcf')

gl_test <- vcfR2genlight(vcf)


# K-means clustering
maxK <- 40
repeatN <- 10

findK <- matrix(nrow=repeatN, ncol=maxK)
colnames(findK) <- 1:ncol(findK)

for (i in 1:nrow(findK)) {
  grp <- find.clusters(gl_test, n.pca = 40, choose.n.clust = FALSE, max.n.clust = maxK)
  findK[i,] <- grp$Kstat
}


findK_df <- melt(findK)
colnames(findK_df) <- c('Group', 'K', "BIC")
findK_df$K <- as.factor(findK_df$K)

# Plot BIC distribution
pl <- ggplot(findK_df, aes(x=K, y=BIC)) + geom_boxplot()
pl + theme_bw() + xlab('Number of groups (K)')

########
# DAPC #
########

my_k <- 7:10
grp_l <- vector(mode = 'list', length = length(my_k))
dapc_l <- vector(mode = 'list', length = length(my_k))


for (i in 1:length(dapc_l)) {
  set.seed(9)
  grp_l[[i]] <- find.clusters(gl_test, n.pca = 40, n.clust = my_k[i])
  dapc_l[[i]] <- dapc(gl_test, pop = grp_l[[i]]$grp, n.pca = 40, n.da = my_k[i])
}




# Scatterplot based on the discriminant functions
myCol <- RColorBrewer::brewer.pal(n=9, name = "Dark2")

scatter(dapc_l[[3]], scree.da=FALSE, bg="white", pch=20, cell=0, cstar=0, col=myCol, solid=.4, 
        cex=3,clab=0, leg=TRUE, txt.leg=paste("Cluster",1:9))

#my_df <- as.data.frame(dapc_l[[length(dapc_l)]]$ind.coord)
#my_df$Group <- dapc_l[[length(dapc_l)]]$grp
my_df <- as.data.frame(dapc_l[[3]]$ind.coord)
my_df$Group <- dapc_l[[3]]$grp
#my_pal <- RColorBrewer::brewer.pal(n=8, name = "Dark2")

ggplot(my_df, aes(x=LD1, y=LD2, color=Group, fill=Group)) +
  geom_point(size = 4, shape = 21)



##############
# Quick DAPC #
##############

library(adegenet)
library(poppr)
library(ape)

# Try loading SNP alignment as genInd object
snp_aln <- read.dna("data/core_gene_alignments/chr_107_gene.aln.fasta", format = "fasta")
snp_aln.gi <- DNAbin2genind(snp_aln)

# Load meta
meta <- read.table('data/meta/meta_all.csv', sep=',', header = T)
meta <- meta[,c('Strain', 'Host', 'CHR_haplotype', 'Site')]


# Update strain id 
snp_aln.gi$pop = as.factor(meta[match(indNames(snp_aln.gi), meta$Strain),]$CHR_haplotype)

table(snp_aln.gi$pop)
anyNA(tab(snp_aln.gi))

# Impute missing data
snp_aln.gi_imp <- scaleGen(snp_aln.gi, NA.method = "mean", scale = FALSE)
d
# Run DAPC
dapc_res <- dapc(snp_aln.gi_imp, grp = pop(snp_aln.gi),
                 var.contrib = TRUE, scale = FALSE,
                 n.pca = 30, n.da = nPop(snp_aln.gi) - 1)

scatter(dapc_res)
