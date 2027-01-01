library(rhierbaps)
library(ggtree)
library(treeio)
library(phytools)
library(phangorn)
library(ape)
library(ggplot2)
library(tidyr)
library(dplyr)
library(igraph)
library(RColorBrewer)
library(poppr)

#snp.matrix <- load_fasta('data/core_gene_alignments/chr_107_gene.aln.fasta')
core.matrix <- load_fasta('data/gubbins/core.all.aln')

set.seed(1234)

# Run HierBAPS
#hb.results <- hierBAPS(snp.matrix, max.depth = 2, n.pops = 40, quiet = TRUE)

# Run to reach local optima
hb.results <- hierBAPS(core.matrix, max.depth = 2, n.pops = 20, n.extra.rounds = Inf, quiet = FALSE, assignment.probs = TRUE)

head(hb.results$partition.df)
freq_tab <- as.data.frame(table(hb.results$partition.df$`level 1`))
head(freq_tab)


table(hb.results$partition.df$`level 1`)

sum(table(hb.results$partition.df$`level 1`))

ggplot(hb.results$partition.df, aes(x = factor(`level 1`))) +
  geom_bar(fill = "skyblue", color = "black") +
  labs(title = "rhierBAPS distribution of top-level clusters",
       x = "Cluster",
       y = "Count") +
  theme_minimal()

ggsave('Results/rhierBAPS_cluster_distribution.pdf', width=8, height=8)

# Plot on tree
iqtree <- read.tree('data/core_genes_MLSA/CHR/chr.core.108.tree')
iqtree <- midpoint(read.tree('data/taxonomy/with_ncbi.partition.raxml.treefile.tree'))

drop_list <- c()

for (i in iqtree$tip.label) {
  if (!(i %in% hb.results$partition.df$Isolate)){
    drop_list <- c(drop_list, i)
  }
}

iqtree_updated <- drop.tip(iqtree, drop_list)

write.csv(hb.results$partition.df, 'data/rhierbaps_df.csv', quote=F, row.names = F )

ggtree(iqtree_updated) %<+% hb.results$partition.df + 
  geom_tippoint(aes(color = factor(`level 1`))) +
  labs(color = "Cluster")


ggsave('Results/rhierBAPS_cluster.pdf', width=12, height=12)

# Check if epidemic haplotypes fall in the cluster 2
head(meta)
epidemic <- c("K1_R1_I1_G1", "K1_R1_I3_G1", "K1_R3_I1_G1")
epidemic_strains <- meta[which(meta$CHR_haplotype %in% epidemic), ]$Strain

clusters <- hb.results$partition.df
cluster_2_strains <- clusters[which(clusters$`level 1` == 2),]$Isolate
cluster_1_strains <- clusters[which(clusters$`level 1` == 1),]$Isolate

for (i in epidemic_strains) {
  if (!(i %in%  cluster_1_strains)) {
    print(i)
  }
}


# On beast tree
beast <- read.beast("data/beast/repeat3/run4_40Mburnin.mcc.tree")

beast$TREE_MCC_CA@phylo$tip.label <- gsub("__.*$", "", beast$TREE_MCC_CA@phylo$tip.label)

ggtree(beast$TREE_MCC_CA@phylo) %<+% hb.results$partition.df + 
  geom_tippoint(aes(color = factor(`level 1`)))

###########################
#
###########################
# Install these if you don't have them yet
# install.packages(c("dplyr", "tibble", "tidyr", "ggplot2", "ggnewscale"))
# BiocManager::install(c("ggtree", "ggtreeExtra"))

library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggtree)
library(treeio)
library(ggnewscale)
library(RColorBrewer)
library(phangorn)   # midpoint()
library(ape)  


# ---- settings ---------------------------------------------------------------
# How to order level-2 subclusters inside each level-1 cluster:
#   "size"    : largest subcluster -> L2_1 (default)
#   "id_desc" : highest level-2 ID -> L2_1
#   "id_asc"  : lowest level-2 ID  -> L2_1
l2_order <- "size"

tree_file <- "data/taxonomy/with_ncbi.partition.raxml.treefile.tree"

# ---- 1. Merge metadata -------------------------------------------------------
part <- hb.results$partition.df %>%
  rename(L1 = `level 1`, L2 = `level 2`) %>%
  mutate(Isolate = as.character(Isolate),
         L1 = as.integer(L1),
         L2 = as.integer(L2))

ani_df <- as.data.frame(meta_matrix.clade) %>%
  rownames_to_column(var = "Isolate")



merged_meta <- part %>%
  left_join(ani_df, by = "Isolate") %>%
  mutate(ANI = as.character(ANI))

# ---- 2. Rank level-2 subclusters within each level-1 cluster ----------------
l2_rank <- merged_meta %>%
  count(L1, L2, name = "n") %>%
  group_by(L1)

l2_rank <- switch(l2_order,
                  size    = arrange(l2_rank, desc(n), L2, .by_group = TRUE),
                  id_desc = arrange(l2_rank, desc(L2), .by_group = TRUE),
                  id_asc  = arrange(l2_rank, L2,       .by_group = TRUE)
) %>%
  mutate(layer = row_number()) %>%
  ungroup()

n_layers     <- max(l2_rank$layer)
layer_levels <- paste0("L2_", seq_len(n_layers))

# ---- 3. Heatmap matrices -----------------------------------------------------
l1_data <- merged_meta %>%
  transmute(Isolate, `Level 1` = as.character(L1)) %>%
  column_to_rownames("Isolate")

l2_data <- merged_meta %>%
  select(Isolate, L1, L2) %>%
  left_join(select(l2_rank, L1, L2, layer), by = c("L1", "L2")) %>%
  mutate(layer = factor(paste0("L2_", layer), levels = layer_levels),
         value = as.character(L2)) %>%
  select(Isolate, layer, value) %>%
  pivot_wider(names_from = layer, values_from = value,
              names_expand = TRUE) %>%            # keep all L2_ columns
  column_to_rownames("Isolate")
l2_data <- l2_data[, layer_levels, drop = FALSE]  # enforce column order

# ---- 4. Palettes -------------------------------------------------------------
# ANI: one colour per group, however many there are
ani_levels <- stringr::str_sort(unique(na.omit(merged_meta$ANI)), numeric = TRUE)
merged_meta$ANI <- factor(merged_meta$ANI, levels = ani_levels)
ani_palette <- setNames(
  colorRampPalette(brewer.pal(12, "Paired"))(length(ani_levels)),
  ani_levels
)

# Level 1: distinct qualitative colours
l1_levels <- sort(unique(merged_meta$L1))
l1_cols <- if (length(l1_levels) <= 8) {
  brewer.pal(8, "Dark2")[seq_along(l1_levels)]
} else {
  colorRampPalette(brewer.pal(8, "Dark2"))(length(l1_levels))
}
names(l1_cols) <- as.character(l1_levels)

# Level 2: shades of the parent L1 colour (L2_1 darkest -> lighter)
l2_pal_df <- l2_rank %>%
  group_by(L1) %>%
  mutate(col = colorRampPalette(
    c(l1_cols[as.character(first(L1))], "white")
  )(n() + 2)[layer]) %>%                 # +2 keeps the last shade off white
  ungroup() %>%
  arrange(L1, layer)

l2_palette <- setNames(l2_pal_df$col, as.character(l2_pal_df$L2))
l2_breaks  <- as.character(l2_pal_df$L2)          # legend grouped by L1
l2_labels  <- paste0(l2_pal_df$L2, " (L1=", l2_pal_df$L1, ")")

# ---- 5. Tree -----------------------------------------------------------------
chr.tree <- read.iqtree(tree_file)
phy <- chr.tree@phylo

missing_tips <- setdiff(phy$tip.label, merged_meta$Isolate)
if (length(missing_tips) > 0) {
  message("Dropping ", length(missing_tips), " tips not in rhierBAPS/ANI table: ",
          paste(missing_tips, collapse = ", "))
  phy <- drop.tip(phy, missing_tips)
}
phy <- phangorn::midpoint(phy)

# Offsets are in tree (branch-length) units, widths are relative to tree width.
tree_w   <- max(node.depth.edgelength(phy))
w_col    <- 0.05                     # width of ONE heatmap column (fraction of tree)
gap      <- 0.02 * tree_w
off_l1   <- 0.03 * tree_w
off_l2   <- off_l1 + w_col * tree_w + gap

# Scale 1: ANI tip points
p <- ggtree(phy) %<+% merged_meta +
  geom_tippoint(aes(color = ANI), size = 2.5, na.rm = TRUE) +
  scale_color_manual(values = ani_palette, name = "ANI group",
                     na.value = "transparent",
                     guide = guide_legend(ncol = 2, override.aes = list(size = 3)))

# Scale 2: Level 1
p <- p + new_scale_fill()
p <- gheatmap(p, l1_data,
              offset = off_l1, width = w_col,
              colnames_angle = 45, colnames_position = "top",
              colnames_offset_y = 1, hjust = 0,
              color = "white") +
  scale_fill_manual(values = l1_cols, name = "Level 1",
                    na.value = "transparent")

# Scale 3: Level 2 nested layers (L2_1 ... L2_k)
p <- p + new_scale_fill()
p <- gheatmap(p, l2_data,
              offset = off_l2, width = w_col * n_layers,
              colnames_angle = 45, colnames_position = "top",
              colnames_offset_y = 1, hjust = 0,
              color = "white") +
  scale_fill_manual(values = l2_palette, breaks = l2_breaks, labels = l2_labels,
                    name = "Level 2", na.value = "grey95",
                    guide = guide_legend(ncol = 2))

p_final <- p +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(t = 40, r = 10, b = 10, l = 10),
        legend.key.size = unit(0.4, "cm"))

print(p_final)
ggsave("Results/rhierbaps_tree.pdf", p_final, width = 12, height = 18)


###################################
# Further look into the cluster 2 #
###################################

tree <- midpoint(read.newick('data/core_genes_MLSA/CHR/chr.core.108.tree'))

target_cluster <- 2

# Extract the isolate names belonging to this cluster
target_isolates <- hb.results$partition.df %>%
  filter(`level 1` == target_cluster) %>%
  pull(Isolate)

remove_list <- c('05LoS7_4', 'Reference')
target_isolates <- target_isolates[!target_isolates %in% remove_list]

# Subset your original phylogenetic tree
# (Assuming 'tree' is your full NJ or ML tree)
sub_tree <- keep.tip(tree, target_isolates)

# Filter the BAPS data to match this subset
sub_baps_data <- hb.results$partition.df %>%
  filter(Isolate %in% target_isolates)

# 5. Visualize: Plot the subtree colored by Level 2
p <- ggtree(sub_tree) %<+% sub_baps_data +
  geom_tippoint(aes(color = factor(`level 2`)), size = 3) +
  labs(color = "Level 2 Sub-clusters", 
       title = paste("Sub-structure of Cluster", target_cluster)) +
  theme(legend.position = "right")

plot(p)



#################################
# How the SNPs are distributed? #
#################################

# Inspect dominant cluster for SNP distribution
dna <- read.dna("data/gubbins/core.all.aln", format = "fasta") # the file is from snippy/all/core.aln
dna <- read.dna("data/gubbins/gubbins_out.filtered_polymorphic_sites.fasta", format = "fasta") # Output from gubbins
# internal_baps_df comes from the previous rhierBAPS step

# Calculate Pairwise SNP Counts
# model = "N" counts the number of differences (SNPs) directly, not distance
snp_dist_matrix <- dist.dna(dna_subset, model = "N", pairwise.deletion = TRUE)

# Convert to a vector for plotting
snp_distances <- as.vector(snp_dist_matrix)

# Basic Statistics
summary(snp_distances)

# Create a data frame for ggplot
plot_data <- data.frame(SNPs = snp_distances)

# Plot
ggplot(plot_data, aes(x = SNPs)) +
  geom_histogram(binwidth = 5, fill = "steelblue", color = "black") +
  theme_minimal() +
  labs(title = "Pairwise SNP Distribution of rhierBAPS Cluster 2",
       x = "Pairwise SNP Distance",
       y = "Frequency (Pairs)")



snp_dist_df <- as.data.frame(as.matrix(snp_dist_matrix))

############################
# Minimum spanning network #
############################

dna <- read.dna('data/gubbins/core.all.aln', format = "fasta")
dna <- read.dna('data/gubbins/gubbins_out.filtered_polymorphic_sites.fasta', format = "fasta")

mean(as.character(dna) %in% c("n","N")) 

# Subset here:
meta <- read.table('data/meta/meta_clade.csv', header=TRUE, sep=",",quote="")

# Let's say Cluster 1 is the dominant one you want to investigate
target_cluster_id <- 2

# Get list of isolate names that belong to Cluster 1
target_isolates <- hb.results$partition.df %>%
  filter(`level 1` == target_cluster_id) %>%
  pull(Isolate)

target_cluster <- hb.results$partition.df %>%
  filter(`level 1` == target_cluster_id)

table(target_cluster$`level 2`)

cluster1.1 <- target_cluster %>%
  filter(`level 2` == 5) %>%
  pull(Isolate)

cluster1.2 <- target_cluster %>%
  filter(`level 2` == 4) %>%
  pull(Isolate)

cluster1.3 <- target_cluster %>%
  filter(`level 2` == 6) %>%
  pull(Isolate)

cluster1.4 <- target_cluster %>%
  filter(`level 2` == 7) %>%
  pull(Isolate)

# Filter the DNA object to keep only these sequences
dna_subset <- dna[target_isolates, ]
popdataset.gi <- DNAbin2genind(dna_subset)


drop <- c("13LoS28_1", "CW1", "Reference")
popdataset.gi <- popdataset.gi[!indNames(popdataset.gi) %in% drop, ]

##fixing strain names to match the fasta file
metadata <- meta[, c('Strain', 'CHR_haplotype', 'Host', 'Site')]
metadata$subcluster <- NA
metadata[which(metadata$Strain %in% cluster1.1),]$subcluster <- "cluster2.1"
metadata[which(metadata$Strain %in% cluster1.2),]$subcluster <- "cluster2.2"
metadata[which(metadata$Strain %in% cluster1.3),]$subcluster <- "cluster2.3"
metadata[which(metadata$Strain %in% cluster1.4),]$subcluster <- "cluster2.4"

metadata[which(is.na(metadata$subcluster)),]$Strain

ids <- indNames(popdataset.gi)

# Which samples have no metadata row?
setdiff(ids, metadata$Strain)


ordered_meta <- metadata[match(ids, metadata$Strain), ]
stopifnot(!anyNA(ordered_meta$Strain))

#ordered_meta <- metadata[match(V(mst_clustered)$name, metadata$Strain), ]
ordered_meta$epidemic <- 'Other'

ordered_meta[which(ordered_meta$CHR_haplotype == "K1_R1_I1_G1"),]$epidemic <- "K1_R1_I1_G1"
ordered_meta[which(ordered_meta$CHR_haplotype == "K1_R1_I3_G1"),]$epidemic <- "K1_R1_I3_G1"
ordered_meta[which(ordered_meta$CHR_haplotype == "K1_R3_I1_G1"),]$epidemic <- "K1_R3_I1_G1"

ordered_meta <- ordered_meta[ordered_meta$Strain %in% indNames(popdataset.gi), ]
mat <- match(indNames(popdataset.gi), ordered_meta$Strain)
ordered_meta <- ordered_meta[mat, ]

strata(popdataset.gi) <- ordered_meta[, c('Site',   'Host', 'epidemic', 'subcluster')]
setPop(popdataset.gi) <- ~ subcluster

# Subset the DNAbin the same way the genind was subset
ids <- indNames(popdataset.gi)
dna_final <- as.matrix(dna_subset)[ids, ]

miss <- c("n","N","-","?")

bad  <- matrix(as.character(dna_final) %in% miss, nrow = nrow(dna_final))
keep <- colSums(bad) == 0
sum(keep)


dna_common <- dna_final[, keep]
d_common <- dist.dna(dna_common, model = "N", as.matrix = TRUE)

summary(d_common[lower.tri(d_common)])
popdataset.gi_dist <- as.dist(d_common[ids, ids])



min_span_net <- poppr.msn(popdataset.gi, popdataset.gi_dist,
                         showplot = FALSE, include.ties = TRUE)
the_edges <- round(E(min_span_net$graph)$weight)


#pdf("Results/msn_chr_B_site.pdf", width=10, height=10)
set.seed(70)
plot_poppr_msn(
  popdataset.gi,
  poppr_msn = min_span_net,
  palette = clustercolors, #epicolors,
  mlg = F,
  quantiles = FALSE,
  wscale = FALSE,
  layfun = layout_with_lgl,  #layout_with_kk, #layout_with_fr,
  nodescale = 15,
  edge.label = the_edges,
  edge.label.font = 1,
  edge.label.cex = 0.8,
  edge.lable.family = "Helvetica",
  edge.label.color = "blue",
  inds = '' #MLG
)





# By Epidemic haplotype
setPop(popdataset.gi) <- ~ epidemic

popdataset.gi_sub <- popsub(popdataset.gi, exclude = character(0))
popdataset.gi_dist <- diss.dist(popdataset.gi_sub, percent = FALSE, mat = FALSE)

min_span_net <- poppr.msn(popdataset.gi_sub, popdataset.gi_dist, 
                          showplot = FALSE, include.ties = TRUE)

the_edges <- E(min_span_net$graph)$weight


set.seed(70)
plot_poppr_msn(
  popdataset.gi,
  poppr_msn = min_span_net,
  palette = epicolors, #epicolors, clustercolors
  mlg = F,
  quantiles = FALSE,
  wscale = FALSE,
  layfun = layout_with_lgl,  #layout_with_kk, #layout_with_fr,
  nodescale = 15,
  edge.label = the_edges,
  edge.label.font = 1,
  edge.label.cex = 0.8,
  edge.lable.family = "Helvetica",
  edge.label.color = "blue",
  inds = '' #MLG
)



##############
# Donut plot #
##############
library(igraph)

epicolors <- c("K1_R1_I1_G1"='#d1495b', "K1_R1_I3_G1"='#00798c', 
               "K1_R3_I1_G1"='#edae49', "Other"='grey80')
clustercolors <- c("cluster2.1"='darkslateblue', "cluster2.2"='cadetblue', "cluster2.3"='darkmagenta', "cluster2.4"='deeppink3')


# Build the MSN once per stratum (same topology, different pie composition)
build_msn <- function(gi, strat, cols) {
  setPop(gi) <- strat
  pal <- function(n) unname(cols[popNames(gi)])   # colors in population order
  d <- diss.dist(gi, percent = FALSE, mat = FALSE)
  list(gi = gi, msn = poppr.msn(gi, d, palette = pal,
                                showplot = FALSE, include.ties = TRUE))
}

sub <- build_msn(popdataset.gi, ~subcluster, clustercolors)
epi <- build_msn(popdataset.gi, ~epidemic,  epicolors)

g     <- sub$msn$graph
g_epi <- epi$msn$graph
stopifnot(vcount(g) == vcount(g_epi), identical(V(g)$size, V(g_epi)$size))

# Use poppr's per-node colors (already matched to the non-zero slices)
node_style <- function(graph) {
  pies <- V(graph)$pie
  pcol <- V(graph)$pie.color
  list(shape = ifelse(lengths(pies) > 1, "pie", "circle"),
       col   = sapply(seq_along(pies), function(i) pcol[[i]][which.max(pies[[i]])]),
       pie   = pies,
       pcol  = pcol)
}
s_sub <- node_style(g)
s_epi <- node_style(g_epi)

set.seed(70)
lay <- layout_with_lgl(g)

base_size <- sqrt(V(g)$size) * 2   # tweak overall node size
ring      <- 1.5                   # outer ring / inner disc ratio

pdf("Results/cluster2_MSN_subcluster_x_epidemic.pdf", width = 10, height = 10)
par(mar = c(0, 0, 0, 0))

# Layer 1: edges + outer ring = epidemic haplotype
plot(g, layout = lay,
     vertex.shape = s_epi$shape, vertex.color = s_epi$col,
     vertex.pie = s_epi$pie, vertex.pie.color = s_epi$pcol,
     vertex.size = base_size * ring, vertex.frame.color = "black",
     vertex.label = NA,
     edge.color = E(g)$color, edge.width = 2,
     edge.label = E(g)$weight, edge.label.cex = 0.8,
     edge.label.color = "blue", edge.label.family = "Helvetica")

# Layer 2: inner disc = subcluster (edges hidden, same layout)
plot(g, layout = lay, add = TRUE,
     vertex.shape = s_sub$shape, vertex.color = s_sub$col,
     vertex.pie = s_sub$pie, vertex.pie.color = s_sub$pcol,
     vertex.size = base_size, vertex.frame.color = "white",
     vertex.label = NA, edge.color = NA)

legend("topleft", title = "Subcluster (fill)", legend = names(clustercolors),
       pt.bg = clustercolors, pch = 21, pt.cex = 2, bty = "n")
legend("topright", title = "Epidemic haplotype (ring)", legend = names(epicolors),
       col = epicolors, pch = 1, lwd = 0, pt.lwd = 5, pt.cex = 2.5, bty = "n")
dev.off()

##################################
# MSN by combining the genotypes #
##################################

pgpist <- as.genclone(popdataset.gi)

mlg.filter(pgpist, distance = bitwise.dist, percent = FALSE, algorithm = "farthest_neighbor", threads = 8) <- 21

# Make MSN, do not plot yet
ms.loc <- poppr.msn(pgpist,
                    distmat = bitwise.dist(pgpist, percent = FALSE),
                    include.ties = TRUE,
                    showplot = FALSE) 

the_edges <- E(ms.loc$graph)$weight
the_vertices <- V(ms.loc$graph)

set.seed(18)

plot_poppr_msn(
  pgpist, #popdataset.gi0,
  poppr_msn = ms.loc, #min_span_net,
  #palette = nursery_colors, #nursery_colors, lineage_colors, locationcolors, nursery_colors
  mlg = F,
  quantiles = FALSE,
  wscale = FALSE,
  layfun = layout_with_lgl, #layout_with_fr,   #layout_with_kk, #layout_with_lgl, layout_with_gem
  nodescale = 7,
  edge.label = the_edges,
  edge.label.font = 2,
  edge.label.cex = 0.7,
  edge.lable.family = "Helvetica",
  edge.label.color = "blue",
  vertex.label.cex = 0.6,
  vertex.label.color='steelblue'
)


#################################
# Visualize avg snp differences #
#################################

d <- as.matrix(popdataset.gi_dist)
sc <- as.character(strata(popdataset.gi)$subcluster)

idx  <- which(lower.tri(d), arr.ind = TRUE)
pairs <- data.frame(
  dist = d[lower.tri(d)],
  type = ifelse(sc[idx[,1]] == sc[idx[,2]], "within", "between"),
  grp  = ifelse(sc[idx[,1]] == sc[idx[,2]], sc[idx[,1]], "—")
)

library(ggplot2)
ggplot(pairs, aes(dist, fill = type)) +
  geom_histogram(binwidth = 5, position = "identity", alpha = 0.6) +
  theme_minimal()

# And per subcluster
ggplot(subset(pairs, type == "within"), aes(dist)) +
  geom_histogram(binwidth = 5) + facet_wrap(~grp, scales = "free_y")

near <- idx[d[lower.tri(d)] <= 10, ]
data.frame(a = rownames(d)[near[,1]], b = rownames(d)[near[,2]],
           snps = d[lower.tri(d)][d[lower.tri(d)] <= 10])


# Convert distance matrix to a long-format dataframe
dist_mat <- as.matrix(popdataset.gi_dist)
dist_long <- as.data.frame(as.table(dist_mat)) %>%
  rename(Sample1 = Var1, Sample2 = Var2, Distance = Freq) %>%
  filter(as.character(Sample1) < as.character(Sample2)) # Remove self-comparisons & duplicates

# Add metadata for Sample 1
dist_long <- dist_long %>%
  left_join(ordered_meta %>% select(Sample1 = Strain, Sub1 = subcluster, Epi1 = epidemic), by = "Sample1") %>%
  left_join(ordered_meta %>% select(Sample2 = Strain, Sub2 = subcluster, Epi2 = epidemic), by = "Sample2")

# Categorize comparisons (Within vs Between)
dist_long <- dist_long %>%
  mutate(
    Subcluster_Comp = ifelse(Sub1 == Sub2, paste("Within", Sub1), "Between Subclusters"),
    Epidemic_Comp = ifelse(Epi1 == Epi2, paste("Within", Epi1), "Between Epidemics")
  )

# Plot SNP distances by Epidemic type
ggplot(dist_long, aes(x = Epidemic_Comp, y = Distance, fill = Epidemic_Comp)) +
  geom_boxplot(outlier.alpha = 0.4) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Pairwise SNP Distances by Epidemic Type", y = "SNP Distance", x = "") +
  theme(legend.position = "none")

ggplot(dist_long, aes(x = Subcluster_Comp, y = Distance, fill = Subcluster_Comp)) +
  geom_boxplot(outlier.alpha = 0.4) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Pairwise SNP Distances by Epidemic Type", y = "SNP Distance", x = "") +
  theme(legend.position = "none")

##############################################
# Define complexes by a defensible threshold #
##############################################
d <- as.matrix(popdataset.gi_dist)
hist(d[lower.tri(d)], breaks = 100)
par(mar = c(5, 4, 4, 2) + 0.1)
thr <- seq(0, 300, by = 5)
n_cl <- sapply(thr, function(t) length(unique(cutree(hclust(as.dist(d), "single"), h = t))))
plot(thr, n_cl, type = "s", lwd = 2,
     xlab = "Single-linkage threshold (SNPs)",
     ylab = "Number of clusters",
     main = "Cluster count vs SNP threshold (Gubbins-filtered)")
grid()

thr  <- 0:60
n_cl <- sapply(thr, function(t) length(unique(cutree(hclust(as.dist(d), "single"), h = t))))
n_multi <- sapply(thr, function(t) { s <- table(cutree(hclust(as.dist(d), "single"), h = t)); sum(s > 1) })

plot(thr, n_cl, type = "s", lwd = 2,
     xlab = "Threshold (SNPs)", ylab = "Number of clusters")
data.frame(thr, n_cl, n_multi)[seq(1, 61, 5), ]


all_multi <- sapply(0:60, function(t) {
  s <- table(cutree(hclust(as.dist(d), "single"), h = t)); sum(s > 1) })
rle(all_multi)        # look for the longest run at 26

plot(0:60, all_multi, type = "s", lwd = 2,
     xlab = "Threshold (SNPs)", ylab = "Number of multi-isolate groups")
rect(15, par("usr")[3], 40, par("usr")[4], col = "#00000010", border = NA)
abline(v = 25, lty = 2, col = "red")


library(aricode)
hc  <- hclust(as.dist(d), "single")     # cluster once, reuse
ref20 <- cutree(hc, h = 20)

thr <- 5:40
ari <- sapply(thr, function(t) ARI(ref20, cutree(hc, h = t)))

par(mar = c(5, 4, 4, 2) + 0.1)          # in case MSN margins are still set

plot(thr, ari, type = "l", lwd = 2, ylim = c(0, 1),
     xlab = "Single-linkage threshold (SNPs)",
     ylab = "ARI vs. partition at 20 SNPs",
     main = "Stability of clonal group membership")

# Shade where ARI >= 0.9, i.e. the robust window
stable <- thr[ari >= 0.9]
rect(min(stable), 0, max(stable), 1, col = "#00000012", border = NA)
abline(h = 0.9, lty = 3)
abline(v = 20,  lty = 2, col = "red")
lines(thr, ari, lwd = 2)                # redraw over the shading
points(thr, ari, pch = 16, cex = 0.5)

legend("bottomleft", bty = "n",
       legend = c("ARI", "Reference (20 SNPs)", "ARI = 0.9"),
       col = c("black", "red", "black"), lty = c(1, 2, 3), lwd = c(2, 1, 1))

range(stable)

#################################
# Characterize 26 clonal groups #
#################################
grp <- cutree(hc, h = 20)
table(table(grp))                    # size distribution

names(table(grp)[table(grp) >= 2])

length(table(grp)[table(grp) >= 2])

table(grp, sc)                       # groups × subcluster


multi <- names(table(grp)[table(grp) >= 2])

cg <- data.frame(
  Strain     = names(grp),
  group_raw  = as.character(grp),
  stringsAsFactors = FALSE
)
cg <- cg[cg$group_raw %in% multi, ]

# Renumber as CG1, CG2, ... ordered by size (largest first) for readable labels
ord <- names(sort(table(cg$group_raw), decreasing = TRUE))
cg$clonal_group <- factor(cg$group_raw, levels = ord,
                          labels = paste0("CG", seq_along(ord)))




# Attach metadata — ordered_meta is already aligned to indNames()
m <- ordered_meta[match(cg$Strain, ordered_meta$Strain), ]
cg$subcluster <- m$subcluster
cg$epidemic   <- m$epidemic
cg$Site       <- m$Site
cg$Host       <- m$Host


cg <- cg[order(cg$clonal_group), c("clonal_group", "Strain",
                                   "subcluster", "epidemic", "Site", "Host")]
write.csv(cg, "Results/clonal_groups_20SNP.csv", row.names = FALSE)


library(dplyr)
cg_summary <- cg %>%
  group_by(clonal_group) %>%
  summarise(n          = n(),
            subcluster = paste(unique(subcluster), collapse = "; "),
            epidemic   = paste(unique(epidemic),   collapse = "; "),
            sites      = paste(sort(unique(Site)), collapse = ", "),
            hosts      = paste(sort(unique(Host)), collapse = ", "),
            max_snp    = max(as.dist(d[Strain, Strain])),
            .groups = "drop")
cg_summary
write.csv(cg_summary, "Results/clonal_group_summary.csv", row.names = FALSE)


# Repeat MSN
lookup <- setNames(as.character(cg$clonal_group), cg$Strain)

build_msn <- function(gi, strat, cols) {
  setPop(gi) <- strat
  pal <- function(n) unname(cols[popNames(gi)])
  dd  <- diss.dist(gi, percent = FALSE, mat = FALSE)
  list(gi = gi, msn = poppr.msn(gi, dd, palette = pal,
                                showplot = FALSE, include.ties = TRUE))
}

sub <- build_msn(popdataset.gi, ~subcluster, clustercolors)
epi <- build_msn(popdataset.gi, ~epidemic,  epicolors)

g     <- sub$msn$graph
g_epi <- epi$msn$graph
stopifnot(vcount(g) == vcount(g_epi), identical(V(g)$size, V(g_epi)$size))

node_style <- function(graph) {
  pies <- V(graph)$pie; pcol <- V(graph)$pie.color
  list(shape = ifelse(lengths(pies) > 1, "pie", "circle"),
       col   = sapply(seq_along(pies), function(i) pcol[[i]][which.max(pies[[i]])]),
       pie   = pies, pcol = pcol)
}
s_sub <- node_style(g)
s_epi <- node_style(g_epi)

## ---- 3. Map nodes to clonal groups ----------------------------------------
mlg_vec   <- mlg.vector(popdataset.gi)
node_mlgs <- as.numeric(V(g)$label)        # verify: names(vertex_attr(g))
strains_per_node <- lapply(node_mlgs, function(m) indNames(popdataset.gi)[mlg_vec == m])

node_strains <- strsplit(as.character(V(g)$name), "[|,;]\\s*")   # adjust delimiter
node_lab <- sapply(node_strains, function(s) {
  gs <- unique(na.omit(lookup[trimws(s)]))
  if (length(gs) == 0) NA_character_ else paste(gs, collapse = "/")
})
in_cg <- !is.na(node_lab)
cat(sum(in_cg), "of", vcount(g), "nodes in a clonal group\n")

## ---- 4. Plot: halo + ring + disc + labels ---------------------------------
set.seed(10)
lay <- layout_with_lgl(g)

base_size <- sqrt(V(g)$size) * 5
ring      <- 1.5
halo      <- 1.9

pdf("Results/MSN_lineage_haplotype_clonalgroup.pdf", width = 12, height = 12)
par(mar = c(0, 0, 0, 0))

# Layer 0: halo marking clonal-group membership
#plot(g, layout = lay,
#     vertex.shape = "circle",
#     vertex.color = ifelse(in_cg, "#2b2b2b", NA),
#     vertex.size  = base_size * halo,
#     vertex.frame.color = NA, vertex.label = NA,
#     edge.color = NA)

# Layer 1: edges + outer ring = epidemic haplotype
#plot(g, layout = lay, add = TRUE,
plot(g, layout = lay,
     vertex.shape = s_epi$shape, vertex.color = s_epi$col,
     vertex.pie = s_epi$pie, vertex.pie.color = s_epi$pcol,
     vertex.size = base_size * ring, vertex.frame.color = "black",
     vertex.label = NA,
     edge.color = E(g)$color, edge.width = 2,
     edge.label = E(g)$weight, edge.label.cex = 0.7,
     edge.label.color = "blue", edge.label.family = "Helvetica")

# Layer 2: inner disc = subcluster, with clonal-group labels
plot(g, layout = lay, add = TRUE,
     vertex.shape = s_sub$shape, vertex.color = s_sub$col,
     vertex.pie = s_sub$pie, vertex.pie.color = s_sub$pcol,
     vertex.size = base_size, vertex.frame.color = "white",
     vertex.label = node_lab, vertex.label.cex = 0.55,
     vertex.label.color = "white", vertex.label.font = 2,
     vertex.label.dist = 0, edge.color = NA)

legend("topleft", title = "Lineage (fill)", legend = names(clustercolors),
       pt.bg = clustercolors, pch = 21, pt.cex = 2, bty = "n")
legend("topright", title = "MLSA haplotype (ring)", legend = names(epicolors),
       col = epicolors, pch = 1, pt.lwd = 5, pt.cex = 2.5, bty = "n")
#legend("topright", title = "Clonal group (\u226420 SNPs)",
#       legend = "member", col = "#2b2b2b", pch = 1, pt.lwd = 4,
#       pt.cex = 2.8, bty = "n")
dev.off()



pdf("Results/cluster2_MSN_subcluster_x_epidemic_x_clonal.pdf", width = 10, height = 10)
par(mar = c(0, 0, 0, 0))

dev.off()





# Check nesting
a <- cutree(hc, h = 25); 
b <- cutree(hc, h = 26)
which(table(a, b) > 0) arr.ind = TRUE)   # find the groups that fused



### 
# Stat
dist_long %>%
  group_by(Epidemic_Comp) %>%
  summarize(Mean_SNP_Diff = mean(Distance), SD = sd(Distance))



# Run rhierBAPS for getting assingment probability:
hb.results <- hierBAPS(snp.matrix, max.depth = 2, n.extra.rounds = Inf,quiet = TRUE, assignment.probs = TRUE)


table(hb.results$partition.df$`level 1`)

tail(hb.results$cluster.assignment.prob[[1]])


#write.csv(hb.results$partition.df, file = "data/hierbaps/hierbaps_partition_genomicSNPs.csv",
#          col.names = TRUE, row.names = FALSE)

save_lml_logs(hb.results, "data/hierbaps/hierbaps_logML_genomicSNPs.txt")



# Visualize
assignment_probs_matrix <- hb.results$cluster.assignment.prob[[2]]  # For level 2

#colnames(assignment_probs_matrix) <- paste0("Cluster", 1:7)

# ggplot2 prefers data in a "long" format
df_long <- as.data.frame(assignment_probs_matrix) %>%
  tibble::rownames_to_column("Individual") %>%
  pivot_longer(
    cols = starts_with("Cluster"),
    names_to = "Cluster",
    values_to = "Probability"
  )

# Convert Cluster to a factor for proper ordering in the plot (important for colors)
df_long$Cluster <- factor(df_long$Cluster)

df_ordered <- df_long %>%
  group_by(Individual) %>%
  arrange(desc(Probability), .by_group = TRUE) %>%
  mutate(Primary_Cluster = Cluster[which.max(Probability)]) %>%
  ungroup() %>%
  arrange(Primary_Cluster, Individual) %>%
  mutate(Individual = factor(Individual, levels = unique(Individual)))

ggplot(df_ordered, aes(x = Individual, y = Probability, fill = Cluster)) +
  geom_bar(stat = "identity", width = 1) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0)) +
  labs(
    title = "Population Structure from hierBAPS (Ordered by Primary Cluster)",
    x = "Individual",
    y = "Cluster Assignment Probability"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5),
    legend.position = "right"
  )


# 99% ANI for canareanse
clonal <- c(16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,17,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,18,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,16,19,16,16,16,16,16,16,16,16,20,20,21,21,21,21,21,21,21,16,22,22,22,22,16,16,16,16,23,24)
hist(clonal)
table(clonal)
plot(table(clonal))

# 99.5% ANI for canareanse
clonal <- c(19,20,21,21,22,23,24,24,25,26,27,28,29,30,31,31,32,33,34,35,36,36,37,38,38,39,39,39,40,40,41,42,42,43,43,44,45,45,47,48,49,50,51,52,53,55,56,57,58,59,60,61,62,62,62,63,64,65,66,66,67,68,68,69,69,69,69,69,70,70,70,71,72,73,73,74,75,76,77,77,77,77,77,78,79,80,81,81,81,81,82,83,83,83,83,83,84,85,86,86,87,88,89,90,91,91,91,92,92,93,94,94,95,96,97,97,97,98,99,100,101,101,101,101,102,102,103,104,105,106)
hist(clonal)
table(clonal)
plot(table(clonal))
