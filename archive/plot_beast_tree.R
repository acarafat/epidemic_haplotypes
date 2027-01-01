library(ape)
library(ggplot2)
library(treeio)
library(ggtree)



mytab <- read.table('data/meta/meta_clade.csv', header=TRUE, sep=",",quote="")

mytab$epidemic <- 'Not Epidemic'
mytab[which(mytab$CHR_haplotype == "K1_R1_I1_G1"),]$epidemic <- "Epidemic"

head(mytab)

row.names(mytab)<-mytab$Strain

mytree <- read.beast("data/beast/repeat3/run4_40Mburnin.mcc")

mytree@phylo$tip.label <- gsub("__.*$", "", mytree@phylo$tip.label)

#pdf("M081clade_beast_strict_100m_5reps_ggtree_annot.pdf",width=12,height=12)

ggtree(mytree, mrsd="2023-01-01") %<+% mytab +
  theme_tree2() +
  geom_tiplab(size=2, aes(x=x+800), color='grey') +
  geom_tippoint(aes(label=epidemic, color=epidemic, x=x+500), alpha=.6) +
  geom_range(range='height_0.95_HPD', color='purple', alpha=.6, size=1) +
  #annotate(geom = "rect", xmin = 1885, xmax = 1886, ymin = 0, ymax = 105, fill = "gray", colour = NA, alpha = 0.2) +
  #annotate(geom = "rect", xmin = 1931, xmax = 1933, ymin = 0, ymax = 105, fill = "gray", colour = NA, alpha = 0.2) +
  #annotate(geom = "rect", xmin = 1939, xmax = 1945, ymin = 0, ymax = 105, fill = "gray", colour = NA, alpha = 0.2) +
  #annotate(geom = "rect", xmin = 1946, xmax = 1948, ymin = 0, ymax = 105, fill = "gray", colour = NA, alpha = 0.2) +
  #annotate(geom = "rect", xmin = 1974, xmax = 1975, ymin = 0, ymax = 105, fill = "gray", colour = NA, alpha = 0.2) +
  #annotate(geom = "rect", xmin = 1976, xmax = 1979, ymin = 0, ymax = 105, fill = "gray", colour = NA, alpha = 0.2) #+
  scale_x_continuous(breaks=c(-60000, -40000, -20000, 0, 2025),
                     labels=c('-60000', '-40000', '-20000', '0', '2025'))

#dev.off()