library(ggtree)
library(treeio)
library(ggplot2)

beast_tree <- read.beast('data/beast/run1epidemic_mcc.trees')

ggtree(beast_tree, mrsd="2019-1-1") + 
  geom_tiplab() +
  scale_color_continuous(low='darkgreen', high='red') +
  theme(legend.position="right")

# Need to add host and epidemic haplotype layers