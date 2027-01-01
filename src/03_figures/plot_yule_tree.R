library("ggtree")
library("treeio")
library('ggnewscale')
library('ggplot2')
library("ggtreeExtra")
library("ggbreak")
library("scales")


mcc <- read.beast(file = "data/beast/Only_Bcan/complete_genome/Yule_canariense_japonicum/repeat_yule/run1_yule_100M_true_japonicum_outgroup_plus_const-gubbins_out.trees.mcc")



p <- ggtree(mcc) + 
  geom_tiplab() +
  geom_range(range='height_0.95_HPD', color='dodgerblue', alpha=.6, size=1, center='height') +
  coord_cartesian(clip="off") 

# 2. Pass the completed plot object to revts()
revts(p) + 
  scale_x_continuous(breaks = scales::pretty_breaks(n = 6), labels = abs) +
  theme_tree2()  + hexpand(0.1)

ggsave("data/beast/Only_Bcan/complete_genome/Yule_canariense_japonicum/repeat_yule/yule_tree_repeat.pdf", width=12, height=8)
