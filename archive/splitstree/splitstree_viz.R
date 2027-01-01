###################
# Plot splitstree #
###################

library(tanggle)
library(phangorn)
library(ggtree)


# CHR splitstree

spl <- phangorn::read.nexus.splits('data/core_gene_alignments/chr_107_gene.aln.stree6')
Nnet <- phangorn::as.networx(spl)


# Dominant haplotype
CHR_dominance_list <- c('K1_R1_I1_G1', 'K1_R1_I3_G1', 'K1_R3_I1_G1', 'K1_R1_I6_G1', 'K18_R1_I1_G1', 'K21_R23_I55_G4')
SYM_dominance_list <- c('D12_A1_L1_Z1', 'D16_A14_L1_Z6', 'D53_A9_L7_Z3', 'D23_A21_L1_Z3', 'D8_A28_L17_Z3')


# Meta file
meta <- read.table('data/meta/meta_clade.csv', sep=',', header = T)

p <- ggsplitnet(Nnet) %<+% meta

#p + geom_tippoint(aes(color=Host))
p + geom_tippoint(aes(subset=c(CHR_haplotype %in% CHR_dominance_list), color=CHR_haplotype))

plot(Nnet, "2D", show = F)

##################
# SYM splitstree #
##################
spl <- phangorn::read.nexus.splits('data/core_gene_alignments/sym_concat.stree6')
Nnet <- phangorn::as.networx(spl)

spl <- phangorn::read.nexus.networx('data/core_gene_alignments/sym_concat-splitnetwork.nexus')

p <- ggsplitnet(Nnet, ladderize = T) %<+% meta

#p + geom_tippoint(aes(color=Host))
p + geom_tippoint(aes(subset=c(SYM_haplotype %in% SYM_dominance_list), color=SYM_haplotype))

plot(Nnet, "2D", show = F)
