# Community Ecology and Phylogenetics


# I'm following this tutorial: http://ib.berkeley.edu/courses/ib200/2016/labs/14/lab14.R
# Also Picante manual: https://cran.r-project.org/web/packages/picante/vignettes/picante-intro.pdf

###############################################
# Analyzing NRI and NTI for Epidemic analysis #
###############################################

library(picante)
library(ggtree)
library(treeio)
library(phangorn)

# Load tree
#chrTree <- read.tree('data/tanglegram/chr.meta.unique.treefile')
#chrTree <- midpoint(chrTree)
#symTree <- read.tree('data/tanglegram/sym.meta.unique.treefile')
#symTree <- midpoint(symTree)

droplist <- c("05LoS24R8_1", "05LoS21R5_36", "AcS313B.2.1", "13LoS28_1", "19AcAm127.2.1",
              "19AcS121A.2.1", "inoc15-2", "CW1", "05LoS21R1_14", "05LoS23R3_45", "05LoS25R5_28",
              "05LoS24R3_28", "11LoS20_4", "19AcNV333.3.1", "11LoS11_3", "13LoS78_1", "05LoS24R3_29",
              "05LoS21R3_23", "09LoS38R4_7", "05LoS16R2_18", "05LoS16R3_25", "05LoS24R8_1", "05LoS21R5_36",
              "05LoS21R1_14", "05LoS25R5_28", "05LoS24R3_28", "05LoS24R3_29", "05LoS21R3_23", "05LoS24R8_1",
              "05LoS21R5_36", "05LoS21R1_14", "05LoS25R5_28", "05LoS24R3_28", "05LoS24R3_29", "05LoS21R3_23")

chrTree <- read.iqtree('data/core_genes_MLSA/CHR/filterPy.partition.rxml.treefile')
chrTree <- midpoint(chrTree@phylo)

symTree <- read.iqtree('data/core_genes_MLSA/SYM/partitions.txt.treefile')
symTree <- midpoint(symTree@phylo)


par(mfrow = c(1, 2))
plot(chrTree, show.tip.label = FALSE, main='CHR tree')
plot(symTree, show.tip.label = FALSE, main='SYM tree')


# Prepare community
meta <- read.csv('data/meta/meta_clade.csv')
#meta <- read.csv('data/meta/meta_all.csv')
dim(meta)

# Need to update the tip-labels so that all tip labels have the same strain name formate, not the strain code
chrTree$tip.label[which(chrTree$tip.label == '62-1')] <- '05LoS24R8_1'
chrTree$tip.label[which(chrTree$tip.label == '15-2')] <- '05LoS21R6_41'
chrTree$tip.label[which(chrTree$tip.label == 'inoc4-2')] <- '05LoS21R5_36'
chrTree$tip.label[which(chrTree$tip.label == '17')] <- '05LoS21R1_14'
chrTree$tip.label[which(chrTree$tip.label == '48-1')] <- '05LoS25R5_28'
chrTree$tip.label[which(chrTree$tip.label == 'inoc2')] <- '05LoS24R3_28'
chrTree$tip.label[which(chrTree$tip.label == 'inoc1')] <- '05LoS24R3_29'
chrTree$tip.label[which(chrTree$tip.label == '21')] <- '05LoS21R3_23'

symTree$tip.label[which(symTree$tip.label == '3')] <- '05LoS23R5_4'
symTree$tip.label[which(symTree$tip.label == '2')] <- '05LoS24R3_28'
symTree$tip.label[which(symTree$tip.label == '1')] <- '05LoS24R3_29'
symTree$tip.label[which(symTree$tip.label == '11LoS29')] <- '11LoS29_1'
symTree$tip.label[which(symTree$tip.label == '13LoS18')] <- '13LoS18_3'
symTree$tip.label[which(symTree$tip.label == '11LoS32')] <- '11LoS32_1'
symTree$tip.label[which(symTree$tip.label == '12LoS21')] <- '12LoS21_12'
symTree$tip.label[which(symTree$tip.label == '13LoS58')] <- '13LoS58_2'
symTree$tip.label[which(symTree$tip.label == '13LoS14')] <- '13LoS14_2'
symTree$tip.label[which(symTree$tip.label == '13LoS15')] <- '13LoS15_1'
symTree$tip.label[which(symTree$tip.label == '13LoS100')] <- '13LoS100_1'
symTree$tip.label[which(symTree$tip.label == '13LoS16')] <- '13LoS16_4'
symTree$tip.label[which(symTree$tip.label == '13LoS69')] <- '13LoS69_3'
symTree$tip.label[which(symTree$tip.label == '13LoS104')] <- '13LoS104_4'
symTree$tip.label[which(symTree$tip.label == '05LoS8')] <- '05LoS8_14'
symTree$tip.label[which(symTree$tip.label == '09LoS35')] <- '09LoS35_1'
symTree$tip.label[which(symTree$tip.label == '11LoS8')] <- '11LoS8_1'
symTree$tip.label[which(symTree$tip.label == '13LoS98')] <- '13LoS98_3'
symTree$tip.label[which(symTree$tip.label == '11LoS13')] <- '11LoS13_1'
symTree$tip.label[which(symTree$tip.label == '11LoS21')] <- '11LoS21_3'
symTree$tip.label[which(symTree$tip.label == '09LoS40')] <- '09LoS40_3'
symTree$tip.label[which(symTree$tip.label == '05LoS23R7_12')] <- '05LoS23R7_12'
symTree$tip.label[which(symTree$tip.label == '09LoS43')] <- '09LoS43_2'
symTree$tip.label[which(symTree$tip.label == '05LoS21R6')] <- '05LoS21R6_43'
symTree$tip.label[which(symTree$tip.label == '05LoS22')] <- '05LoS22_10'
symTree$tip.label[which(symTree$tip.label == '11LoS15')] <- '11LoS15_1'
symTree$tip.label[which(symTree$tip.label == '11LoS17')] <- '11LoS17_12'
symTree$tip.label[which(symTree$tip.label == '09LoS42')] <- '09LoS42_2'


#problematic: 3, 11LoS31, 11LoS33, 13LoS70, 05LoS1, 05LoS16R10, 05LoS3, 05LoS16R1, 09LoS36, 05LoS23, 11LoS20, 11LoS14,11LoS28, 05LoS14

# Which tips are mismatch with meta
for (i in chrTree$tip.label){
  if (!(i %in% meta$Strain)){
    print(i)
  }
}

symDrop <- c()

for (i in symTree$tip.label){
  if (!(i %in% meta$Strain)){
    symDrop <- c(symDrop, i)
  }
}


# Drop tips not present in meta
chrTree <- drop.tip(chrTree, droplist)
symTree <- drop.tip(symTree, symDrop)


# Update both tree Phylo object's tip name from isolate to haplotype name
meta.sub <- meta[which(meta$Strain %in% chrTree$tip.label), c('CHR_haplotype', 'Strain')]
meta.sub <- meta.sub[order(match(meta.sub$Strain, chrTree$tip.label)), ]
meta.sub$treetip <- chrTree$tip.label
chrTree$tip.label <- meta.sub$Strain

meta.sub <- meta[which(meta$Strain %in% symTree$tip.label), c('SYM_haplotype', 'Strain')]
meta.sub <- meta.sub[order(match(meta.sub$Strain, symTree$tip.label)), ]
meta.sub$treetip <- symTree$tip.label
symTree$tip.label <- meta.sub$Strain


# Distance matrix
phydistChr <- cophenetic(chrTree)
phydistSym <- cophenetic(symTree)

## Community by host X CHR haplotype
commHostCHR <- as.matrix(table(meta$Host, meta$Strain))
commHostSYM <- as.matrix(table(meta$Host, meta$Strain))
commHostCHR <- commHostCHR[,which(colnames(commHostCHR) %in% chrTree$tip.label)]
commHostSYM <- commHostSYM[,which(colnames(commHostSYM) %in% symTree$tip.label)]

## Community by site
commSiteCHR <- as.matrix(table(meta$Site, meta$Strain))
commSiteSYM <- as.matrix(table(meta$Site, meta$Strain))
commSiteCHR <- commSiteCHR[,which(colnames(commSiteCHR) %in% chrTree$tip.label)]
commSiteSYM <- commSiteSYM[,which(colnames(commSiteSYM) %in% symTree$tip.label)]


# Order community by host
commOrderChr <- commHostCHR[, chrTree$tip.label]
commOrderSym <- commHostSYM[, symTree$tip.label]

# Viz CHR
par(mfrow = c(3, 3))
for (i in row.names(commOrderChr)) {
  plot(chrTree, show.tip.label = FALSE, main = i)
  tiplabels(tip = which(commOrderChr[i, ] > 0), pch = 19, cex = 2)
}
mtext('CHR haplotype distribution by host', side=1, line = 1, adj=3)

# Viz SYM
par(mfrow = c(3, 3))
for (i in row.names(commOrderSym)) {
  plot(symTree, show.tip.label = FALSE, main = i)
  tiplabels(tip = which(commOrderSym[i, ] > 0), pch = 19, cex = 2)
}
mtext('SYM haplotype distribution by host', side=1, line = 1, adj=3)




# Analyze CHR x Host
mpdChrHost <- ses.mpd(commOrderChr, phydistChr,null.model="taxa.labels", abundance.weighted = T)
mntdChrHost <- ses.mntd(commOrderChr, phydistChr,null.model="taxa.labels", abundance.weighted = T)

# Analyze SYM x Host
mpdSymHost <- ses.mpd(commOrderSym, phydistSym,null.model="taxa.labels", abundance.weighted = T)
mntdSymHost <- ses.mntd(commOrderSym, phydistSym,null.model="taxa.labels", abundance.weighted = T)


###########
# By Site #
###########

# Order 
commOrderChr <- commSiteCHR[, chrTree$tip.label]
commOrderSym <- commSiteSYM[, symTree$tip.label]

# Viz CHR
par(mfrow = c(5, 4))
for (i in row.names(commOrderChr)) {
  plot(chrTree, show.tip.label = FALSE, main = i)
  tiplabels(tip = which(commOrderChr[i, ] > 0), pch = 19, cex = 2)
}
mtext('CHR haplotype distribution by sampling site', side=1, line = 1, adj=-1)

# Viz SYM
par(mfrow = c(5, 4))
for (i in row.names(commOrderSym)) {
  plot(symTree, show.tip.label = FALSE, main = i)
  tiplabels(tip = which(commOrderSym[i, ] > 0), pch = 19, cex = 2)
}
mtext('SYM haplotype distribution by sampling site', side=1, line = 1, adj=-1)


# Analyze CHR x Site
mpdChrSite <- ses.mpd(commOrderChr, phydistChr,null.model="taxa.labels", abundance.weighted = T)
mntdChrSite <- ses.mntd(commOrderChr, phydistChr,null.model="taxa.labels", abundance.weighted = T)

# Analyze SYM x Site
mpdSymSite <- ses.mpd(commOrderSym, phydistSym,null.model="taxa.labels", abundance.weighted = T)
mntdSymSite <- ses.mntd(commOrderSym, phydistSym,null.model="taxa.labels", abundance.weighted = T)

###############################
# Phylogenetic beta diversity #
###############################
library(cluster)
par(mfrow = c(1, 1))

# Beta diversity by Host
comdistHostChr <- comdist(commHostCHR, phydistChr)
comdistHosstChr.cluster <- hclust(comdistHostChr)
plot(comdistHosstChr.cluster)


comdistHostSym <- comdist(commHostSYM, phydistSym)
comdistHostSym.cluster <- hclust(comdistHostSym)
plot(comdistHostSym.cluster)



# Beta diversity by Sampling Site
comdistSiteChr <- comdist(commSiteCHR, phydistChr)
comdistSiteChr.cluster <- hclust(comdistSiteChr)
plot(comdistSiteChr.cluster)


comdistSiteSym <- comdist(commSiteSYM, phydistSym)
comdistSiteSym.cluster <- hclust(comdistSiteSym)
plot(comdistSiteSym.cluster)




###############
# Doing AMOVA #
###############

library(BiodiversityR) # also loads vegan
library(poppr) 
library(ggplot2)
library(ggsci)
library(ggforce)
library(dplyr)
library(ggrepel)
library(ape)

#######
# CHR #
#######

# Genclone object 
dna <- read.dna("data/tree/seqs/chr.meta.concatenated.fasta", format = "fasta")
pop <- DNAbin2genind(dna)

# Meta file
meta <- read.csv('data/meta/meta_all.csv', header=T)
meta <- meta[,1:28]

# Matching strain names from meta to  the fasta file
meta$Sample<- meta$Strain
meta <- meta[meta$Strain %in% indNames(pop), ]
mat <- match(indNames(pop), meta$Sample)
meta <- meta[mat, ]

# Assigning population structure from meta
#strata(pop) <- meta[, c('Site',   'Host', 'CHR_haplotype', 'SYM_haplotype')]
strata(pop) <- meta[, c('Site',   'Host')]

# Define the population
setPop(pop) <- ~ Site

# Convert to GenClone object
pop <- as.genclone(pop)

# AMOVA
amova <- poppr.amova(pop, ~Site/Host, clonecorrect = T)
amovaSig <-randtest(amova, nrepet = 999) 
plot(amovaSig)

# Randomize population structure
pop.rand <- pop
strata(pop.rand) <- strata(pop)[sample(nInd(pop)),]

amova.rand <- poppr.amova(pop.rand, ~Site/Host, clonecorrect=T)
amovaSig.rand <-randtest(amova.rand, nrepet = 999) 
plot(amovaSig.rand)

#######
# SYM #
#######

# Genclone object 
dna <- read.dna("data/tree/seqs/sym.meta.concatenated.fasta", format = "fasta")
pop <- DNAbin2genind(dna)

# Meta file
meta <- read.csv('data/meta/meta_all.csv', header=T)
meta <- meta[,1:28]

# Matching strain names from meta to  the fasta file
meta$Sample<- meta$Strain
meta <- meta[meta$Strain %in% indNames(pop), ]
mat <- match(indNames(pop), meta$Sample)
meta <- meta[mat, ]

# Assigning population structure from meta
strata(pop) <- meta[, c('Site',   'Host', 'CHR_haplotype', 'SYM_haplotype')]

# Define the population
setPop(pop) <- ~ Site

# Convert to GenClone object
pop <- as.genclone(pop)

# AMOVA
amova <- poppr.amova(pop, ~Site/Host, clonecorrect=T)
amovaSig <-randtest(amova, nrepet = 999) 
plot(amovaSig)

# Randomize population structure
pop.rand <- pop
strata(pop.rand) <- strata(pop)[sample(nInd(pop)),]

amova.rand <- poppr.amova(pop.rand, ~Site/Host, clonecorrect=T)
amovaSig.rand <-randtest(amova.rand, nrepet = 999) 
plot(amovaSig.rand)

#######################################
# AMOVA on 100+ CHR and 20+ SYM genes #
#######################################
#######
# CHR #
#######
# Genclone object 
dna <- read.dna("data/core_gene_alignments/chr_107_gene.aln.fasta", format = "fasta")
pop <- DNAbin2genind(dna)

# Meta file
meta <- read.csv('data/meta/meta_all.csv', header=T)
meta <- meta[,1:28]

# Matching strain names from meta to  the fasta file
meta$Sample<- meta$Strain
meta <- meta[meta$Strain %in% indNames(pop), ]
mat <- match(indNames(pop), meta$Sample)
meta <- meta[mat, ]

# Assigning population structure from meta
#strata(pop) <- meta[, c('Site',   'Host', 'CHR_haplotype', 'SYM_haplotype')]
strata(pop) <- meta[, c('Site',   'Host')]

# Define the population
setPop(pop) <- ~ Site

# Convert to GenClone object
pop <- as.genclone(pop)

# AMOVA
amova <- poppr.amova(pop, ~Site/Host, clonecorrect = T)
amovaSig <-randtest(amova, nrepet = 999) 
plot(amovaSig)

# Randomize population structure
pop.rand <- pop
strata(pop.rand) <- strata(pop)[sample(nInd(pop)),]

amova.rand <- poppr.amova(pop.rand, ~Site/Host, clonecorrect=T)
amovaSig.rand <-randtest(amova.rand, nrepet = 999) 
plot(amovaSig.rand)


#######
# SYM #
#######
# Genclone object 
dna <- read.dna("data/core_gene_alignments/sym_concat.fasta", format = "fasta")
pop <- DNAbin2genind(dna)

# Matching strain names from meta to  the fasta file
meta$Sample<- meta$Strain
meta <- meta[meta$Strain %in% indNames(pop), ]
mat <- match(indNames(pop), meta$Sample)
meta <- meta[mat, ]

# Assigning population structure from meta
#strata(pop) <- meta[, c('Site',   'Host', 'CHR_haplotype', 'SYM_haplotype')]
strata(pop) <- meta[, c('Site',   'Host')]

# Define the population
setPop(pop) <- ~ Site

# Convert to GenClone object
pop <- as.genclone(pop)

# AMOVA
amova <- poppr.amova(pop, ~Site/Host, clonecorrect = T)
amovaSig <-randtest(amova, nrepet = 999) 
plot(amovaSig)

# Randomize population structure
pop.rand <- pop
strata(pop.rand) <- strata(pop)[sample(nInd(pop)),]

amova.rand <- poppr.amova(pop.rand, ~Site/Host, clonecorrect=T)
amovaSig.rand <-randtest(amova.rand, nrepet = 999) 
plot(amovaSig.rand)

