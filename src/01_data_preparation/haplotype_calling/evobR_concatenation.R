# Concatenation

library(evobiR)


setwd('data/haplotype_calling/chr_aln/')

SuperMatrix(missing='-', prefix='concatenated', save=T)


##############

library(chopper)
concatenateAlignments(pattern = '.aln.fasta', path='data/haplotype_calling/8_genes/CHR/', 
                      input.format='fasta',
                      standardize = T,
                      output='data/haplotype_calling/8_genes/CHR/catenate.fasta', 
                      partition = 'data/haplotype_calling/8_genes/CHR/catenate.part', 
                      colsep="", partition.format="raxml")


###########
# Doing population genetics
###########

library(PopGenome)
GENOME.class <- readData('../combined/')

GENOME.class


# How many sites were analyzed in each alignment ?
GENOME.class@n.sites
GENOME.class@region.names
get.sum.data(GENOME.class)


# Tajima's D
GENOME.class <- neutrality.stats(GENOME.class)
GENOME.class@Tajima.D

# Diversity stat
GENOME.class <- diversity.stats(GENOME.class)
GENOME.class <- F_ST.stats(GENOME.class)

GENOME.class@region.stats@nucleotide.diversity

