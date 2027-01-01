library(pegas)


chr_4gene_aln <- read.dna(file = 'data/beast/4_gene_CHR/chr.meta.concatenated.fasta', format='fasta')
sym_4gene_aln <- read.dna(file = 'data/tree/seqs/sym.meta.concatenated.fasta', format='fasta')

meta <- read.csv(file = 'data/meta/meta_all.csv')

#----------------------------------------------------------------------------
# Tajima's D overall on the core gene alignment
#----------------------------------------------------------------------------

# Compute Tajima's D# Cosym_alnmpute Tajima's D
tajima_result <- tajima.test(chr_4gene_aln)
print(tajima_result) # If significantly negative, it suggests a recent population expansion or positive selection.
nuc.div(chr_4gene_aln)


tajima_result <- tajima.test(sym_4gene_aln)
print(tajima_result) # If significantly negative, it suggests a recent population expansion or positive selection.
nuc.div(sym_4gene_aln)

# dnaK
seq <- read.dna(file='data/tree/seqs/dnaK.567.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)

# glnII
seq <- read.dna(file='data/tree/seqs/glnII.567.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)


# ITS
seq <- read.dna(file='data/tree/seqs/ITS.567.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)


# recA
seq <- read.dna(file='data/tree/seqs/recA.567.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)

# nodZ
seq <- read.dna(file='data/tree/seqs/nodZ.brady.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)

# nodL
seq <- read.dna(file='data/tree/seqs/nodL.brady.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)

# nodA
seq <- read.dna(file='data/tree/seqs/nodA.brady.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)

# nifD
seq <- read.dna(file='data/tree/seqs/nifD.brady.fasta.filter.fasta.aln', format='fasta')
seq <- seq[meta$Strain,]
dim(seq)

tajima.test(seq)
nuc.div(seq)




# 
# Comparative stat
#
chr <- read.csv("data/Tajimas_D/tajima_results_chr.csv")
sym <- read.csv("data/Tajimas_D/tajima_results_sym.csv")

head(chr)

dim(chr[which(chr$p_value.beta <= 0.05 & chr$D_value > 0),])
dim(chr[which(chr$p_value.beta <= 0.05 & chr$D_value < 0),])

dim(sym[which(sym$p_value.beta <= 0.05),])

dim(sym)

hist(chr$nucleotide_diversity)
summary(chr$nucleotide_diversity)


hist(sym$nucleotide_diversity)
summary(sym$nucleotide_diversity)

t.test(chr$nucleotide_diversity, sym$nucleotide_diversity)

t.test(chr$D_value, sym$D_value)

