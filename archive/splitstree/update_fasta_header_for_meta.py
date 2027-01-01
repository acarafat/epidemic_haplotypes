from Bio import SeqIO
import pandas as pd

# Load meta
meta = pd.read_csv("data/meta/meta_clade.csv")
meta = meta.set_index('Strain')



# Process fasta
chr = []

for seq_record in SeqIO.parse('data/core_gene_alignments/chr_107_gene.aln.fasta', 'fasta'):
    strain = seq_record.id
    # Get traits
    host = meta.loc[strain, 'Host_short']
    site = meta.loc[strain, 'Site']
    spp = meta.loc[strain, 'CHR.clade'].replace(' ','')
    haplotype=meta.loc[strain, 'CHR_haplotype']

    # Update
    seq_record.description = ''
    seq_record.id = f'{strain}|{host}|{site}|{spp}|{haplotype}'


    chr.append(seq_record)


SeqIO.write(chr, 'data/core_gene_alignments/chr_107_gene.traits.aln.fasta', 'fasta')
