from Bio import SeqIO
import pandas as pd

meta = pd.read_csv('data/gubbins/strain_id.txt', sep='\t', header=None)
meta = meta.set_index(0)

updated_records = []

# Gubbins file: data/gubbins/epidemic_brady_canareanse/gubbins_out.filtered_polymorphic_sites.fasta
# 4 gene based CHR: data/beast/4_gene_CHR/chr.meta.concatenated.fasta
for seq_record in SeqIO.parse('data/beast/Only_Bcan/complete_genome/historical_strains/core.aln', 'fasta'):
    if str(seq_record.id) not in   list(meta.index):
        print(seq_record.id, 'not in meta!')
    else:
        try:
            sampling_year = int(meta.loc[str(seq_record.id), 1])
            seq_record.id = f"{seq_record.id}__{sampling_year}"
            seq_record.annotations["molecule_type"] = "DNA"
            seq_record.description = ""
            updated_records.append(seq_record)
        except:
            continue

print(len(updated_records))

SeqIO.write(updated_records, 'data/beast/Only_Bcan/complete_genome/historical_strains/core_historic_dated.aln', 'fasta')
