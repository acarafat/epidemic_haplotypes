from Bio import SeqIO
import os

#fasta =  '395742_leuS.dedup.fna'

filtered = []
stopcodon = ('TAG', 'TAA', 'TGA')
length = []

count = 0

def most_frequent(List):
    return max(set(List), key = List.count)

for fasta in os.listdir('input/'):
    if fasta.endswith('fna'):
        for seq_record in SeqIO.parse('input/'+fasta, 'fasta'):
             seq = str(seq_record.seq)
             seqid = seq_record.id
             count += 1
             if not seqid.startswith('WP'):
                 if seq.startswith('ATG'):
                     if seq.endswith(stopcodon):
                         filtered.append(seq_record)
                         length.append(len(seq))


    print(count, len(length))
    #print(length)

    threshold = most_frequent(length)

    fineFiltered = []

    for i in filtered:
        if len(i) == threshold:
            fineFiltered.append(i)


    SeqIO.write(fineFiltered, 'output/'+fasta, 'fasta')
