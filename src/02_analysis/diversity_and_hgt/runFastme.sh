#!/bin/bash

PROT_ALN_DIR="HGT/sym"
OUTDIR=""
MODEL="JTT"

convert="fasta2phylip.pl"

for f in `ls -1 *.phy`;
do
        gene=`basename $f`
        #perl $convert $f > ${gene}.phy
        #{ echo "convering ${f} to phylip format failed"; exit 1; }
        echo "fastme -i ${gene} -p $MODEL -c -T 8 -O ${gene}.dists"
            #|| { echo "running fastme on ${f} failed"; exit 1; }"
        #rm ${gene}.phy
done
