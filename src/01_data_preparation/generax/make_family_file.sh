#!/bin/bash

for file in `ls -1 *treefile`
do
	aln=`basename $file | sed "s/\.treefile//g"`
	touch ${aln}.ff
	echo "[FAMILIES]" >> ${aln}.ff
	echo "- ${aln}" >> ${aln}.ff
	echo "starting_gene_tree = cleaned_${file}" >> ${aln}.ff
	echo "alignment = ${aln}" >> ${aln}.ff
	echo "subst_model = GTR+G" >> ${aln}.ff
	echo "mapping = ${file}.link" >> ${aln}.ff
done
