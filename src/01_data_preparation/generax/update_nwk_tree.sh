#!/bin/bash

for file in `ls -1 *treefile`; do 
	strain=`basename $file`
	python update_nwk_tipnames.py $file cleaned_${strain}
	python make_link_file.py cleaned_chr.core108.root.tree cleaned_$strain ${strain}.link
done
