#!/bin/bash

#generax --prefix nolL --rec-model UndatedDTL --species-tree cleaned_chr.core108.root.tree --strategy SPR --families test.ff --max-spr-radius 5 --reconcile

for file in `ls -1 *fna`
do
	strain=`echo $file | sed "s/\.fna//g"`
	generax --prefix $strain  --rec-model UndatedDTL --species-tree cleaned_chr.core108.root.tree --strategy SPR --families ${file}.ff --max-spr-radius 5 --reconcile
done
