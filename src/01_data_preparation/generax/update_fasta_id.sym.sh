#!/bin/bash

for file in `ls -1 *fasta`
do
	sed -i.bak "s/\./_/g" $file
done
