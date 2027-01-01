#!/bin/bash

for file in `ls -1 *fna`
do
	sed -i.bak "s/\./_/g" $file
done
