#!/bin/bash
CMD=$1

unset PERL5LIB
unset PYTHONPATH

eval "$(/nfs7/BPP/Weisberg_Lab/lab_members/rahman/opt/miniconda3/condabin/conda shell.bash hook)"

conda activate structure                #/nfs7/BPP/Weisberg_Lab/lab_members/rahman/opt/conda/envs/structure

$CMD
