#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N UPGMA
#$ -l s_vmem=32G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milkr

DISTANCE_PATH=$1

Rscript construct_upgma_tree.R $DISTANCE_PATH

conda deactivate