#!/bin/bash
#$ -S /bin/bash
#$ -N bkUMAP
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

ADATA_PATH=$1
SUBSAMPLE_PATH=$2
OUTPUT_PATH=$3

python umap_processing_milk_subsamples.py \
-a $ADATA_PATH \
-s $SUBSAMPLE_PATH \
-o $OUTPUT_PATH
