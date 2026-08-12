#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkEXTRACT
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

ADATA_PATH=$1
MODEL=$2
OUTPUT_PATH=$3

echo $ADATA_PATH
echo $MODEL
echo $OUTPUT_PATH

python extract_embeddings_from_adata.py \
-a $ADATA_PATH \
-m $MODEL \
-o $OUTPUT_PATH
