#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkMTREEA
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

ADATA_PATH=$1
MILK_DIR=$2
OUTPUT_PATH=$3

echo "ADATA file: ${ADATA_PATH}"
echo "MILK directory: ${MILK_DIR}"
echo "Output path: ${OUTPUT_PATH}"

python milk_tree_clade_analysis.py \
-a $ADATA_PATH \
-m $MILK_DIR \
-o $OUTPUT_PATH
