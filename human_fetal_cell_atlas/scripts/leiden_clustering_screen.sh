#!/bin/bash
#$ -N bkLEIDEN
#$ -l s_vmem=32G
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

ADATA_PATH=$1
RESOLUTION=$2
OUTPUT_PATH=$3

source $HOME/setenv/miniconda.sh

echo "leiden_clustering_screen"
echo "  Input ADATA path: ${ADATA_PATH}"
echo "  Resolution: ${RESOLUTION}"
echo "  Output results file: ${OUTPUT_PATH}"

python leiden_clustering_screen.py \
-a $ADATA_PATH \
-r $RESOLUTION \
-o $OUTPUT_PATH