#!/bin/bash
#$ -N bkUMAP
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

QUERY_ADATA_PATH=$1
REFERENCE_ADATA_PATH=$2
OUTPUT_PATH=$3

echo $QUERY_ADATA_PATH
echo $REFERENCE_ADATA_PATH
echo $OUTPUT_PATH

python umap_projection_of_query_to_reference.py \
-q $QUERY_ADATA_PATH \
-r $REFERENCE_ADATA_PATH \
-o $OUTPUT_PATH