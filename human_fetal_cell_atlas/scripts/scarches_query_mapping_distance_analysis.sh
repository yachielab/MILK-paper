#!/bin/bash
#$ -N bkSCARCH
#$ -pe def_slot 4
#$ -cwd
#$ -j y
#$ -o qsub_files

QUERY_ADATA_PATH=$1
REFERENCE_MODEL_PATH=$2
REFERENCE_ADATA_PATH=$3
OUTPUT_PATH=$4

NUMBA_NUM_THREADS=4

source $HOME/setenv/scvi_tools.sh

echo "scArches mapping query to reference atlas (complete pipeline)"
echo "  Query adata: ${QUERY_ADATA_PATH}"
echo "  Reference model path: ${REFERENCE_MODEL_PATH}"
echo "  Reference adata path: ${REFERENCE_ADATA_PATH}"
echo "  Output path: ${OUTPUT_PATH}"

python scarches_query_mapping_distance_analysis.py \
-q $QUERY_ADATA_PATH \
-r $REFERENCE_MODEL_PATH \
-R $REFERENCE_ADATA_PATH \
-T 4 \
-o $OUTPUT_PATH