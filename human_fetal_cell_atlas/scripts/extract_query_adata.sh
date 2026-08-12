#!/bin/bash
#$ -N bkQUERY
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/query_organ_adatas

REFERENCE_ADATA_PATH=$1

source $HOME/setenv/miniconda_arm.sh

echo "  Reference adata:     ${REFERENCE_ADATA_PATH}"
echo "  Processed directory: ${PROCESSED_DIR}"
echo "  Output directory:    ${OUTPUT_DIR}"

python extract_query_adatas.py \
-r $REFERENCE_ADATA_PATH \
-p $PROCESSED_DIR \
-o $OUTPUT_DIR