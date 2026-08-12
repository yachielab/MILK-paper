#!/bin/bash
#$ -N bkUMAPE
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

ADATA_PATH=$1
OUTPUT_PATH=$2

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples

source $HOME/setenv/miniconda_arm.sh

echo "  ADATA file:           ${ADATA_PATH}"
echo "  Subsamples directory: ${SUBSAMPLES_DIR}"
echo "  Output file:          ${OUTPUT_PATH}"

python extract_integrated_umap.py \
-a $ADATA_PATH \
-s $SUBSAMPLES_DIR \
-o $OUTPUT_PATH