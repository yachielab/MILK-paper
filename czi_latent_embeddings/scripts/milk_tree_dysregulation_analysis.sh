#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkDYSREG
#$ -l s_vmem=64G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

ADATA_PATH=$1
CLADE_ANALYSIS_PATH=$2
NEGATIVE_THRESHOLD=$3
MIN_CELLS_CUTOFF=$4
OUTPUT_PATH=$5

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/representative_subsamples

echo "ADATA file: ${ADATA_PATH}"
echo "Clade analysis file: ${CLADE_ANALYSIS_PATH}"
echo "Negative threshold: ${NEGATIVE_THRESHOLD}"
echo "Minimum number of cells cutoff: ${MIN_CELLS_CUTOFF}"
echo "Output path: ${OUTPUT_PATH}"

python milk_tree_dysregulation_analysis.py \
-a $ADATA_PATH \
-c $CLADE_ANALYSIS_PATH \
-n $NEGATIVE_THRESHOLD \
-C $MIN_CELLS_CUTOFF \
-o $OUTPUT_PATH
