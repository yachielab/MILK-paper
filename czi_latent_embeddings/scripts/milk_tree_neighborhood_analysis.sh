#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkNEIGH
#$ -l s_vmem=64G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

CLADE_ANALYSIS_PATH=$1
NEGATIVE_THRESHOLD=$2
MIN_CELLS_CUTOFF=$3
THRESHOLD=0.25
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/dysregulation_analysis

echo "Clade analysis file: ${CLADE_ANALYSIS_PATH}"
echo "Negative threshold: ${NEGATIVE_THRESHOLD}"
echo "Minimum number of cells cutoff: ${MIN_CELLS_CUTOFF}"
echo "Threshold: ${THRESHOLD}"
echo "Output directory: ${OUTPUT_DIR}"

python milk_tree_neighborhood_analysis.py \
-c $CLADE_ANALYSIS_PATH \
-n $NEGATIVE_THRESHOLD \
-C $MIN_CELLS_CUTOFF \
-t $THRESHOLD \
-o $OUTPUT_DIR
