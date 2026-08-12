#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -N clDPTDIST
#$ -l s_vmem=64G
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

conda activate milk

INPUT_PATH=$1
ADATA_PATH=$2
OUTPUT_DIR=$3

echo "tree distance vs dpt correlation analysis"
echo "  Input MILK tree path: ${INPUT_PATH}"
echo "  Input ADATA path: ${ADATA_PATH}"
echo "  Output results directory: ${OUTPUT_DIR}"

python tree_distance_dpt_correlation_analysis.py \
-i $INPUT_PATH \
-a $ADATA_PATH \
-o $OUTPUT_DIR

conda deactivate