#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -N clLEIDEN
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -t 1:16
#$ -tc 1
#$ -o qsub_files

conda activate milk

ADATA_PATH=$1
OUTPUT_DIR=$2

RESOLUTION=$SGE_TASK_ID

echo "leiden_clustering_screen_tissue_general"
echo "  Input ADATA path: ${ADATA_PATH}"
echo "  Resolution: ${RESOLUTION}"
echo "  Output results file: ${OUTPUT_DIR}"

python leiden_clustering_screen_tissue_general.py \
-a $ADATA_PATH \
-r $RESOLUTION \
-o $OUTPUT_DIR

conda deactivate