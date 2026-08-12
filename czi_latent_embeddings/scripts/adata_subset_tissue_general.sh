#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
#. ~/.bashrc.intr

#$ -N clTGSUBSET
#$ -l s_vmem=64G
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3/etc/profile.d/conda.sh
conda activate milk

ADATA_PATH=$1
OUTPUT_DIR=$2

echo "leiden_clustering_tissue_general_subset"
echo "  Input ADATA path: ${ADATA_PATH}"
echo "  Output results directory: ${OUTPUT_DIR}"

python leiden_clustering_tissue_general_subset.py \
-a $ADATA_PATH \
-o $OUTPUT_DIR

conda deactivate