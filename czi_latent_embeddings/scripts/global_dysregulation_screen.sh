#!/bin/bash
#$ -N globalDys
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3/etc/profile.d/conda.sh
conda activate milk

ADATA_PATH=$1
LEIDEN_RES_DF_PATH=$2
OUTPUT_PATH=$3

python global_dysregulation_screen.py \
-a "$ADATA_PATH" \
-l "$LEIDEN_RES_DF_PATH" \
-o "$OUTPUT_PATH"

conda deactivate