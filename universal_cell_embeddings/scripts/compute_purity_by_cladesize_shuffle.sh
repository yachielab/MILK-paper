#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N shRELPROPCS
#$ -l arm,s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -tc 1
#$ -o qsub_files

source /home/chae/tool/miniconda3-arm/etc/profile.d/conda.sh
conda activate milkarm

TREE_PATH="$1"
DICT_PATH="$2"
ADATA_PATH="$3"
MODE="$4"
CELL_LABEL="$5"
OUTPUT_DIR="$6"
SHUFFLE="$SGE_TASK_ID"

python compute_purity_by_cladesize.py \
-t "$TREE_PATH" \
-d "$DICT_PATH" \
-a "$ADATA_PATH" \
-m "$MODE" \
-c "$CELL_LABEL" \
-o "$OUTPUT_DIR" \
-s "$SHUFFLE"

conda deactivate
