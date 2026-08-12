#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N shINFOGAIN
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -tc 1
#$ -o qsub_files

conda activate milk

TREE_PATH="$1"
DICT_PATH="$2"
PARENT_CHILD_DICT_PATH="$3"
ADATA_PATH="$4"
MODE="$5"
CELL_LABEL="$6"
OUTPUT_DIR="$7"
SHUFFLE="$SGE_TASK_ID"

python compute_information_gain.py \
-t "$TREE_PATH" \
-d "$DICT_PATH" \
-p "$PARENT_CHILD_DICT_PATH" \
-a "$ADATA_PATH" \
-m "$MODE" \
-c "$CELL_LABEL" \
-o "$OUTPUT_DIR" \
-s "$SHUFFLE"

conda deactivate
