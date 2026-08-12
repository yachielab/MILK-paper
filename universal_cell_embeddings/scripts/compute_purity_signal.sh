#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N cctSHUFPURITY
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

TREE_PATH="$1"
DICT_PATH="$2"
MAPPED_ADATA_PATH="$3"
FILE_LEVEL="$4"
CELL_LEVEL="$5"
OUTPUT_DIR="$6"
SHUFFLE="$7"

python compute_purity_signal.py \
-t $TREE_PATH \
-d $DICT_PATH \
-m $MAPPED_ADATA_PATH \
-f $FILE_LEVEL \
-c "$CELL_LEVEL" \
-o $OUTPUT_DIR \
-s $SHUFFLE

conda deactivate
