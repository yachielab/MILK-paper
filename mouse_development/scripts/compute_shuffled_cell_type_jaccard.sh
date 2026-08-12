#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N clShJaccard
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

INPUT_DIR=$1
MAPPED_ADATA_PATH=$2
GT_DIR=$3
SHUFFLE_SEED=$4
OUTPUT_DIR=$5

python compute_shuffled_cell_type_jaccard.py \
-i $INPUT_DIR \
-m $MAPPED_ADATA_PATH \
-g $GT_DIR \
-s $SHUFFLE_SEED \
-o $OUTPUT_DIR

conda deactivate
