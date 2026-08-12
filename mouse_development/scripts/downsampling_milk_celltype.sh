#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE7
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

FEATURE_LABEL="author_cell_type"

MILK_DIR=$1
METADATA_PATH=$2
SAMPLE_SIZE=$3
OUTPUT_PATH=$4

python downsampling_milk_celltype.py \
-a $METADATA_PATH \
-m $MILK_DIR \
-f $FEATURE_LABEL \
-n $SAMPLE_SIZE \
-o $OUTPUT_PATH
