#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE7
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

METADATA_PATH=$1
MILK_DIR=$2
SAMPLE_SIZE=$3
OUTPUT_PATH=$4

python downsampling_milk_celltype.py \
-a $METADATA_PATH \
-m $MILK_DIR \
-n $SAMPLE_SIZE \
-o $OUTPUT_PATH
