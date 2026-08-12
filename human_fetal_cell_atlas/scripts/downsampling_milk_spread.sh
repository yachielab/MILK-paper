#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE4
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

MILK_DIR=$1
SAMPLE_SIZE=$2
OUTPUT_PATH=$3

OUTLIER_CUTOFF=1

python downsampling_milk_spread.py \
-m $MILK_DIR \
-n $SAMPLE_SIZE \
-c $OUTLIER_CUTOFF \
-o $OUTPUT_PATH
