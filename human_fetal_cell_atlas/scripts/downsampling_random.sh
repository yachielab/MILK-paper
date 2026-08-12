#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE6
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

METADATA_PATH=$1
SAMPLE_SIZE=$2
OUTPUT_DIR=$3

python downsampling_random.py \
-a $METADATA_PATH \
-n $SAMPLE_SIZE \
-o $OUTPUT_DIR