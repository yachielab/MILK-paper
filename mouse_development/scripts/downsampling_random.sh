#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE6
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

FEATURE_LABEL="author_cell_type"

METADATA_PATH=$1
SAMPLE_SIZE=$2
OUTPUT_DIR=$3

LABEL=$( basename -s ".no_integration.processed.metadata.csv.gz" $METADATA_PATH )

python downsampling_random.py \
-a $METADATA_PATH \
-n $SAMPLE_SIZE \
-l $LABEL \
-f $FEATURE_LABEL \
-o $OUTPUT_DIR