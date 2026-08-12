#!/bin/bash
#$ -N bkMTA
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

MILK_DIR=$1
METADATA_PATH=$2
OUTPUT_PATH=$3

source $HOME/setenv/miniconda_arm.sh

echo $MILK_DIR
echo $METADATA_PATH
echo $OUTPUT_PATH

python general_downsampling_analysis.py \
-m $MILK_DIR \
-a $METADATA_PATH \
-o $OUTPUT_PATH