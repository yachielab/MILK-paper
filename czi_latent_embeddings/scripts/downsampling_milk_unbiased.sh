#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE5
#$ -pe def_slot 1
#$ -l arm
#$ -l s_vmem=64G 
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

MILK_DIR=$1
SAMPLE_SIZE=$2
OUTPUT_PATH=$3

python downsampling_milk_unbiased.py \
-m $MILK_DIR \
-n $SAMPLE_SIZE \
-o $OUTPUT_PATH