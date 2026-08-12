#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSUBSAMPLE
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

MILK_DIR=$1
SUBSAMPLE_SIZE=$2
OUTPUT_PATH=$3

echo "MILK directory: ${MILK_DIR}"
echo "Subsample size: ${SUBSAMPLE_SIZE}"
echo "Output path: ${OUTPUT_PATH}"

python milk_unbiased_subsampling.py \
-i $MILK_DIR \
-n $SUBSAMPLE_SIZE \
-o $OUTPUT_PATH
