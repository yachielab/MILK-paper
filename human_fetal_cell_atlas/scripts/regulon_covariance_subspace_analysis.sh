#!/bin/bash
#$ -N bkSUBSPACE
#$ -pe def_slot 1
#$ -l s_vmem=32G
#$ -l arm
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

COMPLETE_PATH=$1
SUBSAMPLE_PATH=$2
OUTPUT_PATH=$3

echo $COMPLETE_PATH
echo $SUBSAMPLE_PATH
echo $OUTPUT_PATH

python regulon_covariance_subspace_analysis.py \
-c $COMPLETE_PATH \
-s $SUBSAMPLE_PATH \
-o $OUTPUT_PATH