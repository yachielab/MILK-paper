#!/bin/bash
#$ -N bkCOV
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

ADATA_PATH=$1
UNNORMALIZED=$2
OUTPUT_PATH=$3

echo $ADATA_PATH
echo $OUTPUT_PATH

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed

python covariance_analysis.py \
-a $ADATA_PATH \
-p $PROCESSED_DIR \
-u $UNNORMALIZED \
-o $OUTPUT_PATH