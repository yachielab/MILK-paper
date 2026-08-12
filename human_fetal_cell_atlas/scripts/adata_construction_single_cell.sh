#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSCADATA
#$ -pe def_slot 1
#$ -l s_vmem=64G
#$ -l arm
#$ -j y
#$ -o qsub_files

SUBSAMPLE_PATH=$1
OUTPUT_PATH=$2

echo $SUBSAMPLE_PATH
echo $OUTPUT_PATH

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed

source /home/brett/setenv/miniconda_arm.sh

python adata_construction_single_cell.py \
-s $SUBSAMPLE_PATH \
-p $PROCESSED_DIR \
-o $OUTPUT_PATH