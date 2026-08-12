#!/bin/bash
#$ -N bkSUBMOD
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

# SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples_no_fill
# SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/organ_subsample_adatas
PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed

ADATA_PATH=$1
UNNORMALIZED=$2
OUTPUT_PATH=$3

python submodular_optimization_subsample_analysis.py \
-a $ADATA_PATH \
-p $PROCESSED_DIR \
-u $UNNORMALIZED \
-o $OUTPUT_PATH