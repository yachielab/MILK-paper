#!/bin/bash
#$ -S /bin/bash
#$ -N bkTREE
#$ -cwd
#$ -l s_vmem=16G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

SAMPLE_DIR=$1

PRESUME_LABEL=$( basename $SAMPLE_DIR )
DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
GT_PATH=$DATA_DIR/${PRESUME_LABEL}/ground_truth.nwk


echo "Extracting sample subtree from ground truth"
echo "  Sample directory: ${SAMPLE_DIR}"
echo "  Ground truth: ${GT_PATH}"

Rscript extract_subtree.R $SAMPLE_DIR $GT_PATH
