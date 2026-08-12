#!/bin/bash
#$ -S /bin/bash
#$ -N bkPSEUDO
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

TREE_DIR=$1
OUTPUT_PATH=$2

PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed

python pseudotime_correlation_analysis.py \
-t $TREE_DIR \
-p $PROCESSED_DIR \
-o $OUTPUT_PATH
