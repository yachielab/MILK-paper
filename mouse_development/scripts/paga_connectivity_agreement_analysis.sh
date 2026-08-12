#!/bin/bash
#$ -S /bin/bash
#$ -N bkPAGA
#$ -l s_vmem=128G
#$ -l arm
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

TREE_DIR=$1
PROCESSED_DIR=$2
OUTPUT_PATH=$3 
# PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed

python paga_connectivity_agreement_analysis.py \
-t $TREE_DIR \
-p $PROCESSED_DIR \
-o $OUTPUT_PATH
