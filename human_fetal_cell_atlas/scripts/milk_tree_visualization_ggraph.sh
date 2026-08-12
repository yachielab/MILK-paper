#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkTREEVIS
#$ -l s_vmem=64G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

MILK_DIR=$1
OUTPUT_PATH=$2

echo $MILK_DIR
echo $OUTPUT_PATH

Rscript milk_tree_visualization_ggraph.R $MILK_DIR $OUTPUT_PATH