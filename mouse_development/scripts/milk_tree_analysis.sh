#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkMTREEA
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

MILK_DIR=$1
CELLTYPE_OUTPUT_PATH=$2
PURITY_OUTPUT_PATH=$3

echo $MILK_DIR
echo $CELLTYPE_OUTPUT_PATH
echo $PURITY_OUTPUT_PATH

CONCATENATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated

python milk_tree_analysis.py \
-m $MILK_DIR \
-c $CONCATENATED_DIR \
-o $CELLTYPE_OUTPUT_PATH \
-O $PURITY_OUTPUT_PATH
