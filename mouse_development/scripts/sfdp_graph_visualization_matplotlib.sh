#!/bin/bash
#$ -S /bin/bash
#$ -N bkSFDP
#$ -l s_vmem=16G
#$ -pe def_slot 8
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

MILK_DIR=$1
ADATA_PATH=$2
OUTPUT_PATH=$3

echo $MILK_DIR
echo $ADATA_PATH
echo $OUTPUT_PATH

python sfdp_graph_visualization_matplotlib.py \
-m $MILK_DIR \
-a $ADATA_PATH \
-T 8 \
-o $OUTPUT_PATH
