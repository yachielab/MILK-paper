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
WEIGHT=$2
PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/figs/sfdp_graphs

echo $MILK_DIR
echo $WEIGHT

python sfdp_graph_visualization_matplotlib.py \
-m $MILK_DIR \
-p $PROCESSED_DIR \
-T 8 \
-w $WEIGHT \
-o $OUTPUT_DIR
