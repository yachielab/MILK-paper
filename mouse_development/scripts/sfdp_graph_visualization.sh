#!/bin/bash
#$ -S /bin/bash
#$ -N bkSFDP
#$ -l s_vmem=16G
#$ -pe def_slot 8
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

TREE_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/mouse_development.concatenated.no_integration.sample_40000.milk_celltype.out/tree_representation
PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/figs/sfdp_graphs

python sfdp_graph_visualization_mouse_development.py \
-t $TREE_DIR \
-p $PROCESSED_DIR \
-T 8 \
-o $OUTPUT_DIR
