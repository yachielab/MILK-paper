#!/bin/bash
#$ -S /bin/bash
#$ -N bkSFDP
#$ -l s_vmem=16G
#$ -pe def_slot 8
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

TREE_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/work/high_resolution_downsampling/hfca.sample_30000.milk_celltype.metacells.scvi_reference.embeddings.milk.out/tree_representation
PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/figs/sfdp_graphs/organs
mkdir -p $OUTPUT_DIR

python sfdp_graph_visualization_hfca.py \
-t $TREE_DIR \
-p $PROCESSED_DIR \
-T 8 \
-o $OUTPUT_DIR
