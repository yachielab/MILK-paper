#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkDEVPRED
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

ADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.wot_input.h5ad
MILK_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.pcs.milk.out/output
OUTPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/development_stage_change_analysis/milk_tree.development_stage_predictor_analysis.csv.gz

source $HOME/setenv/miniconda.sh

python milk_tree_development_stage_predictor_analysis.py \
-a $ADATA_PATH \
-m $MILK_DIR \
-o $OUTPUT_PATH
