#!/bin/bash

INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas/mouse_development.concatenated.sample_30000.no_features.milk_unbiased.replicate_001.pcs.milk.out/output
ADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.h5ad
OUTPUT_DIR=l

qsub tree_distance_dpt_correlation_analysis.sh $INPUT_PATH $ADATA_PATH $OUTPUT_DIR
