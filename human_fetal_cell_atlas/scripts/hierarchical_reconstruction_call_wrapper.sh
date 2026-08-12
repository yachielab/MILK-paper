#!/bin/bash

# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
# for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
# do
#     echo $MILK_DIR
#     qsub hierarchical_reconstruction_call.sh $MILK_DIR
# done

# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/atlas_milk_trees
# for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
# do
#     echo $MILK_DIR
#     qsub hierarchical_reconstruction_call.sh $MILK_DIR
# done

MILK_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/regulon_score_milk_trees/hfca.sample_30000.milk_celltype.replicate_001.metacell.subsample_dataset.regulon_scores.input.milk.out
qsub hierarchical_reconstruction_call.sh $MILK_DIR