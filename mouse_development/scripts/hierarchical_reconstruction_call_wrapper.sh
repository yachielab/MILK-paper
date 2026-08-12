#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling
# for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
# do
#     echo $MILK_DIR
#     qsub hierarchical_reconstruction_call.sh $MILK_DIR
# done

# for MILK_DIR in $DOWNSAMPLING_DIR/milk_trees_atlas/mouse_development.concatenated.sample_*.*.*.replicate_001.pcs.milk.out
for MILK_DIR in $DOWNSAMPLING_DIR/milk_trees_atlas/mouse_development.concatenated.sample_*.*.*.replicate_001.scvi_reference.embeddings.milk.out
do
    echo $MILK_DIR
    qsub hierarchical_reconstruction_call.sh $MILK_DIR
done