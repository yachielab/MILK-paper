#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling
for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
do
    echo $MILK_DIR
    qsub hierarchical_reconstruction_call.sh $MILK_DIR
done
