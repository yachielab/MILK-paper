#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
do
    echo $MILK_DIR
    qsub compiled_milk_groups_across_iteration.sh $MILK_DIR
done