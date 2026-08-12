#!/bin/bash

DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
for PRESUME_DIR in $DATA_DIR/PRESUME_sigma*_trial*
do
    DISTANCE_MATRIX_PATH=$PRESUME_DIR/distance_matrix.csv.gz
    echo $DISTANCE_MATRIX_PATH
    qsub agglomerative_clustering.sh $DISTANCE_MATRIX_PATH
done