#!/bin/bash

DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
for PRESUME_DIR in $DATA_DIR/PRESUME_sigma*_trial*
do
    CLUSTERS_PATH=$PRESUME_DIR/clusters.txt.gz
    if [ ! -s "$CLUSTERS_PATH" ]
    then
        qsub all_all_matrix_construction.sh $PRESUME_DIR
    fi
done