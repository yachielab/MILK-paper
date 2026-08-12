#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/subsamples
for INPUT_PATH in $SUBSAMPLES_DIR/*.embeddings.csv
do
    echo $INPUT_PATH
    qsub milk.sh $INPUT_PATH
done