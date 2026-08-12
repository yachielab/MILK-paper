#!/bin/bash

for SAMPLE_SIZE in 1000 3000 10000 20000 30000 40000 50000
do
    for SAMPLING_APPROACH in random milk_celltype
    do
        qsub scanorama_integration_single_cells.sh $SAMPLE_SIZE $SAMPLING_APPROACH
    done
done