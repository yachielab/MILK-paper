#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/organ_subsample_adatas
for SUBSAMPLE_PATH in $SUBSAMPLES_DIR/*.txt.gz
do
    echo $SUBSAMPLE_PATH
    LABEL=$( basename -s ".txt.gz" $SUBSAMPLE_PATH )
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.single_cell.raw.h5ad
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub adata_construction_single_cell.sh $SUBSAMPLE_PATH $OUTPUT_PATH
    fi
done