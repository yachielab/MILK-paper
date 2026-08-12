#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/no_integration
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/graphs/pegasus_fle
for ADATA_PATH in $INPUT_DIR/*.milk_celltype.no_integration.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.pegasus_fle.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub pegasus_fle.sh $ADATA_PATH $OUTPUT_PATH
    fi
done