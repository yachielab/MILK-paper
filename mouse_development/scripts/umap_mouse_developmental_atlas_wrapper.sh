#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated
for ADATA_PATH in $INPUT_DIR/*.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    OUTPUT_PATH=$INPUT_DIR/${LABEL}.umap.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub umap_mouse_developmental_atlas.sh $ADATA_PATH
    fi
done