#!/bin/bash

INTEGRATED_ADATAS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas
for ADATA_PATH in $INTEGRATED_ADATAS_DIR/*.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    OUTPUT_PATH=$INTEGRATED_ADATAS_DIR/${LABEL}.umap.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub extract_integrated_umap.sh $ADATA_PATH $OUTPUT_PATH
    fi
done