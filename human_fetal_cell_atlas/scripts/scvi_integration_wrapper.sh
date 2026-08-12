#!/bin/bash

CONCATENATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/concatenated_organ_adatas
INTEGRATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas
for CONCATENATED_ADATA_PATH in $CONCATENATED_DIR/*.h5ad
do
    LABEL=$( basename -s ".concatenated.h5ad" $CONCATENATED_ADATA_PATH )
    INTEGRATED_ADATA_PATH=$INTEGRATED_DIR/${LABEL}.scvi_reference.update.h5ad
    MODEL_PATH=$INTEGRATED_DIR/${LABEL}.scvi_reference.update.model
    if [ ! -f "$INTEGRATED_ADATA_PATH" ] || [ ! -d "$MODEL_PATH" ]
    then
        echo $CONCATENATED_ADATA_PATH
        qsub scvi_integration.sh $CONCATENATED_ADATA_PATH $MODEL_PATH $INTEGRATED_ADATA_PATH
    fi
done