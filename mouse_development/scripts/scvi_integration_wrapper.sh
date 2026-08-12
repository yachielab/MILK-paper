#!/bin/bash

CONCATENATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated
INTEGRATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/integrated
# for CONCATENATED_ADATA_PATH in $CONCATENATED_DIR/*.h5ad
# do
#     LABEL=$( basename -s ".concatenated.h5ad" $CONCATENATED_ADATA_PATH )
#     INTEGRATED_ADATA_PATH=$INTEGRATED_DIR/${LABEL}.scvi_reference.h5ad
#     MODEL_PATH=$INTEGRATED_DIR/${LABEL}.scvi_reference.model
#     if [ ! -f "$INTEGRATED_ADATA_PATH" ] || [ ! -f "$MODEL_PATH" ]
#     then
#         echo $CONCATENATED_ADATA_PATH
#         qsub scvi_integration.sh $CONCATENATED_ADATA_PATH $MODEL_PATH $INTEGRATED_ADATA_PATH
#     fi
# done

for CONCATENATED_ADATA_PATH in $CONCATENATED_DIR/mouse_development.concatenated.sample_100000.*.*.replicate_001.h5ad
do
    LABEL=$( basename -s ".h5ad" $CONCATENATED_ADATA_PATH )
    INTEGRATED_ADATA_PATH=$INTEGRATED_DIR/${LABEL}.scvi_reference.h5ad
    MODEL_PATH=$INTEGRATED_DIR/${LABEL}.scvi_reference.model
    if [ ! -f "$INTEGRATED_ADATA_PATH" ] || [ ! -f "$MODEL_PATH" ]
    then
        echo $CONCATENATED_ADATA_PATH
        qsub scvi_integration.sh $CONCATENATED_ADATA_PATH $MODEL_PATH $INTEGRATED_ADATA_PATH
    fi
done