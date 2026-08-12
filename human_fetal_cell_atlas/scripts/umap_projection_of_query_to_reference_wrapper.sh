#!/bin/bash

QUERY_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/query_organ_adatas
REFERENCE_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas
for REFERENCE_ADATA_PATH in $REFERENCE_DIR/*.h5ad
do
    echo $REFERENCE_ADATA_PATH
    MODEL_LABEL=$( basename $REFERENCE_ADATA_PATH )
    SAMPLE_SIZE_LABEL=$( echo $MODEL_LABEL | cut -d "." -f 2 )
    SUBSAMPLING_APPROACH=$( echo $MODEL_LABEL | cut -d "." -f 3 )
    INFORMATION_LABEL=$( echo $MODEL_LABEL | cut -d "." -f 4 )
    QUERY_LABEL=${SAMPLE_SIZE_LABEL}.${SUBSAMPLING_APPROACH}.ref_${INFORMATION_LABEL}
    for QUERY_ADATA_PATH in $QUERY_DIR/*.${QUERY_LABEL}.query_scarches.h5ad
    do
        OUTPUT_PATH=$( echo $QUERY_ADATA_PATH | sed 's/.h5ad/.obs.csv.gz/g' )
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub umap_projection_of_query_to_reference.sh $QUERY_ADATA_PATH $REFERENCE_ADATA_PATH $OUTPUT_PATH
        fi
    done
done