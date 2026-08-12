#!/bin/bash

REFERENCE_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas
for REFERENCE_ADATA_PATH in $REFERENCE_DIR/*.random.*.h5ad
do
    echo $REFERENCE_ADATA_PATH
    qsub extract_query_adata.sh $REFERENCE_ADATA_PATH
done