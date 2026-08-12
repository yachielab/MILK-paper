#!/bin/bash

CONCATENATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/concatenated
# for ADATA_PATH in $CONCATENATED_DIR/*.h5ad
# do
#     echo $ADATA_PATH
#     qsub no_integration_concatenated_adata.sh $ADATA_PATH
# done
for ADATA_PATH in $CONCATENATED_DIR/*.milk_celltype.h5ad
do
    echo $ADATA_PATH
    qsub no_integration_concatenated_adata.sh $ADATA_PATH
done
