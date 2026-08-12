#!/bin/bash

CONCATENATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/concatenated
for ADATA_PATH in $CONCATENATED_DIR/*.sample_1000.*.h5ad $CONCATENATED_DIR/*.sample_3000.*.h5ad
do
    echo $ADATA_PATH
    qsub -l s_vmem=128G scanorama_integration_concatenated_adata.sh $ADATA_PATH
done

for ADATA_PATH in $CONCATENATED_DIR/*.sample_*0000.*.h5ad
do
    echo $ADATA_PATH
    qsub -l s_vmem=256G scanorama_integration_concatenated_adata.sh $ADATA_PATH
done