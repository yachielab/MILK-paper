#!/bin/bash

DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/data
for ADATA_PATH in $DATA_DIR/mouse_development.Theiler_stage_*.h5ad
do
    echo $ADATA_PATH
    qsub no_integration_per_developmental_stage.sh $ADATA_PATH
    # qsub scanorama_integration_per_developmental_stage.sh $ADATA_PATH
done