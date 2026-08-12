#!/bin/bash

CONCATENATED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated
for ADATA_PATH in $CONCATENATED_DIR/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.wot_input.h5ad
do
    qsub wot_call.sh $ADATA_PATH
done