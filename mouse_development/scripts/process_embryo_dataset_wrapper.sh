#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/data/embryo
for ADATA_PATH in $INPUT_DIR/*.raw.h5ad
do
    qsub process_embryo_dataset.sh $ADATA_PATH
done