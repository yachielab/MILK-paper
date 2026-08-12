#!/bin/bash

CT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt.gz
zcat "$CT_PATH" | while IFS= read -r CELL_TYPE; do
    qsub deg_dysregulation_analysis.sh "$CELL_TYPE"
done