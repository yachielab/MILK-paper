#!/bin/bash

CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt
while IFS= read -r CELL_TYPE
do
  PROCESSED_CELL_TYPE=$( echo $CELL_TYPE | sed 's/ /_/g' | sed 's/-/_/g' | sed 's/,//g' | sed 's/\+/_plus_/g' | sed 's/\//_forward_slash_/g' )
  echo "${CELL_TYPE} => ${PROCESSED_CELL_TYPE}"
done < $CELL_TYPES_PATH