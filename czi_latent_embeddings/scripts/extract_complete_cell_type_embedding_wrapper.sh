#!/bin/bash

CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt
N_CELL_TYPES=$( cat $CELL_TYPES_PATH | wc -l )
for MODEL in geneformer # scgpt # scvi # scgpt geneformer
do
    qsub -t 1:${N_CELL_TYPES} -tc 30 extract_complete_cell_type_embedding.sh $MODEL
done
# qsub -t 1:1 extract_complete_cell_type_embedding.sh 
