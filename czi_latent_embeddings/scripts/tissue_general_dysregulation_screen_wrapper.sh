#!/bin/bash

ADATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data/tissue_subsets/
LEIDEN_RES_DF_PATH=/home/chae/work/milk/czi_latent_embeddings/leiden_sweep/global/processed_ari/czi.version_20240701.embedding.euclidean.sample_1000000.cell_type_disease.milk_celltype.replicate_001.optimal_global_leiden_resolutions.csv
OUTPUT_DIR=/home/chae/work/milk/czi_latent_embeddings/leiden_sweep/tissue_general_subset/processed_ari/dysregulation_output/

for ADATA_PATH in $ADATA_DIR/czi.version_20240701.pleura.embedding_scgpt.h5ad
#for ADATA_PATH in $ADATA_DIR/czi.version_20240701*.embedding_*.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    OUTPUT_PATH="${OUTPUT_DIR}/${LABEL}.global_leiden_resolution.cell_type_dysregulation.debug.csv.gz"

    if [ ! -f "$OUTPUT_PATH" ]
    then
        #echo $OUTPUT_PATH
        qsub tissue_general_dysregulation_screen.sh $ADATA_PATH $LEIDEN_RES_DF_PATH $OUTPUT_PATH
    else
        echo "Output file already exists."
    fi 
done
