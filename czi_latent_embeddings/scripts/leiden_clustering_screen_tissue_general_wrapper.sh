#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data/tissue_subsets
OUTPUT_DIR=/home/chae/work/milk/czi_latent_embeddings/leiden_sweep/tissue_general_subset/leiden_output/

for ADATA_PATH in $INPUT_DIR/czi.version_20240701*.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    #echo $LABEL
    qsub leiden_clustering_screen_tissue_general.sh $ADATA_PATH $OUTPUT_DIR
done
