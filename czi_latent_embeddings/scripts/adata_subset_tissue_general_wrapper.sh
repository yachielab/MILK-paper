#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/
OUTPUT_DIR=/home/chae/work/milk/czi_latent_embeddings/leiden_sweep/tissue_general_subset/processed_ari/adata/

for ADATA_PATH in $INPUT_DIR/*euclidean.sample_1000000*_disease*milk_celltype*h5ad
do

    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    #echo $ADATA_PATH
    qsub leiden_clustering_tissue_general_subset.sh $ADATA_PATH $OUTPUT_DIR
done