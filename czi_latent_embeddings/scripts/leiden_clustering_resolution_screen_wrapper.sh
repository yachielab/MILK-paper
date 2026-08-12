#!/bin/bash

INPUT_DIR="/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/"
OUTPUT_DIR="/home/chae/work/milk/czi_latent_embeddings/leiden_sweep/global/processed_ari/adata_obs/"

for ADATA_PATH in $INPUT_DIR/czi.version_20240701.embedding_*.euclidean.sample_1000000.cell_type_disease.milk_celltype.replicate_001.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    for RESOLUTON_EXP in $( seq -5 1 10 )
    do
        OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.adata_obs.resolution_exp_${RESOLUTON_EXP}.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then   
            #echo $OUTPUT_PATH
            qsub leiden_clustering_resolution_screen.sh "$ADATA_PATH" "$RESOLUTON_EXP" "$OUTPUT_PATH"
        fi
    done
done
