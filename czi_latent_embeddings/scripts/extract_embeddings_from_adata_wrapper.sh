#!/bin/bash

# INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
# # INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data/tissue_subsets
# # for ADATA_PATH in $INPUT_DIR/*.h5ad
# for ADATA_PATH in $INPUT_DIR/czi.version_20240701.embedding_scgpt.euclidean.sample_1000000.*.h5ad
# do
#     LABEL=$( basename -s ".h5ad" $ADATA_PATH )
#     OUTPUT_PATH=$INPUT_DIR/${LABEL}.embeddings.csv
#     if [ ! -f "$OUTPUT_PATH" ]
#     then
#         echo $ADATA_PATH
#         qsub extract_embeddings_from_adata.sh $ADATA_PATH $OUTPUT_PATH
#     fi
# done

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
for ADATA_PATH in $INPUT_DIR/*.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    MODEL=$( echo $LABEL | cut -d "." -f 4 | sed 's/embedding_//g' )
    OUTPUT_PATH=$INPUT_DIR/${LABEL}.embeddings.csv
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub extract_embeddings_from_adata.sh $ADATA_PATH $MODEL $OUTPUT_PATH
    fi
done