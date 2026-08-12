#!/bin/bash

# SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
# for SUBSAMPLE_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.*.sample_*.*.milk_*.replicate_001.txt.gz
# do
#     echo $SUBSAMPLE_PATH
#     LABEL=$( basename -s ".txt.gz" $SUBSAMPLE_PATH )
#     OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.h5ad
#     if [ ! -f "$OUTPUT_PATH" ]
#     then
#         qsub extract_subsample_adata_and_embeddings.sh $SUBSAMPLE_PATH $OUTPUT_PATH
#     fi
# done

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
for SUBSAMPLE_PATH in $SUBSAMPLES_DIR/*.embedding_*.euclidean.sample_1000000.cell_type_disease.milk_celltype.replicate_001.txt.gz
do
    echo $SUBSAMPLE_PATH
    LABEL=$( basename -s ".txt.gz" $SUBSAMPLE_PATH )
    MODEL=$( echo $LABEL | cut -d "." -f 4 | sed 's/embedding_//g' )
    OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.h5ad
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub extract_subsample_adata_and_embeddings.sh $SUBSAMPLE_PATH $MODEL $OUTPUT_PATH
    fi
done