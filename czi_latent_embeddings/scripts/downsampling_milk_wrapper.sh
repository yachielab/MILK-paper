#!/bin/bash

# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling
# SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
# for MODEL in scvi geneformer scgpt
# do
#     for METRIC in cosine euclidean
#     do
#         MILK_DIR=$DOWNSAMPLING_DIR/czi.version_20240701.embedding_${MODEL}.${METRIC}.milk.out
#         LABEL=$( basename -s ".milk.out" $MILK_DIR )
#         for SAMPLE_SIZE in 10000 30000 100000 300000 1000000
#             do 
#             OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.sample_${SAMPLE_SIZE}.no_features.milk_unbiased.replicate_001.txt.gz
#             if [ ! -f "$OUTPUT_PATH" ]
#             then
#                 qsub downsampling_milk_unbiased.sh $MILK_DIR $SAMPLE_SIZE $OUTPUT_PATH
#             fi
#             for FEATURE_LABEL in "tissue_general" "tissue_disease" "tissue_general_disease" "cell_type" "cell_type_disease"
#             do
#                 OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.sample_${SAMPLE_SIZE}.${FEATURE_LABEL}.milk_celltype.replicate_001.txt.gz
#                 if [ ! -f "$OUTPUT_PATH" ]
#                 then
#                     qsub downsampling_milk_celltype.sh $MILK_DIR $FEATURE_LABEL $SAMPLE_SIZE $OUTPUT_PATH
#                 fi
#             done
#         done
#     done
# done

#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/tissue_general_subsets
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
SAMPLE_SIZE=1000000
FEATURE_LABEL="cell_type_disease"
for MILK_DIR in $DOWNSAMPLING_DIR/czi.version_20240701.*.embedding_*.euclidean.milk.out
do
    echo $MILK_DIR
    LABEL=$( basename -s ".milk.out" $MILK_DIR )
    OUTPUT_PATH=$SUBSAMPLES_DIR/${LABEL}.sample_${SAMPLE_SIZE}.${FEATURE_LABEL}.milk_celltype.replicate_001.txt.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub downsampling_milk_celltype.sh $MILK_DIR $FEATURE_LABEL $SAMPLE_SIZE $OUTPUT_PATH
    fi
done