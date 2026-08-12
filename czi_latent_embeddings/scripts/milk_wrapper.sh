#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling

# INPUT_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets
# for INPUT_PATH in $INPUT_DIR/h5ads_integrated_embeddings/*/input/czi.version_20240701.embedding_*.input.csv.gz
# do
#     # echo $INPUT_PATH
#     LABEL=$( basename -s ".input.csv" $INPUT_PATH | cut -d "." -f 3 )
#     if [ "$LABEL" = "embedding_scvi" ]; then continue; fi
#     # echo $LABEL
#     qsub milk.sh $INPUT_PATH
# done

# INPUT_PATH=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings/geneformer/input/czi.version_20240701.embedding_geneformer.input.csv
# for METRIC in cosine # euclidean # cosine
# do
#     LABEL=$(  basename -s ".input.csv" $INPUT_PATH  )
#     OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
#     if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
#     qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR
# done

# INPUT_PATH=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings/geneformer/input/czi.version_20240701.embedding_geneformer.input.csv
# METRIC=euclidean
# LABEL=$(  basename -s ".input.csv" $INPUT_PATH  )
# OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
# if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
# qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR

# INPUT_PATH=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings/scvi/input/czi.version_20240701.embedding_scvi.input.csv
# METRIC=euclidean
# LABEL=$(  basename -s ".input.csv" $INPUT_PATH  )
# OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
# if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
# qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR

# INPUT_PATH=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings/scgpt/input/czi.version_20240701.embedding_scgpt.input.csv
# qsub milk.sh $INPUT_PATH

# INPUT_PATH=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings/scgpt/input/czi.version_20240701.embedding_scgpt.input.csv
# METRIC=euclidean
# LABEL=$(  basename -s ".input.csv" $INPUT_PATH  )
# OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
# if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
# qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR

# INPUT_PATH=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings/scgpt/input/czi.version_20240701.embedding_scgpt.input.csv
# METRIC=cosine
# LABEL=$(  basename -s ".input.csv" $INPUT_PATH  )
# OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
# if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
# qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR

# INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/aggregated/czi.version_20240701.embedding_geneformer.cutoff_1000.aggregated.embeddings.csv
# METRIC=euclidean
# LABEL=$(  basename -s ".embeddings.csv" $INPUT_PATH  )
# OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
# if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
# qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR

# INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/aggregated/czi.version_20240701.embedding_geneformer.cutoff_1000.lung.embeddings.csv
# METRIC=euclidean
# LABEL=$(  basename -s ".embeddings.csv" $INPUT_PATH  )
# OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
# if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
# qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/representative_subsamples
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
for INPUT_PATH in $SUBSAMPLES_DIR/*.embeddings.csv
do
    LABEL=$( basename -s ".embeddings.csv" $INPUT_PATH )
    METRIC=$( echo $LABEL | cut -d "." -f 4 )
    OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.milk.out
    VERTICES_PATH=$OUTPUT_DIR/output/vertices.csv.gz
    EDGES_PATH=$OUTPUT_DIR/output/edges.csv.gz
    if [ -f "$VERTICES_PATH" ] && [ -f "$EDGES_PATH" ]; then continue; fi
    if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
    echo $INPUT_PATH
    qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR
done

# System-specific subsamples
# SUBSAMPLES_DIR=/home/chae/work/milk/czi_latent_embeddings/leiden_sweep/system_subset/embedding_csv
# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/system_czi_subsets
# for MODEL in scgpt scvi # geneformer
# do
#     for INPUT_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_${MODEL}.euclidean.sample_1000000.*_disease.milk_celltype.replicate_001.*.embedding.csv
#     do
#         LABEL=$( basename -s ".embedding.csv" $INPUT_PATH )
#         METRIC=$( echo $LABEL | cut -d "." -f 4 )
#         OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.milk.out
#         if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
#         # if [ -d "$OUTPUT_DIR" ]; then continue; fi
#         qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR
#     done
# done

# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/tissue_general_subsets
# INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data/tissue_subsets
# for INPUT_PATH in $INPUT_DIR/*.embeddings.csv
# do
#     for METRIC in euclidean # cosine
#     do
#         LABEL=$(  basename -s ".embeddings.csv" $INPUT_PATH  )
#         OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
#         VERTICES_PATH=$OUTPUT_DIR/output/vertices.csv.gz
#         EDGES_PATH=$OUTPUT_DIR/output/edges.csv.gz
#         if [ -f "$VERTICES_PATH" ] && [ -f "$EDGES_PATH" ]; then continue; fi
#         if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
#         echo $INPUT_PATH
#         qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR
#     done
# done

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/tissue_general_subsets
INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
for INPUT_PATH in $INPUT_DIR/*.embeddings.csv
do
    for METRIC in euclidean # cosine
    do
        LABEL=$(  basename -s ".embeddings.csv" $INPUT_PATH  )
        OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
        VERTICES_PATH=$OUTPUT_DIR/output/vertices.csv.gz
        EDGES_PATH=$OUTPUT_DIR/output/edges.csv.gz
        if [ -f "$VERTICES_PATH" ] && [ -f "$EDGES_PATH" ]; then continue; fi
        if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi
        echo $INPUT_PATH
        qsub milk.sh $INPUT_PATH $METRIC $LABEL $OUTPUT_DIR
    done
done


