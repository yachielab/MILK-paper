#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/representative_subsamples
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis
for SUBSAMPLE_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.euclidean.sample_1000000.*_disease.milk_*.replicate_001.txt.gz
do
    echo $SUBSAMPLE_PATH
    LABEL=$( basename -s ".txt.gz" $SUBSAMPLE_PATH )
    MILK_DIR=$DOWNSAMPLING_DIR/${LABEL}.milk.out
    VERTICES_PATH=$MILK_DIR/output/vertices.csv.gz
    EDGES_PATH=$MILK_DIR/output/edges.csv.gz
    if [ ! -f "$VERTICES_PATH" ] || [ ! -f "$EDGES_PATH" ]; then continue; fi
    OUTPUT_PATH=$ANALYSIS_DIR/${LABEL}.augmented_clade_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_clade_augmented_analysis.sh $SUBSAMPLE_PATH $MILK_DIR $OUTPUT_PATH
    fi
    # qsub milk_tree_clade_analysis.sh $SUBSAMPLE_PATH $OUTPUT_PATH
done

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/tissue_general_subsets
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis/tissue_general_subsets
for SUBSAMPLE_PATH in $SUBSAMPLES_DIR/*.txt.gz
do
    echo $SUBSAMPLE_PATH
    LABEL=$( basename -s ".txt.gz" $SUBSAMPLE_PATH )
    MILK_DIR=$DOWNSAMPLING_DIR/${LABEL}.euclidean.milk.out
    VERTICES_PATH=$MILK_DIR/output/vertices.csv.gz
    EDGES_PATH=$MILK_DIR/output/edges.csv.gz
    if [ ! -f "$VERTICES_PATH" ] || [ ! -f "$EDGES_PATH" ]; then continue; fi
    OUTPUT_PATH=$ANALYSIS_DIR/${LABEL}.augmented_clade_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_clade_augmented_analysis.sh $SUBSAMPLE_PATH $MILK_DIR $OUTPUT_PATH
    fi
    # qsub milk_tree_clade_analysis.sh $ADATA_PATH $OUTPUT_PATH
done

