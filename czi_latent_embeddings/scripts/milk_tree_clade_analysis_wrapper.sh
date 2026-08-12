#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/representative_subsamples
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis
for ADATA_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.euclidean.sample_1000000.*_disease.milk_*.replicate_001.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    MILK_DIR=$DOWNSAMPLING_DIR/${LABEL}.milk.out
    VERTICES_PATH=$MILK_DIR/output/vertices.csv.gz
    EDGES_PATH=$MILK_DIR/output/edges.csv.gz
    if [ ! -f "$VERTICES_PATH" ] || [ ! -f "$EDGES_PATH" ]; then continue; fi
    OUTPUT_PATH=$ANALYSIS_DIR/${LABEL}.clade_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        echo $ADATA_PATH
        echo $MILK_DIR
        # qsub milk_tree_clade_analysis.sh $ADATA_PATH $MILK_DIR $OUTPUT_PATH
    fi
    # qsub milk_tree_clade_analysis.sh $ADATA_PATH $OUTPUT_PATH
done

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/tissue_general_subsets
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis/tissue_general_subsets
for ADATA_PATH in $SUBSAMPLES_DIR/*.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    MILK_DIR=$DOWNSAMPLING_DIR/${LABEL}.euclidean.milk.out
    VERTICES_PATH=$MILK_DIR/output/vertices.csv.gz
    EDGES_PATH=$MILK_DIR/output/edges.csv.gz
    if [ ! -f "$VERTICES_PATH" ] || [ ! -f "$EDGES_PATH" ]; then continue; fi
    OUTPUT_PATH=$ANALYSIS_DIR/${LABEL}.clade_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_clade_analysis.sh $ADATA_PATH $MILK_DIR $OUTPUT_PATH
    fi
    # qsub milk_tree_clade_analysis.sh $ADATA_PATH $OUTPUT_PATH
done
