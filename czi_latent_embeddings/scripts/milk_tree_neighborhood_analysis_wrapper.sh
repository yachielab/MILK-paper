#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis
NEGATIVE_THRESHOLD=5
MIN_CELLS_CUTOFF=50
for ADATA_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.euclidean.sample_1000000.*_disease.milk_*.replicate_001.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    CLADE_ANALYSIS_PATH=$ANALYSIS_DIR/${LABEL}.clade_analysis.csv.gz
    qsub milk_tree_neighborhood_analysis.sh $CLADE_ANALYSIS_PATH $NEGATIVE_THRESHOLD $MIN_CELLS_CUTOFF
done

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis/tissue_general_subsets
NEGATIVE_THRESHOLD=5
MIN_CELLS_CUTOFF=50
for ADATA_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.euclidean.sample_1000000.*_disease.milk_*.replicate_001.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    CLADE_ANALYSIS_PATH=$ANALYSIS_DIR/${LABEL}.augmented_clade_analysis.csv.gz
    qsub milk_tree_neighborhood_analysis.sh $CLADE_ANALYSIS_PATH $NEGATIVE_THRESHOLD $MIN_CELLS_CUTOFF
done