#!/bin/bash

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/dysregulation_analysis
NEGATIVE_THRESHOLD=5
MIN_CELLS_CUTOFF=50
for ADATA_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.euclidean.sample_1000000.*_disease.milk_*.replicate_001.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    CLADE_ANALYSIS_PATH=$ANALYSIS_DIR/${LABEL}.clade_analysis.csv.gz
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.negative_threshold_${NEGATIVE_THRESHOLD}.min_cells_cutoff_${MIN_CELLS_CUTOFF}.dysregulation_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_dysregulation_analysis.sh $ADATA_PATH $CLADE_ANALYSIS_PATH $NEGATIVE_THRESHOLD $MIN_CELLS_CUTOFF $OUTPUT_PATH
    fi
    CLADE_ANALYSIS_PATH=$ANALYSIS_DIR/${LABEL}.augmented_clade_analysis.csv.gz
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.negative_threshold_${NEGATIVE_THRESHOLD}.min_cells_cutoff_${MIN_CELLS_CUTOFF}.augmented_dysregulation_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_dysregulation_analysis.sh $ADATA_PATH $CLADE_ANALYSIS_PATH $NEGATIVE_THRESHOLD $MIN_CELLS_CUTOFF $OUTPUT_PATH
    fi
done

for ADATA_PATH in $SUBSAMPLES_DIR/czi.version_20240701.embedding_*.euclidean.sample_1000000.*_disease.milk_*.replicate_001.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    CLADE_ANALYSIS_PATH=$ANALYSIS_DIR/${LABEL}.augmented_clade_analysis.csv.gz
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.negative_threshold_${NEGATIVE_THRESHOLD}.min_cells_cutoff_${MIN_CELLS_CUTOFF}.augmented_dysregulation_analysis.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub milk_tree_dysregulation_analysis.sh $ADATA_PATH $CLADE_ANALYSIS_PATH $NEGATIVE_THRESHOLD $MIN_CELLS_CUTOFF $OUTPUT_PATH
    fi
done

# SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data/tissue_subsets
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/milk_tree_clade_analysis/tissue_general_subsets
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/dysregulation_analysis/tissue_general_subsets
NEGATIVE_THRESHOLD=5
MIN_CELLS_CUTOFF=50
for ADATA_PATH in $SUBSAMPLES_DIR/*.h5ad
do
    echo $ADATA_PATH
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    CLADE_ANALYSIS_PATH=$ANALYSIS_DIR/${LABEL}.clade_analysis.csv.gz
    if [ -f "$CLADE_ANALYSIS_PATH" ]
    then
        OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.negative_threshold_${NEGATIVE_THRESHOLD}.min_cells_cutoff_${MIN_CELLS_CUTOFF}.dysregulation_analysis.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub milk_tree_dysregulation_analysis.sh $ADATA_PATH $CLADE_ANALYSIS_PATH $NEGATIVE_THRESHOLD $MIN_CELLS_CUTOFF $OUTPUT_PATH
        fi
    fi
    CLADE_ANALYSIS_PATH=$ANALYSIS_DIR/${LABEL}.augmented_clade_analysis.csv.gz
    if [ -f "$CLADE_ANALYSIS_PATH" ]
        then
        OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.negative_threshold_${NEGATIVE_THRESHOLD}.min_cells_cutoff_${MIN_CELLS_CUTOFF}.augmented_dysregulation_analysis.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub milk_tree_dysregulation_analysis.sh $ADATA_PATH $CLADE_ANALYSIS_PATH $NEGATIVE_THRESHOLD $MIN_CELLS_CUTOFF $OUTPUT_PATH
        fi
    fi
done