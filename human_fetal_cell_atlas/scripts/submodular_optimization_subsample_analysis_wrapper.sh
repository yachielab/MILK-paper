#!/bin/bash

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/submodular_optimization
for ADATA_PATH in $PROCESSED_DIR/*.no_integration.complete.redo.h5ad
do
    ORGAN=$( basename $ADATA_PATH | cut -d "." -f 1 )
    if [ "$ORGAN" = "293T_3T3" ]; then continue; fi
    OUTPUT_PATH=$ANALYSIS_DIR/${ORGAN}.complete_dataset.modular_set_per_cell_type.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        echo $ADATA_PATH
        qsub submodular_optimization_subsample_analysis.sh $ADATA_PATH "no" $OUTPUT_PATH
    fi
done

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/organ_subsample_adatas
for ADATA_PATH in $SUBSAMPLES_DIR/*.raw.h5ad
do
    LABEL=$( basename -s ".raw.h5ad" $ADATA_PATH )
    OUTPUT_PATH=$ANALYSIS_DIR/${LABEL}.modular_set_per_cell_type.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        echo $ADATA_PATH
        qsub submodular_optimization_subsample_analysis.sh $ADATA_PATH "yes" $OUTPUT_PATH
    fi
done