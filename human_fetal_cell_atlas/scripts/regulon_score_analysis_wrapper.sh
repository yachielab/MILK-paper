#!/bin/bash

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/regulon_activity_scores_update
mkdir -p $OUTPUT_DIR

ADATA_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
for ADATA_PATH in $ADATA_DIR/*.complete.redo.h5ad
do
    ORGAN=$( basename $ADATA_PATH | cut -d "." -f 1 )
    UNNORMALIZED="no" # this doesn't matter in corrected
    GENES_PATH=$PROCESSED_DIR/${ORGAN}.no_integration.gene_list.txt.gz

    OUTPUT_PATH=$OUTPUT_DIR/${ORGAN}.complete_dataset.regulon_scores.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        if [ "$ORGAN" = "293T_3T3" ]
        then
            continue
        elif [ "$ORGAN" = "Cerebellum" ] || [ "$ORGAN" = "Cerebrum" ]
        then
            echo $ADATA_PATH
            qsub -l s_vmem=800G regulon_score_analysis.sh $ADATA_PATH $GENES_PATH $UNNORMALIZED $OUTPUT_PATH
        else
            echo $ADATA_PATH
            qsub -l s_vmem=128G regulon_score_analysis.sh $ADATA_PATH $GENES_PATH $UNNORMALIZED $OUTPUT_PATH
        fi
    fi
done

ADATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/organ_subsample_adatas
for ADATA_PATH in $ADATA_DIR/*.h5ad
do
    ORGAN=$( basename $ADATA_PATH | cut -d "." -f 1 )
    LABEL=$( basename -s ".raw.h5ad" $ADATA_PATH )
    # echo $LABEL
    UNNORMALIZED="yes"
    GENES_PATH=$PROCESSED_DIR/${ORGAN}.no_integration.gene_list.txt.gz
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.subsample_dataset.regulon_scores.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        echo $ADATA_PATH
        qsub -l s_vmem=128G regulon_score_analysis.sh $ADATA_PATH $GENES_PATH $UNNORMALIZED $OUTPUT_PATH
    fi
    # qsub -l s_vmem=32G regulon_score_analysis.sh $ADATA_PATH $GENES_PATH $UNNORMALIZED $OUTPUT_PATH
done
