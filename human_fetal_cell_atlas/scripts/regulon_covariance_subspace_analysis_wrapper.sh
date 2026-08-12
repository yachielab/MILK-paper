#!/bin/bash

ANALYSIS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/regulon_covariance_analysis
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/regulon_covariance_subspace_analysis
for COMPLETE_PATH in $ANALYSIS_DIR/*.complete_dataset.regulon_covariance_analysis.pbz2
do
    ORGAN=$( basename $COMPLETE_PATH | cut -d "." -f 1 )
    for SUBSAMPLE_PATH in $ANALYSIS_DIR/${ORGAN}.*.subsample_dataset.regulon_covariance_analysis.pbz2
    do
        SUBSAMPLE_LABEL=$( basename -s ".subsample_dataset.regulon_covariance_analysis.pbz2" $SUBSAMPLE_PATH )
        OUTPUT_PATH=$OUTPUT_DIR/${SUBSAMPLE_LABEL}.subspace_analysis.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub regulon_covariance_subspace_analysis.sh $COMPLETE_PATH $SUBSAMPLE_PATH $OUTPUT_PATH
        fi
    done
done
