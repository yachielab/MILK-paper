#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/leiden_clustering_resolution_update
for ADATA_PATH in $INPUT_DIR/*.random.*.h5ad
do
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    for RESOLUTION in $( seq 0 1 10 )
    do
        RESOLUTION_LABEL=$(  echo $RESOLUTION | sed 's/\.//g' )
        OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.resolution_exp${RESOLUTION_LABEL}.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub leiden_clustering_screen.sh $ADATA_PATH $RESOLUTION $OUTPUT_PATH
        fi
    done
done
