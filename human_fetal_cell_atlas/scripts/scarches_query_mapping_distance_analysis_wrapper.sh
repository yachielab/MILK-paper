#!/bin/bash

INTEGRATION_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas
PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/scarches_query_mapping_update
for REFERENCE_ADATA_PATH in $INTEGRATION_DIR/*.scvi_reference.update.h5ad
do
    REFERENCE_LABEL=$( basename -s ".h5ad" $REFERENCE_ADATA_PATH | sed 's/hfca.//g' )
    REFERENCE_MODEL_PATH=$( echo $REFERENCE_ADATA_PATH | sed 's/.h5ad/.model/g' )
    for QUERY_ADATA_PATH in $PROCESSED_DIR/*.no_integration.complete.redo.h5ad
    do
        ORGAN=$( basename $QUERY_ADATA_PATH | cut -d "." -f 1 )
        if [ "$ORGAN" = "293T_3T3" ]; then continue; fi
        OUTPUT_PATH=$OUTPUT_DIR/${ORGAN}.${REFERENCE_LABEL}.scarches_mapping_neighbor_distances.ct_specific.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            echo "${ORGAN}.${REFERENCE_LABEL}"
            if [ "$ORGAN" = "Adrenal" ]
            then
                MEMORY="32G"
            elif [ "$ORGAN" = "Cerebellum" ] || [ "$ORGAN" = "Cerebrum" ]
            then
                MEMORY="64G"
            else
                MEMORY="16G"
            fi
            qsub -l s_vmem=${MEMORY} scarches_query_mapping_distance_analysis.sh $QUERY_ADATA_PATH $REFERENCE_MODEL_PATH $REFERENCE_ADATA_PATH $OUTPUT_PATH
        fi
    done
done
