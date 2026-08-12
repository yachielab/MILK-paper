#!/bin/bash

TMAP_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/wot/tmaps
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/wot/correlation_analysis
for TMAP_PATH in $TMAP_DIR/*.h5ad
do
    echo $TMAP_PATH
    LABEL=$( basename -s ".0.h5ad" $TMAP_PATH | sed 's/\.0//g' )
    OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.transport_probability_map_estimate.correlation.csv.gz
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub wot.transport_map.correlation.sh $TMAP_PATH $OUTPUT_PATH
    fi
done