#!/bin/bash

INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/data/Eye.pcs.csv.gz
METRIC=cosine
PERCENTILE=0.1
CACHE_SIZE_LIMIT=10000
LABEL="Eye"
OUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/work/Eye.no_integration.filtered.pcs.milk.out
if [ -d "$OUT_DIR" ]
then
	rm -r $OUT_DIR
fi

milk -i $INPUT_PATH -t $PERCENTILE -m $METRIC -c $CACHE_SIZE_LIMIT -o $OUT_DIR
