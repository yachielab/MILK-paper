#!/bin/bash

# PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed
# for INPUT_PATH in $PROCESSED_DIR/mouse_development.Theiler_stage_*.no_integration.csv
# do
#     echo $INPUT_PATH
#     qsub milk.sh $INPUT_PATH
# done

# PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/data/embryo
# for INPUT_PATH in $PROCESSED_DIR/mouse_development.embryo_*.pcs.csv # TODO: there is one file that is still being processed, so need to milk that
# do
#     qsub milk.sh $INPUT_PATH
# done

# INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/data/embryo/mouse_development.embryo_74.pcs.csv
# qsub milk.sh $INPUT_PATH

# PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated
# for INPUT_PATH in $PROCESSED_DIR/*.pcs.csv
# do
#     qsub milk.sh $INPUT_PATH
# done

PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/integrated
for INPUT_PATH in $PROCESSED_DIR/*.embeddings.csv
do
    qsub milk.sh $INPUT_PATH
done