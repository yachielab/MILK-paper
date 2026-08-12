#!/bin/bash

DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling
OUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/paga_connectivity_agreement
# for TREE_DIR in $DOWNSAMPLING_DIR/mouse_development.Theiler_stage_*.no_integration.milk.out/output
# do
#     LABEL=$( basename $( dirname $TREE_DIR ) | cut -d "." -f 1-2 )
#     OUTPATH=$OUT_DIR/${LABEL}.paga_connectivity_agreement.csv.gz
#     if [ ! -f "$OUTPATH" ]
#     then
#         qsub paga_connectivity_agreement_analysis.sh $TREE_DIR $OUTPATH
#     fi
# done

PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated
for TREE_DIR in $DOWNSAMPLING_DIR/milk_trees_atlas/*.pcs.milk.out/output
do
    LABEL=$( basename -s ".pcs.milk.out" $( dirname $TREE_DIR ) )
    OUTPATH=$OUT_DIR/${LABEL}.paga_connectivity_agreement.csv.gz
    if [ ! -f "$OUTPATH" ]
    then
        qsub paga_connectivity_agreement_analysis.sh $TREE_DIR $PROCESSED_DIR $OUTPATH
    fi
done