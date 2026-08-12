#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/subsamples
# for SUBSAMPLES_PATH in $INPUT_DIR/*.txt.gz
# do
#     OUTPATH=$( echo $SUBSAMPLES_PATH | sed 's/\.txt\.gz/\.h5ad/g' )
#     if [ ! -f "$OUTPATH" ]
#     then
#         echo $SUBSAMPLES_PATH
#         qsub extract_adata_subset.sh $SUBSAMPLES_PATH
#     fi
# done

for SUBSAMPLES_PATH in $INPUT_DIR/*.txt.gz
do
    OUTPATH=$( echo $SUBSAMPLES_PATH | sed 's/\.txt\.gz/\.h5ad/g' )
    if [ ! -f "$OUTPATH" ]
    then
        echo $SUBSAMPLES_PATH
        qsub extract_adata_subset.sh $SUBSAMPLES_PATH
    fi
    # echo $OUTPATH
    # qsub extract_adata_subset.sh $SUBSAMPLES_PATH
done