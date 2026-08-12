#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/leiden_clustering_resolution
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/benchmarking_analysis/out
# for INPUT_PATH in $INPUT_DIR/*.sample_10000.*.csv.gz
# for INPUT_PATH in $INPUT_DIR/*.sample_30000.*.csv.gz
# for INPUT_PATH in $INPUT_DIR/*.sample_100000.*.csv.gz
# for INPUT_PATH in $INPUT_DIR/*.sample_300000.*.csv.gz
for INPUT_PATH in $INPUT_DIR/*.csv.gz
do
    echo $INPUT_PATH
    FILE_NAME=$( basename $INPUT_PATH )
    OUTPUT_PATH=$OUTPUT_DIR/${FILE_NAME}
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub cluster_based_benchmarking_analysis.sh $INPUT_PATH $OUTPUT_PATH
    fi
done

# INPUT_PATHLIST=$INPUT_DIR/cluster_based_benchmarking_analysis_pathlist.txt
# if [ -f $INPUT_PATHLIST ]; then rm $INPUT_PATHLIST; fi
# for INPUT_PATH in $INPUT_DIR/*.csv.gz
# do
#     FILE_NAME=$( basename $INPUT_PATH )
#     OUTPUT_PATH=$OUTPUT_DIR/${FILE_NAME}
#     if [ ! -f "$OUTPUT_PATH" ]
#     then
#         echo $INPUT_PATH >> $INPUT_PATHLIST
#     fi
# done
# N_FILES=$( cat $INPUT_PATHLIST | wc -l )
# qsub -t 1:$N_FILES -tc 100 cluster_based_benchmarking_analysis_array.sh $INPUT_PATHLIST
