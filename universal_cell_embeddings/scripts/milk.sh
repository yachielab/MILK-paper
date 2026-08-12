#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLING
#$ -l s_vmem=4G
#$ -pe def_slot 8
#$ -j y
#$ -o qsub_files

# INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/data/uce.ima_sample.embeddings.csv
INPUT_PATH=$1
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling
METRIC=euclidean
PERCENTILE=0.01
MERGE_THRESHOLD=50000
PARTITION_SIZE=10000
CACHE_SIZE_LIMIT=10000

ENVIRONMENT_PATH=/home/brett/setenv/miniconda.sh
source $ENVIRONMENT_PATH

# LABEL="uce.ima_sample"
LABEL=$( basename -s ".embeddings.csv" $INPUT_PATH )

OUTPUT_DIR=$DOWNSAMPLING_DIR/${LABEL}.${METRIC}.milk.out
if [ -d "$OUTPUT_DIR" ]; then rm -r $OUTPUT_DIR; fi

milk \
-i $INPUT_PATH \
-t $PERCENTILE \
-l $LABEL \
-m $METRIC \
-c $CACHE_SIZE_LIMIT \
-p $PARTITION_SIZE \
-M $MERGE_THRESHOLD \
-T 8 \
--job-scheduler "sge" \
--job-name "bkMILK" \
--job-memory 8 \
--environment-path $ENVIRONMENT_PATH \
--verbose \
-o $OUTPUT_DIR
