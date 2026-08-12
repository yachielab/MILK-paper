#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLING
#$ -l s_vmem=4G
#$ -pe def_slot 8
#$ -j y
#$ -o qsub_files

INPUT_PATH=$1
OUTPUT_DIR=$2
METRIC=$3
PERCENTILE=0.1
# CACHE_SIZE_LIMIT=10000
# PARTITION_SIZE=10000
MERGE_THRESHOLD=50000
PARTITION_SIZE=10000
CACHE_SIZE_LIMIT=10000

LABEL=$( basename -s ".csv" $INPUT_PATH )

ENVIRONMENT_PATH=/home/brett/setenv/miniconda.sh
source $ENVIRONMENT_PATH

MILK_DIR=$OUTPUT_DIR/${LABEL}.milk.out
if [ -d "$MILK_DIR" ]; then rm -r $MILK_DIR; fi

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
--skip-reconstruction \
-o $MILK_DIR
