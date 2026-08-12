#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLING
#$ -l s_vmem=8G
#$ -l ljob
#$ -pe def_slot 4
#$ -j y
#$ -o qsub_files

INPUT_PATH=$1
METRIC=$2
LABEL=$3
OUTPUT_DIR=$4

BATCH_SIZE=10

PERCENTILE=0.01
CACHE_SIZE_LIMIT=50000
ENVIRONMENT_PATH=/home/brett/setenv/miniconda.sh
source $ENVIRONMENT_PATH

PARTITION_SIZE=15000

milk \
-i $INPUT_PATH \
-t $PERCENTILE \
-l $LABEL \
-m $METRIC \
-b $BATCH_SIZE \
-p $PARTITION_SIZE \
-c $CACHE_SIZE_LIMIT \
-T 4 \
--hpc-mode \
--job-scheduler "sge" \
--job-name "bkMILK" \
--job-memory 8 \
--environment-path $ENVIRONMENT_PATH \
--verbose \
-o $OUTPUT_DIR
