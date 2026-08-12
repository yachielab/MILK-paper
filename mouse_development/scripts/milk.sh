#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLING
#$ -l s_vmem=4G
#$ -pe def_slot 8
#$ -j y
#$ -o qsub_files

INPUT_PATH=$1

METRIC=cosine

PERCENTILE=0.1
CACHE_SIZE_LIMIT=50000
MERGE_THRESHOLD=50000
ENVIRONMENT_PATH=/home/brett/setenv/miniconda.sh

LABEL=$( basename -s ".csv" $INPUT_PATH )
OUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/${LABEL}.milk.out
if [ -d "$OUT_DIR" ]; then rm -r $OUT_DIR; fi

source $ENVIRONMENT_PATH

milk \
-i $INPUT_PATH \
-t $PERCENTILE \
-l $LABEL \
-m $METRIC \
-c $CACHE_SIZE_LIMIT \
-T 8 \
--job-scheduler "sge" \
--job-name "bkMILK" \
--job-memory 8 \
--environment-path $ENVIRONMENT_PATH \
--verbose \
--skip-reconstruction \
-o $OUT_DIR
