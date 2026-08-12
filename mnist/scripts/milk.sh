#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLING
#$ -l s_vmem=16G
#$ -l ljob
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mnist/data/mnist.input.csv
METRIC=cosine
LABEL=mnist
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mnist/downsampling_0th

BATCH_SIZE=10

PERCENTILE=0
CACHE_SIZE_LIMIT=50000
ENVIRONMENT_PATH=/home/brett/setenv/miniconda.sh
source $ENVIRONMENT_PATH

milk \
-i $INPUT_PATH \
-t $PERCENTILE \
-l $LABEL \
-m $METRIC \
-b $BATCH_SIZE \
-c $CACHE_SIZE_LIMIT \
-T 1 \
--job-scheduler "sge" \
--job-name "bkMILK" \
--job-memory 16 \
--environment-path $ENVIRONMENT_PATH \
--verbose \
-o $OUTPUT_DIR
