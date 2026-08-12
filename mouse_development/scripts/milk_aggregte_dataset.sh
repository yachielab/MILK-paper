#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkMILK
#$ -l s_vmem=8G
#$ -pe def_slot 4
#$ -j y
#$ -o qsub_files

INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/no_integration/mouse_development.mouse_development.concatenated.sample_40000.milk_celltype.no_integration.pcs.csv.gz
METRIC=cosine
PERCENTILE=0.01
CACHE_SIZE_LIMIT=10000
ENVIRONMENT_PATH=/home/brett/setenv/miniconda.sh

LABEL=mouse_development.concatenated.no_integration.sample_40000.milk_celltype
OUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/${LABEL}.out
if [ -d "$OUT_DIR" ]; then rm -r $OUT_DIR; fi

source $ENVIRONMENT_PATH

milk \
-i $INPUT_PATH \
-t $PERCENTILE \
-l $LABEL \
-m $METRIC \
-c $CACHE_SIZE_LIMIT \
-T 4 \
--job-scheduler "sge" \
--job-name "bkMILK" \
--job-memory 8 \
--environment-path $ENVIRONMENT_PATH \
-o $OUT_DIR
