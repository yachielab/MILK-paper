#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCONCAT
#$ -pe def_slot 1
#$ -l s_vmem=128G
#$ -j y
#$ -o qsub_files

SAMPLE_SIZE=$1
SAMPLING_APPROACH=$2
DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/data
SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/subsamples
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/concatenated
source /home/brett/setenv/miniconda.sh

python concatenate_subset_adatas.py \
-s $SUBSAMPLES_DIR \
-n $SAMPLE_SIZE \
-a $SAMPLING_APPROACH \
-d $DATA_DIR \
-o $OUTPUT_DIR
