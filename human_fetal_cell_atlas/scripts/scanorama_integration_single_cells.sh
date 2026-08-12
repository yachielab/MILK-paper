#!/bin/bash
#$ -S /bin/bash
#$ -N bkINT
#$ -l s_vmem=512G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

SAMPLE_SIZE=$1
SAMPLING_APPROACH=$2

SUBSAMPLES_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/subsamples
PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/integration/single_cell

python scanorama_integration_single_cells.py \
-s $SUBSAMPLES_DIR \
-p $PROCESSED_DIR \
-n $SAMPLE_SIZE \
-a $SAMPLING_APPROACH \
-o $OUTPUT_DIR
