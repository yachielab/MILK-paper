#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSUBSET
#$ -pe def_slot 1
#$ -l s_vmem=128G
#$ -l arm
#$ -j y
#$ -o qsub_files

SUBSAMPLES_PATH=$1
DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/data/theiler_stage
source /home/brett/setenv/miniconda_arm.sh

python extract_adata_subset.py -s $SUBSAMPLES_PATH -d $DATA_DIR