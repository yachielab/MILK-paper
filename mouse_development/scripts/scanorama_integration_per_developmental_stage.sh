#!/bin/bash
#$ -S /bin/bash
#$ -N bkSCANINT
#$ -cwd
#$ -l s_vmem=256G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

ADATA_PATH=$1
FIGS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/figs
PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed

python scanorama_integration_per_developmental_stage.py \
-a $ADATA_PATH \
-f $FIGS_DIR \
-p $PROCESSED_DIR
