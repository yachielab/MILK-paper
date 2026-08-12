#!/bin/bash
#$ -S /bin/bash
#$ -N bkSCANO
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

ADATA_PATH=$1
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/integration

python scanorama_integration_concatenated_adata.py \
-a $ADATA_PATH \
-o $OUTPUT_DIR
