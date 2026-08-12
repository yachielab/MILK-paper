#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N globaldpt
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

ADATA_PATH=$1
INPUT_PATH=$2
OUTPUT_DIR=$3

python global_dpt_random_source.py \
-a $ADATA_PATH \
-i $INPUT_PATH \
-o $OUTPUT_DIR

conda deactivate
