#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N cctJACCARD
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

INPUT_PATH=$1
MAPPED_ADATA_PATH=$2
GT_PATH=$3
OUTPUT_DIR=$4

python compute_species_weighted_jaccard.py \
-i $INPUT_PATH \
-m $MAPPED_ADATA_PATH \
-g $GT_PATH \
-o $OUTPUT_DIR

conda deactivate
