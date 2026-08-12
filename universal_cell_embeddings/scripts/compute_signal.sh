#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N cctSIGNAL
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

TREE_DIR=$1
MAPPED_ADATA_PATH=$2
CHUNK_PATH=$3
OUTPUT_DIR=$4

python compute_signal.py \
-t $TREE_DIR \
-m $MAPPED_ADATA_PATH \
-c $CHUNK_PATH \
-o $OUTPUT_DIR

conda deactivate
