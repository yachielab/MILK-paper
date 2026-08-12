#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -l s_vmem=80G,arm
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3-arm/etc/profile.d/conda.sh
conda activate milkarm

TREE_PATH=$1
CHUNK_PATH=$2
MAPPED_ADATA_PATH=$3
OUTPUT_DIR=$4

python compute_pair_distance_from_chunks.py \
-t $TREE_PATH \
-c $CHUNK_PATH \
-m $MAPPED_ADATA_PATH \
-o $OUTPUT_DIR

conda deactivate
