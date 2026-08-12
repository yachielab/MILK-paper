#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N cctPAIRCHUNK
#$ -l s_vmem=128G,arm
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3-arm/etc/profile.d/conda.sh
conda activate milkarm

INPUT_PATH="$1"
CHUNK_SIZE="$2"
MAPPED_ADATA_PATH="$3"
OUTPUT_DIR="$4"

python pair_distance_cell_pair_chunks.py \
-i $INPUT_PATH \
-c $CHUNK_SIZE \
-m $MAPPED_ADATA_PATH \
-o $OUTPUT_DIR

conda deactivate
