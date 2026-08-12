#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N cctDISTBUFF
#$ -l s_vmem=128G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3/etc/profile.d/conda.sh
conda activate milk

INPUT_PATH=$1
MAPPED_ADATA_PATH=$2
OUTPUT_DIR=$3

python compute_pair_distance.py \
-i $INPUT_PATH \
-m $MAPPED_ADATA_PATH \
-o $OUTPUT_DIR

conda deactivate
