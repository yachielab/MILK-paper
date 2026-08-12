#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N RELPROPRES
#$ -l arm,s_vmem=25G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3-arm/etc/profile.d/conda.sh
conda activate milkarm

SPC_PATH="$1"
CCT_PATH="$2"
CCTSPC_DIR="$3"
CCTSPC_LIST_PATH="$4"
REL="$5"
OUTPUT_DIR="$6"

python compute_results_purity_by_cladesize.py \
-s "$SPC_PATH" \
-c "$CCT_PATH" \
-p "$CCTSPC_DIR" \
-l "$CCTSPC_LIST_PATH" \
-r "$REL" \
-o "$OUTPUT_DIR" \

conda deactivate
