#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -l s_vmem=64G,arm
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3-arm/etc/profile.d/conda.sh
conda activate milkrarm

INPUT_PATH=$1
OUTPUT_DIR=$2

Rscript compute_mean_pair_distance_from_chunks.R $INPUT_PATH $OUTPUT_DIR

conda deactivate