#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N clpseudo
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

#source $HOME/setenv/miniconda.sh
conda activate milk

INPUT_DIR=$1
OUTPUT_PATH=$2

PROCESSED_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/processed

python partitioned_pseudotime_correlation_analysis.py \
-i $INPUT_DIR \
-p $PROCESSED_DIR \
-o $OUTPUT_PATH

conda deactivate
