#!/bin/bash
#$ -N bkREGULON
#$ -pe def_slot 1
#$ -cwd
#$ -l s_vmem=128G 
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

COMPLETE_PATH=$1
OUTPUT_PATH=$2

echo $COMPLETE_PATH
echo $OUTPUT_PATH

PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed
REGULONS_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/covariance_TF_gene/CollecTRI_regulons.csv.gz

python regulon_score_analysis_processing.py \
-c $COMPLETE_PATH \
-r $REGULONS_PATH \
-p $PROCESSED_DIR \
-o $OUTPUT_PATH