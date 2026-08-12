#!/bin/bash
#$ -N bkREG_COV
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

ADATA_PATH=$1
UNNORMALIZED=$2
OUTPUT_PATH=$3

echo $ADATA_PATH
echo $OUTPUT_PATH

REGULONS_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/covariance_TF_gene/CollecTRI_regulons.csv.gz
PROCESSED_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed

python regulon_covariance_analysis.py \
-a $ADATA_PATH \
-p $PROCESSED_DIR \
-u $UNNORMALIZED \
-r $REGULONS_PATH \
-o $OUTPUT_PATH