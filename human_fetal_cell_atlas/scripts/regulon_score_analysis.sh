#!/bin/bash
#$ -N bkREGULON
#$ -pe def_slot 1
#$ -cwd
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

ADATA_PATH=$1
GENES_PATH=$2
UNNORMALIZED=$3
OUTPUT_PATH=$4

echo $ADATA_PATH
echo $GENES_PATH
echo $OUTPUT_PATH

REGULONS_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/covariance_TF_gene/CollecTRI_regulons.csv.gz

python regulon_score_analysis.py \
-a $ADATA_PATH \
-g $GENES_PATH \
-u $UNNORMALIZED \
-r $REGULONS_PATH \
-o $OUTPUT_PATH