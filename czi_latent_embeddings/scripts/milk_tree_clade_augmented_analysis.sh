#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkMTREEAA
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

SUBSAMPLE_PATH=$1
MILK_DIR=$2
OUTPUT_PATH=$3

METADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.biological_features.csv.gz

echo "Subsample file: ${SUBSAMPLE_PATH}"
echo "Metadata path: ${METADATA_PATH}"
echo "MILK directory: ${MILK_DIR}"
echo "Output path: ${OUTPUT_PATH}"

python milk_tree_clade_augmented_analysis.py \
-s $SUBSAMPLE_PATH \
-M $METADATA_PATH \
-m $MILK_DIR \
-o $OUTPUT_PATH
