#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkIG
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

MILK_DIR=$1
SUBSAMPLE_PATH=$2
OUTPUT_PATH=$3
METADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.biological_features.csv.gz

echo "MILK directory: ${MILK_DIR}"
echo "Metadata file:  ${METADATA_PATH}"
echo "Subsample file: ${SUBSAMPLE_PATH}"
echo "Output path:    ${OUTPUT_PATH}"

python milk_tree_information_gain_analysis.py \
-m $MILK_DIR \
-M $METADATA_PATH \
-s $SUBSAMPLE_PATH \
-o $OUTPUT_PATH
