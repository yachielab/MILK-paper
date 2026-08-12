#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE6
#$ -l arm
#$ -l s_vmem=64G 
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

LABEL="czi.version_20240701"
METADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.biological_features.csv.gz

SAMPLE_SIZE=$1
FEATURE_LABEL=$2
OUTPUT_DIR=$3

python downsampling_random.py \
-a $METADATA_PATH \
-n $SAMPLE_SIZE \
-l $LABEL \
-f $FEATURE_LABEL \
-o $OUTPUT_DIR