#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLE7
#$ -pe def_slot 1
#$ -l arm
#$ -l s_vmem=64G 
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

METADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.biological_features.csv.gz

MILK_DIR=$1
FEATURE_LABEL=$2
SAMPLE_SIZE=$3
OUTPUT_PATH=$4

TISSUE_GENERAL=$( basename $MILK_DIR | cut -d "." -f 3 )

python downsampling_milk_celltype.py \
-a $METADATA_PATH \
-m $MILK_DIR \
-f $FEATURE_LABEL \
-t $TISSUE_GENERAL \
-n $SAMPLE_SIZE \
-o $OUTPUT_PATH
