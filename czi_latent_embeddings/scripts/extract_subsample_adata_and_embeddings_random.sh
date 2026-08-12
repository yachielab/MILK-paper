#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkEXTRACT
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

DATA_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings
SUBSAMPLE_PATH=$1
MODEL=$2
OUTPUT_PATH=$3

echo $SUBSAMPLE_PATH
echo $MODEL
echo $OUTPUT_PATH

python extract_subsample_adata_and_embeddings_random.py \
-s $SUBSAMPLE_PATH \
-d $DATA_DIR \
-m $MODEL \
-o $OUTPUT_PATH
