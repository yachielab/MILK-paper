#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCELLADTA
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

DATA_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings
SUBSAMPLE_PATH=$1
OUTPUT_PATH=$2

echo $SUBSAMPLE_PATH
echo $OUTPUT_PATH

python extract_subsampled_cell_type_adata.py \
-d $DATA_DIR \
-s $SUBSAMPLE_PATH \
-o $OUTPUT_PATH
