#!/bin/bash
#$ -S /bin/bash
#$ -N bkLEIDEN
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

ADATA_PATH=$1
OUTPUT_PATH=$2
LEIDEN_DIR=/home/chae/work/milk/czi_latent_embeddings/leiden_sweep/global

echo $ADATA_PATH
echo $OUTPUT_PATH

python recompute_leiden_with_optimized_resolution.py \
-a $ADATA_PATH \
-l $LEIDEN_DIR \
-o $OUTPUT_PATH
