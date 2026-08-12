#!/bin/bash
#$ -N bkSCVI
#$ -q gpuv.q
#$ -l v100=1,s_vmem=128G
#$ -cwd
#$ -j y
#$ -o qsub_files

CONCATENATED_ADATA_PATH=$1
MODEL_PATH=$2
INTEGRATED_ADATA_PATH=$3

source $HOME/setenv/scvi_tools.sh

echo "scVI integration of reference atlas"
echo "  Concatenated adata: ${CONCATENATED_ADATA_PATH}"
echo "  Model path:         ${MODEL_PATH}"
echo "  Integrated adata:   ${INTEGRATED_ADATA_PATH}"

python scvi_integration.py \
-c $CONCATENATED_ADATA_PATH \
-m $MODEL_PATH \
-i $INTEGRATED_ADATA_PATH