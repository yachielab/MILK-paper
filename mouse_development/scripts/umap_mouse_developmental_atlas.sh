#!/bin/bash
#$ -N bkUMAP
#$ -l s_vmem=128G
#$ -l arm
#$ -cwd
#$ -j y
#$ -o qsub_files

ADATA_PATH=$1

source $HOME/setenv/miniconda_arm.sh

echo $ADATA_PATH

python umap_mouse_developmental_atlas.py -a $ADATA_PATH