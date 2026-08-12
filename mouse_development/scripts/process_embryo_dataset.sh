#!/bin/bash
#$ -S /bin/bash
#$ -N bkPROCESS
#$ -cwd
#$ -l s_vmem=64G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

ADATA_PATH=$1
echo $ADATA_PATH

python process_embryo_dataset.py -i $ADATA_PATH
