#!/bin/bash
#$ -S /bin/bash
#$ -N bkPEGASUS
#$ -cwd
#$ -l s_vmem=512G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

THREADS=1

source $HOME/setenv/miniconda.sh

ADATA_PATH=$1
OUTPUT_PATH=$2

echo "Pegasus FLE:"
echo "  Input file: $ADATA_PATH"
echo "  Output file: $OUTPUT_PATH"

python pegasus_fle.py -a $ADATA_PATH -t $THREADS -o $OUTPUT_PATH
