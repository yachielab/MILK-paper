#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N ctSUBTREE
#$ -l s_vmem=60G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

IDS_PATH=$1
TREE_PATH=$2
OUTPUT_DIR=$3

echo "  Input IDs path:  ${IDS_PATH}"
Rscript extract_subtree.R $IDS_PATH $TREE_PATH $OUTPUT_DIR

conda deactivate