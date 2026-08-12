#!/bin/bash

#$ -S /bin/bash
#$ -N idSHJACCARD
#$ -l s_vmem=60G
#$ -cwd
#$ -t 1:5
#$ -tc 1
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source /home/chae/tool/miniconda3/etc/profile.d/conda.sh
conda activate milk

DICT_PATH=$1
NODE_IDS_PATH=$2
MAPPED_ADATA_PATH=$3
GT_DIR=$4
OUTPUT_DIR=$5
SEED_VAL=$SGE_TASK_ID

python compute_shuffled_cell_type_weighted_jaccard_with_ids.py \
-d $DICT_PATH \
-n $NODE_IDS_PATH \
-m $MAPPED_ADATA_PATH \
-g $GT_DIR \
-o $OUTPUT_DIR \
-s $SEED_VAL

conda deactivate
