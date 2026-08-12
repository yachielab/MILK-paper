#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCELLTREE
#$ -l s_vmem=32G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt
CELL_TYPE_MAP_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_map.pickle
CELL_TYPE=$( sed -n ${SGE_TASK_ID}p $CELL_TYPES_PATH )

INPUT_DIR=$1
SUBSAMPLES_DIR=$2

FILE_LABEL=$( basename $( dirname $INPUT_DIR ) | sed 's/.milk.out//g' )

# CELL_TREE_PATH=$INPUT_DIR/${FILE_LABEL}.${CELL_TYPE_LABEL}.pbz2
# FULL_LABEL=$( basename -s ".pbz2" $CELL_TREE_PATH )
# OUTPUT_PATH=$SUBSAMPLES_DIR/${FULL_LABEL}.cutoff_${CUTOFF}.milk_celltype.subsample.txt.gz

echo "Input directory: ${INPUT_DIR}"
echo "Cell type: ${CELL_TYPE}"

python cell_tree_cutoff_subsampling.py \
-i $INPUT_DIR \
-l $FILE_LABEL \
-m $CELL_TYPE_MAP_PATH \
-c "$CELL_TYPE" \
-o $SUBSAMPLES_DIR

# if [ ! -f "$OUTPUT_PATH" ]
# then
#     python cell_tree_cutoff_subsampling.py \
#     -c $CELL_TREE_PATH \
#     -C $CUTOFF \
#     -o $OUTPUT_PATH
# else
#     echo "Output file already exists!"
#     echo "  ${OUTPUT_PATH}"
#     echo "Done!"
# fi
