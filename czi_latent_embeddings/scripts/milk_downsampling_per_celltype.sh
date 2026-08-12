#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkDWNSMPLE
#$ -l s_vmem=32G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt
CELL_TYPE_MAP_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_map.pickle
CELL_TYPE_DICT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type.txt
DOWNSAMPLING_DIR=$1

CELL_TYPE=$( sed -n ${SGE_TASK_ID}p $CELL_TYPES_PATH )
# CELL_TYPE_LABEL=$( echo $CELL_TYPE | sed 's/ /_/g' | sed 's/-/_/g' | sed 's/,//g' | sed 's/\+/_plus_/g' | sed 's/\//_forward_slash_/g' )

OUTPUT_DIR=$DOWNSAMPLING_DIR/downsampling_per_celltype
mkdir -p $OUTPUT_DIR
LABEL=$( basename -s ".milk.out" $DOWNSAMPLING_DIR )
# OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.${CELL_TYPE_LABEL}.pbz2

echo "Downsampling directory: ${DOWNSAMPLING_DIR}"
echo "Cell type: ${CELL_TYPE}"

python milk_downsampling_per_celltype.py \
-d $DOWNSAMPLING_DIR \
-c "$CELL_TYPE" \
-C $CELL_TYPE_DICT_PATH \
-m $CELL_TYPE_MAP_PATH \
-l $LABEL \
-o $OUTPUT_DIR

# if [ ! -f "$OUTPUT_PATH" ]
# then
#     python milk_downsampling_per_celltype.py -d $DOWNSAMPLING_DIR -c "$CELL_TYPE" -C $CELL_TYPE_DICT_PATH -o $OUTPUT_PATH
# else
#     echo "Output file already exists!"
#     echo "  ${OUTPUT_PATH}"
#     echo "Done!"
# fi