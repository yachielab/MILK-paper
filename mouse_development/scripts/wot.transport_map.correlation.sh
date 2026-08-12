#!/bin/bash
#$ -S /bin/bash
#$ -N bkTMAPCORR
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/mouse_development.concatenated.no_integration.sample_40000.milk_celltype.out/tree_representation
TMAP_PATH=$1
OUTPUT_PATH=$2

echo "wot.transport_map.correlation.py"
echo "  Transport map file: ${TMAP_PATH}"
echo "  Output file: ${OUTPUT_PATH}"

python wot.transport_map.correlation.py \
-i $INPUT_DIR \
-t $TMAP_PATH \
-o $OUTPUT_PATH
