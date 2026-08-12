#!/bin/bash
#$ -S /bin/bash
#$ -N bkCOSINE
#$ -cwd
#$ -l s_vmem=16G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

SUBSAMPLE_PATH=$1
OUTPUT_PATH=$2
ORGAN=$( basename $SUBSAMPLE_PATH | cut -d "." -f 1 )

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/data
INPUT_PATH=$INPUT_DIR/${ORGAN}.pcs.csv.gz

echo "Medoid distances:"
echo "  Input file: $INPUT_PATH"
echo "  SUBSAMPLE file: $SUBSAMPLE_PATH"
echo "  Output file: $OUTPUT_PATH"

julia pairwise_cosine_distances.jl \
-i $INPUT_PATH \
-s $SUBSAMPLE_PATH \
-o $OUTPUT_PATH
