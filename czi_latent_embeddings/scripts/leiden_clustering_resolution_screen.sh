#!/bin/bash
#$ -N globalleiden
#$ -l s_vmem=32G
#$ -l arm
#$ -pe def_slot 4
#$ -cwd
#$ -j y
#$ -o qsub_files

ADATA_PATH="$1"
RESOLUTON_EXP="$2"
OUTPUT_PATH="$3"
THREADS=4

echo $ADATA_PATH
echo $RESOLUTON_EXP
echo $OUTPUT_PATH

if [ ! -f "$OUTPUT_PATH" ]
then
    source /home/chae/tool/miniconda3-arm/etc/profile.d/conda.sh
    conda activate milkarm
    python leiden_clustering_resolution_screen.py \
    -a "$ADATA_PATH" \
    -r "$RESOLUTON_EXP" \
    -t "$THREADS" \
    -o "$OUTPUT_PATH"
else
    echo "File already exists."

fi