#!/bin/bash
#$ -N bkLEIDEN
#$ -l s_vmem=32G
#$ -l arm
#$ -pe def_slot 4
#$ -cwd
#$ -j y
#$ -t 1:16
#$ -tc 4
#$ -o qsub_files

ADATA_PATH=$1
LABEL=$( basename -s ".h5ad" $ADATA_PATH )
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/leiden_clustering_resolution
RESOLUTON_EXP=$SGE_TASK_ID
OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.resolution_exp_${RESOLUTON_EXP}.csv.gz
echo $ADATA_PATH
echo $RESOLUTON_EXP
echo $OUTPUT_PATH

if [ ! -f "$OUTPUT_PATH" ]
then
    source $HOME/setenv/miniconda_arm.sh
    python leiden_clustering_screen.py \
    -a $ADATA_PATH \
    -r $RESOLUTON_EXP \
    -t 4 \
    -o $OUTPUT_PATH
else
    echo "Done!"
fi