#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkHIERCHY
#$ -l s_vmem=32G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

SCRIPT_PATH=/home/brett/work/RepresentativeSubsampling/milk/src/hierarchical_reconstruction.jl

# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/czi.version_20240701.embedding_scvi.milk.out
# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/czi.version_20240701.embedding_scgpt.milk.out
# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/czi.version_20240701.embedding_geneformer.milk.out
MILK_DIR=$1

echo $MILK_DIR

julia $SCRIPT_PATH -i $MILK_DIR

echo "Done!"