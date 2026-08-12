#!/bin/bash
#$ -S /bin/bash
#$ -N bkDMAT
#$ -cwd
#$ -l s_vmem=16G
#$ -pe def_slot 8
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

DATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/data/Eye.pcs.csv.gz
OUTPATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/data/Eye.pcs.pairwise_distance_matrix.cosine.csv.gz

julia --threads 8 distance_matrix.jl -i $DATA_PATH -o $OUTPATH
