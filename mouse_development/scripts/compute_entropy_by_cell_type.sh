#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N ctENTROPY
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

INPUT_PATH='/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.pcs.milk.out/output/'
ADATA_PATH='/home/chae/work/milk/mouse_development/pub_data/mapped_adata/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.mapped.h5ad'
THRESH=$1
OUTPUT_DIR='/home/chae/work/milk/mouse_development/analysis/entropy/'

python compute_entropy_by_cell_type.py \
-i $INPUT_PATH \
-a $ADATA_PATH \
-t $THRESH \
-o $OUTPUT_DIR

conda deactivate
