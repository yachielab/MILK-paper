#!/bin/bash

# DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/data
# OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/milk_global_threshold
# for INPUT_PATH in $DATA_DIR/*.pcs.csv
# do
#     ORGAN=$( basename $INPUT_PATH | cut -d "." -f 1 )
#     echo $INPUT_PATH
#     qsub milk.sh $INPUT_PATH $OUTPUT_DIR cosine
# done

# DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas
# OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/atlas_milk_trees
# for INPUT_PATH in $DATA_DIR/*.embeddings.csv
# do
#     ORGAN=$( basename $INPUT_PATH | cut -d "." -f 1 )
#     echo $INPUT_PATH
#     qsub milk.sh $INPUT_PATH $OUTPUT_DIR euclidean
# done

INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/regulon_activity_scores/global_matrices/hfca.sample_30000.milk_celltype.replicate_001.metacell.subsample_dataset.regulon_scores.input.csv
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/regulon_score_milk_trees
qsub milk.sh $INPUT_PATH $OUTPUT_DIR cosine