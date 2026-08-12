#!/bin/bash

DICT_PATH='/home/chae/work/milk/mouse_development/analysis/jaccard/sample_100k/mouse_development.concatenated.sample_100000.author_cell_type.milk_celltype.replicate_001.pcs.milk.out.name_clade_dict.pkl'
NODE_IDS_DIR='/home/chae/work/milk/mouse_development/analysis/jaccard/sample_100k/node_ids/'
MAPPED_ADATA_PATH='/home/chae/work/milk/mouse_development/pub_data/mapped_adata/mouse_development.concatenated.sample_100000.author_cell_type.milk_celltype.replicate_001.mapped.h5ad'
GT_DIR='/home/chae/work/milk/mouse_development/pub_data/'
OUTPUT_DIR='/home/chae/work/milk/mouse_development/analysis/jaccard/sample_100k/'

for NODE_IDS_PATH in $NODE_IDS_DIR/*clade_0_10000-*.node_ids.csv.gz
do
    LABEL=$( basename -s ".node_ids.csv.gz" $NODE_IDS_PATH)
    #echo $LABEL
    qsub compute_cell_type_weighted_jaccard_with_ids.sh $DICT_PATH $NODE_IDS_PATH $MAPPED_ADATA_PATH $GT_DIR $OUTPUT_DIR
done