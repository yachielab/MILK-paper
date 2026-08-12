#!/bin/bash

DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/adatas/concatenated
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas
GRAPHS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/graphs/sfdp
# for MILK_DIR in $DOWNSAMPLING_DIR/*.pcs.milk.out
# do
#     LABEL=$( basename -s ".pcs.milk.out" $MILK_DIR )
#     ADATA_PATH=$DATA_DIR/${LABEL}.h5ad
#     if [ ! -f "$ADATA_PATH" ]; then continue; fi
#     for r in $( seq 1 1 3 )
#     do
#         OUTPUT_PATH=$GRAPHS_DIR/${LABEL}.sfdp_graph_${r}.pbz2
#         if [ ! -f "$OUTPUT_PATH" ]
#         then
#             qsub sfdp_graph_visualization_matplotlib.sh \
#             $MILK_DIR \
#             $ADATA_PATH \
#             $OUTPUT_PATH
#         fi
#     done
# done

MILK_DIR=$DOWNSAMPLING_DIR/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.pcs.milk.out
LABEL=$( basename -s ".pcs.milk.out" $MILK_DIR )
ADATA_PATH=$DATA_DIR/${LABEL}.h5ad
if [ ! -f "$ADATA_PATH" ]; then continue; fi
for r in $( seq 1 1 3 )
do
    OUTPUT_PATH=$GRAPHS_DIR/${LABEL}.sfdp_graph_${r}.pbz2
    if [ ! -f "$OUTPUT_PATH" ]
    then
        qsub sfdp_graph_visualization_matplotlib.sh \
        $MILK_DIR \
        $ADATA_PATH \
        $OUTPUT_PATH
    fi
done