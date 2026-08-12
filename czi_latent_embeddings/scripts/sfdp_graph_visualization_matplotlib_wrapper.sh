#!/bin/bash

DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/representative_subsamples
GRAPHS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/graphs/representative_subsamples
# for MILK_DIR in $DOWNSAMPLING_DIR/*.milk.out
for MILK_DIR in $DOWNSAMPLING_DIR/czi.version_20240701.embedding_geneformer.euclidean.sample_1000000.cell_type_disease.milk_celltype.replicate_001.milk.out
do
    LABEL=$( basename -s ".milk.out" $MILK_DIR )
    ADATA_PATH=$DATA_DIR/${LABEL}.h5ad
    if [ ! -f "$ADATA_PATH" ]; then continue; fi
    for r in $( seq 1 1 10 ) 100
    do
        OUTPUT_PATH=$GRAPHS_DIR/${LABEL}.sfdp_graph_${r}.pbz2
        echo $MILK_DIR
        # if [ ! -f "$OUTPUT_PATH" ]
        # then
        #     qsub sfdp_graph_visualization_matplotlib.sh \
        #     $MILK_DIR \
        #     $ADATA_PATH \
        #     $OUTPUT_PATH
        # fi
        qsub sfdp_graph_visualization_matplotlib.sh \
        $MILK_DIR \
        $ADATA_PATH \
        $OUTPUT_PATH
    done
done


# DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/tissue_general_subsets
# DOWNSAMPLING_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/tissue_general_subsets
# GRAPHS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/graphs/tissue_general_subsets
# for MILK_DIR in $DOWNSAMPLING_DIR/*.embedding_geneformer.euclidean.sample_1000000.cell_type_disease.milk_celltype.replicate_001.euclidean.milk.out
# do
#     LABEL=$( basename -s ".euclidean.milk.out" $MILK_DIR )
#     ADATA_PATH=$DATA_DIR/${LABEL}.h5ad
#     if [ ! -f "$ADATA_PATH" ]; then continue; fi
#     OUTPUT_PATH=$GRAPHS_DIR/${LABEL}.sfdp_graph.pbz2
#     echo $MILK_DIR
#     if [ ! -f "$OUTPUT_PATH" ]
#     then
#         qsub sfdp_graph_visualization_matplotlib.sh \
#         $MILK_DIR \
#         $ADATA_PATH \
#         $OUTPUT_PATH
#     fi
# done