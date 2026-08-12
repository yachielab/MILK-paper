#!/bin/bash

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/leiden_clustering_resolution
# for ADATA_PATH in $INPUT_DIR/*.sample_10000.*.h5ad $INPUT_DIR/*.sample_30000.*.h5ad
# for ADATA_PATH in $INPUT_DIR/*.sample_100000.*.h5ad
# for ADATA_PATH in $INPUT_DIR/*.sample_300000.*.h5ad $INPUT_DIR/*.sample_1000000.*.h5ad
# do
#     echo $ADATA_PATH
#     LABEL=$( basename -s ".h5ad" $ADATA_PATH )
#     for RESOLUTON_EXP in $( seq 1 1 16 )
#     do
#         OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.resolution_exp_${RESOLUTON_EXP}.csv.gz
#         if [ ! -f "$OUTPUT_PATH" ]
#         then
#             qsub leiden_clustering_screen_array.sh $ADATA_PATH
#             break
#         fi
#     done
# done

# for ADATA_PATH in $INPUT_DIR/*.sample_10000.*.h5ad $INPUT_DIR/*.sample_30000.*.h5ad
# for ADATA_PATH in $INPUT_DIR/*.sample_100000.*.h5ad
# for ADATA_PATH in $INPUT_DIR/*.sample_300000.*.h5ad
# for ADATA_PATH in $INPUT_DIR/*.sample_1000000.*.h5ad
for ADATA_PATH in $INPUT_DIR/*.h5ad
do
    echo $ADATA_PATH
    if [[ "$ADATA_PATH" = *.processed_genes.h5ad ]]; then continue; fi
    LABEL=$( basename -s ".h5ad" $ADATA_PATH )
    for RESOLUTON_EXP in $( seq 1 1 16 )
    do
        OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.resolution_exp_${RESOLUTON_EXP}.csv.gz
        if [ ! -f "$OUTPUT_PATH" ]
        then
            qsub leiden_clustering_screen.sh $ADATA_PATH $RESOLUTON_EXP
        fi
    done
done
