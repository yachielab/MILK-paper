#!/bin/bash

SCENIC_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/scenic/expression
for EXPRESSION_PATH in $SCENIC_DIR/*.expression.csv
do
    qsub scenic_pipeline.sh $EXPRESSION_PATH
done