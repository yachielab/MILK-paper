#!/bin/bash

# INPUT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/rejection
# for SAMPLE_DIR in $INPUT_DIR/PRESUME_sigma*_trial*
# do
#     echo $SAMPLE_DIR
#     qsub branch_length_optimization.sh $SAMPLE_DIR
# done

# INPUT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/random
# for SAMPLE_DIR in $INPUT_DIR/PRESUME_sigma*_trial*
# do
#     echo $SAMPLE_DIR
#     qsub branch_length_optimization.sh $SAMPLE_DIR
# done

# INPUT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/batch_rejection
# for SAMPLE_DIR in $INPUT_DIR/PRESUME_sigma*_trial*
# do
#     echo $SAMPLE_DIR
#     qsub branch_length_optimization.sh $SAMPLE_DIR
# done

SAMPLES_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/multiple_instance_batch_rejection_sampling/samples
for SAMPLE_DIR in $SAMPLES_DIR/*/PRESUME_sigma*_trial*
do
    qsub branch_length_optimization.sh $SAMPLE_DIR
    break
done

