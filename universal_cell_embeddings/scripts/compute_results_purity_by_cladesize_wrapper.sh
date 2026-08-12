#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

SPC_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/species/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.relative_proportion_sweep.species_merged_results.csv.gz"
CCT_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/coarse_cell_type/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.relative_proportion_sweep.coarse_cell_type_merged_results.csv.gz"
CCTSPC_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/coarse_cell_type_species/raw_output/"
CCTSPC_LIST_PATH="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/coarse_cell_type_species/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.observed_coarse_cell_type_mapped_species_pairs.csv.gz"
OUTPUT_DIR="/home/chae/work/milk/universal_cell_embeddings/analysis/purity_by_cladesize/relative_proportion_sweep_raw_results/"

START=0.0
END=1.0
INC=0.01

for i in $(seq $START $INC $END); do
    qsub compute_results_purity_by_cladesize.sh "$SPC_PATH" "$CCT_PATH" "$CCTSPC_DIR" "$CCTSPC_LIST_PATH" "$i" "$OUTPUT_DIR" 
done

