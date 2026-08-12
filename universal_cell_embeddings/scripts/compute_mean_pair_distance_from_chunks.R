library(tidyverse);
library(ape);
library(phangorn);
library(gtools);
library(stats);
library(dplyr);
library(reshape2);

args <- commandArgs(trailingOnly =TRUE)
path <- args[1]
output_dir <- args[2]

cat("Input file path: ", path, "\n")

output_path <- file.path(output_dir, gsub(".pair_distance.csv.gz",".mean_pair_distance.csv.gz",basename(path)))

cat("Output file path: ", output_path, "\n")

distance_df <- read.csv(path)
distance_df$species_pair <- paste(distance_df$species_a,distance_df$species_b)
identity_df <- aggregate(distance_df$mrca_size, list(distance_df$species_pair), mean) %>% rename(species_pair=Group.1, mean_mrca_size=x) 
identity_df$n_pairs <- nrow(distance_df)
identity_df$n_chunk <- strsplit(strsplit(basename(path), "\\.")[[1]][8], "_")[[1]][3]
identity_df$cct <- strsplit(basename(path), "\\.")[[1]][5]

write_csv(identity_df, output_path)