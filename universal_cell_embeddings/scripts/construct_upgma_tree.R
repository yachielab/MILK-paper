library(tidyverse);
library(ape);
library(phangorn);

args <- commandArgs(trailingOnly =TRUE)

distance_path <- args[1]

distance_df <- read.csv(distance_path)
distance_df$species_pair <- paste(distance_df$species_a,distance_df$species_b)

identity_df <- aggregate(distance_df[, 4], list(distance_df$species_pair), mean)
identity_df <- identity_df %>% 
    separate_wider_delim(Group.1, " ", names = c("species_a", "species_b")) %>% 
    rename(mrca_size = x)

species <- union(identity_df$species_a, identity_df$species_b)

if (length(species)<3) {
    stop("Less than 3 species present in this MILK subtree. Cannot construct UPGMA tree.")
}

distmat <- data.frame(matrix(ncol = length(species), nrow = length(species)))
diag(distmat) <- 0.0
colnames(distmat) <- species
rownames(distmat) <- species

for (i in 1:nrow(distmat)) {
    for (j in 1:ncol(distmat)) {
        if (j<i) {
            pair <- union(rownames(distmat)[i], colnames(distmat)[j])
            for (row in 1:nrow(identity_df)) {
                match <- union(identity_df[row,]$species_a, identity_df[row,]$species_b)
                if (setequal(pair, match)) {
                    distmat[i,j] <- identity_df[row,]$mrca_size
                }
                    
            }
        }
    }
}

tree <- upgma(distmat)
tree_path <- gsub(".csv.gz",".upgma_tree.nwk",distance_path)
write.tree(tree, file=tree_path)
