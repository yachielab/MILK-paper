library(tidyverse);
library(ape);

args       <- commandArgs(trailingOnly=T)
input_path <- args[1]
tree_path    <- args[2]
out_dir    <- args[3]

tree <- read.tree(tree_path)

input_ids <- readLines(gzfile(input_path))
tip_ids <- input_ids[input_ids %in% tree$tip.label]

t <- keep.tip(tree,tip=tip_ids)
out_label <- sub(".ids.txt.gz",".milk_subtree.nwk",basename(input_path))
outpath <- file.path(out_dir,out_label)
print(outpath)
write.tree(t,outpath)
