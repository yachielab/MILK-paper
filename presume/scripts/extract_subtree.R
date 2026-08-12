library(tidyverse)
library(ape)

args <- commandArgs(trailingOnly=T)
sample_dir <- args[1]
gt_path <- args[2]

gt <- read.tree(gt_path)

for (sample_path in list.files(sample_dir,pattern="sample.",full.names=T)) {
    if (!endsWith(sample_path,".txt.gz")) { next }
    sampled_ids <- scan(sample_path,character())
    t <- keep.tip(gt,tip=sampled_ids)
    outpath <- sub(".txt.gz",".nwk",sample_path)
    write.tree(t,outpath)
}

# for (sample_path in list.files(sample_dir,pattern="random_sampling",full.names=T)) {
#     if (!endsWith(sample_path,".txt.gz")) { next }
#     sampled_ids <- scan(sample_path,character())
#     t <- keep.tip(gt,tip=sampled_ids)
#     outpath <- sub(".txt.gz",".nwk",sample_path)
#     write.tree(t,outpath)
# }

print("Done!")
