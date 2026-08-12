library(tidyverse)
library(igraph)
library(ggraph)
library(paletteer)

args <- commandArgs(trailingOnly=T)
milk_dir <- args[1]
output_path <- args[2]


processed_dir <- "/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/workspace/human_fetal_cell_atlas/processed"

vertices_path <- file.path(milk_dir,"output","vertices.csv.gz")
edges_path <- file.path(milk_dir,"output","edges.csv.gz")

organ <- strsplit(basename(milk_dir),"\\.")[[1]][1]
metadata_path <- file.path(processed_dir,paste0(organ,".no_integration.complete.metadata.redo.csv.gz"))

metadata_df <- read.csv(metadata_path) %>%
    dplyr::rename(representative_id = X) %>%
    filter(cell_type != "nan")

edges_df <- read.csv(edges_path)
vertices_df <- read.csv(vertices_path) %>%
    left_join(metadata_df,by=c("representative_id"))

g <- graph_from_data_frame(edges_df,vertices=vertices_df)

n_cols <- length(unique(vertices_df$cell_type))
cols <- colorRampPalette(paletteer_d("RColorBrewer::Spectral"))(n_cols)

p <- ggraph(g,layout="dendrogram") + 
    geom_edge_diagonal(color="lightgray",width=0.5,alpha=0.5) +
    geom_node_point(aes(color=cell_type,size=group_size),alpha=0.75,stroke=0) +
    scale_color_manual(values=cols,name="Sampling iteration") +
    scale_size(range=c(0.5,10),name="Rejection group size") +
    guides(
        color = guide_legend(override.aes=list(size=5,alpha=1),title.position="top",title.hjust=0.5),
        size = guide_legend(title.position="top",title.hjust=0.5)
    ) +
    labs(title = organ) +
    coord_cartesian(clip = "off") +
    theme_minimal() + theme(
        aspect.ratio = 0.25,
        legend.position = "bottom",
        legend.direction = "vertical",
        legend.title = element_text(size=12),
        legend.text  = element_text(size=12),
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.title = element_blank(),
        plot.title = element_text(size=12,hjust=0.5)
    )

ggsave(output_path,plot=p,dpi="retina",width=16,height=16)

print("Done!")