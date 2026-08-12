import os
import gzip
import scanpy as sc
import pandas as pd
from argparse import ArgumentParser
from sklearn.metrics import adjusted_rand_score

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-r','--resolution',type=float,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def leiden_clustering_screen():
    args = parse_arguments()
    leiden_resolution = 2**args.resolution
    adata = sc.read_h5ad(args.adata_path)
    
    label = os.path.basename(args.adata_path).replace(".h5ad","")
    info = label.split(".")
    sample_size = int(info[1].split("_")[1])
    subsampling_approach = info[2]
    information_type = info[3]

    cell_type_map = {}
    for i,cell_type in enumerate(adata.obs["Main_cluster_name"].unique()):
        cell_type_map[cell_type] = i

    results_dict = {
        "sample_size":[],
        "subsampling_approach":[],
        "information_type":[],
        "leiden_resolution":[],
        "adjusted_rand_index":[],
        "replicate":[]
    }
    for i in range(3):
        sc.tl.leiden(adata,resolution=leiden_resolution,neighbors_key="neighbors",random_state=i)

        ids = []
        cell_type_labels = []
        leiden_labels = []
        for sample_id,cell_type,leiden_group in zip(adata.obs_names,adata.obs["Main_cluster_name"],adata.obs["leiden"]):
            ids.append(sample_id)
            cell_type_labels.append(cell_type_map[cell_type])
            leiden_labels.append(leiden_group)

        ari = adjusted_rand_score(cell_type_labels,leiden_labels)
        print(f"ARI: {ari}",flush=True)

        results_dict["sample_size"].append(sample_size)
        results_dict["subsampling_approach"].append(subsampling_approach)
        results_dict["information_type"].append(information_type)
        results_dict["leiden_resolution"].append(leiden_resolution)
        results_dict["adjusted_rand_index"].append(ari)
        results_dict["replicate"].append(i)

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    # with gzip.open(args.output_path,"wt") as handle:
    #     handle.write(f"#resolution:{args.resolution}\n")
    #     handle.write(f"#ari:{ari}\n")
    #     for sample_id,cell_type,leiden_group in zip(ids,cell_type_labels,leiden_labels):
    #         handle.write(f"{sample_id},{cell_type},{leiden_group}\n")

    print("Done!",flush=True)

if __name__ == "__main__":
    leiden_clustering_screen()
