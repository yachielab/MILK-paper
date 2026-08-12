import pandas as pd
import pegasus as pg
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-t','--threads',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def pegasus_fle():
    args = parse_arguments()

    print("Reading", flush=True)
    adata = pg.read_input(args.adata_path)

    print("Neighbors",flush=True)
    pg.neighbors(adata,n_jobs=args.threads,dist="cosine")

    print("Running Diffmap", flush=True)
    pg.diffmap(adata,n_jobs=args.threads)

    print("Running FLE", flush=True)
    pg.fle(adata,n_jobs=args.threads)

    fle_df = pd.DataFrame({
        "id":adata.obs_names,
        "fle1":adata.obsm["X_fle"][:,0],
        "fle2":adata.obsm["X_fle"][:,1],
        "author_cell_type":adata.obs["author_cell_type"],
        "development_stage":adata.obs["development_stage"],
        "lineage":adata.obs["author_major_cell_cluster"]
    })
    fle_df.to_csv(args.output_path,index=False,compression="gzip")

    print("Done!",flush=True)

if __name__ == "__main__":
    pegasus_fle()
