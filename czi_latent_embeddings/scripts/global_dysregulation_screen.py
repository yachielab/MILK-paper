import os
import gzip
import scanpy as sc
import pandas as pd
from argparse import ArgumentParser
import numpy as np
import pickle
import ast

import seaborn as sns
import matplotlib.pyplot as plt
from glob import glob

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-l','--leiden-res-df-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    
    return parser.parse_args()

def global_dysregulation_screen():
    args = parse_arguments()

    adata_path = args.adata_path
    leiden_res_df_path = args.leiden_res_df_path
    output_path = args.output_path

    print(f'adata path: {adata_path}', flush=True)
    print(f'output path: {output_path}', flush=True)

    leiden_res_df = pd.read_csv(leiden_res_df_path)

    label = os.path.basename(adata_path).replace(".h5ad","")
    info = label.split(".")
    model = info[2].split("_")[1]
    metric = info[3]
    target_sample_size = int(info[4].split("_")[1])
    subsampling_feature_label = info[5]
    subsampling_approach = info[6]
    replicate = int(info[7].split("_")[1])

    resolution = leiden_res_df[leiden_res_df['model']==model].leiden_resolution.item()

    adata = sc.read_h5ad(adata_path)
    adata.obs_names_make_unique()
    print(f'adata read', flush=True)

    adata = adata.copy()
    adata.obsm[f'X_{model}'] = np.nan_to_num(adata.obsm[f'X_{model}'], nan=0.0)
    print(f'{adata.shape}', flush=True)
    print(f'NaN entries from adata removed', flush=True)

    sc.pp.neighbors(adata, metric=metric, n_neighbors=50, use_rep=f'X_{model}')
    print(f'knn graph computed', flush=True)

    sc.tl.leiden(adata,resolution=resolution,neighbors_key="neighbors", flavor='igraph', n_iterations=2)
    print(f'leiden clustering complete', flush=True)

    results = []
    
    cell_types = adata.obs['cell_type'].astype(str)
    disease = adata.obs['disease'].astype(str).str.lower()

    for cell_type in cell_types.unique():
        mask_ct = cell_types==cell_type
        diseases_in_ct = sorted(set(disease[mask_ct].unique()))
    
        for dis in [d for d in diseases_in_ct if d != 'normal']:
            mask_normal  = mask_ct & (disease == 'normal')
            mask_disease = mask_ct & (disease == dis)
    
            n_normal  = int(mask_normal.sum())
            n_dis     = int(mask_disease.sum())
            if n_normal == 0 or n_dis == 0:
                continue
    
            grp = np.full(adata.n_obs, '', dtype=object)
            grp[mask_normal]  = 'normal'
            grp[mask_disease] = 'disease'
            pair_mask = mask_normal | mask_disease
    
            df_pair = pd.DataFrame({
                "group": grp[pair_mask],
                "leiden": adata.obs['leiden'].astype(str).values[pair_mask]
            })
            
            ct_counts = pd.crosstab(df_pair['group'], df_pair['leiden'])
    
            normal_dom   = ct_counts.loc["normal"].idxmax()
            disease_dom  = ct_counts.loc["disease"].idxmax()
    
            normal_total  = int(ct_counts.loc["normal"].sum())
            disease_total = int(ct_counts.loc["disease"].sum())
    
            normal_purity  = float(ct_counts.loc["normal",  normal_dom]  / normal_total)
            disease_purity = float(ct_counts.loc["disease", disease_dom] / disease_total)

            normal_prop  = (ct_counts.loc['normal']  / normal_total).to_dict()
            disease_prop = (ct_counts.loc['disease'] / disease_total).to_dict()
    
            results.append({
                'model': model,
                'metric': metric,
                'target_sample_size': target_sample_size,
                'subsampling_feature_label': subsampling_feature_label,
                'subsampling_approach': subsampling_approach,
                'replicate': replicate,
                'leiden_resolution': resolution,
                "cell_type": cell_type,
                "disease_state": dis,
                "normal_total": normal_total,
                "disease_total": disease_total,
                "normal_dom_leiden": normal_dom,
                "disease_dom_leiden": disease_dom,
                "normal_purity": normal_purity,
                "disease_purity": disease_purity,
                "normal_cluster_prop": normal_prop,   
                "disease_cluster_prop": disease_prop, 
            })       

    results_df = pd.DataFrame(results)
    results_df.to_csv(output_path,index=False,compression="gzip")
    print(f'results dataframe saved to path: {output_path}', flush=True)

if __name__ == "__main__":
    global_dysregulation_screen()
