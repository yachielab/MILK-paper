import os
import gzip
import scanpy as sc
import numpy as np
import pandas as pd
from argparse import ArgumentParser
from glob import glob

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def leiden_clustering_tissue_general_subset():
    args = parse_arguments()
    
    adata_path = args.adata_path
    output_dir = args.output_dir
    
    for file in glob(adata_path):
        adata = sc.read_h5ad(file)
        adata.obs_names_make_unique()
        label = os.path.basename(file).replace(".h5ad","")
    
        model = str(os.path.basename(file)).split('.')[2].split('_')[1]
        
        tissue_map_df = pd.read_csv('/home/sam/py_projects/MILK/czi_benchmarking/output/ontology_mappings/tissue_mappings.csv.gz')
        cell_type_map_df = pd.read_csv('/home/sam/py_projects/MILK/czi_benchmarking/output/ontology_mappings/cell_type_mappings.csv.gz')
        
        id_to_class_dict = cell_type_map_df.set_index('cell_type_ontology_term_id').to_dict()['cell_class']
        id_to_subclass_dict = cell_type_map_df.set_index('cell_type_ontology_term_id').to_dict()['cell_subclass']
        id_to_system_dict = tissue_map_df.set_index('tissue_ontology_term_id').to_dict()['system']
        id_to_organ_dict = tissue_map_df.set_index('tissue_ontology_term_id').to_dict()['organ']
        
        adata.obs['cell_class']=adata.obs['cell_type_ontology_term_id'].map(id_to_class_dict)
        adata.obs['cell_subclass']=adata.obs['cell_type_ontology_term_id'].map(id_to_subclass_dict)
        adata.obs['system']=adata.obs['tissue_ontology_term_id'].map(id_to_system_dict)
        adata.obs['organ']=adata.obs['tissue_ontology_term_id'].map(id_to_organ_dict)
        
        filtered_adata = adata[adata.obs['cell_class'].notna() & adata.obs['cell_subclass'].notna() & adata.obs['system'].notna() & adata.obs['organ'].notna()].copy()    
        filtered_adata.obsm[f'X_{model}'] = np.nan_to_num(filtered_adata.obsm[f'X_{model}'], nan=0.0)
        tgs = filtered_adata.obs['tissue_general'].unique()
    
        for tg in tgs:
            tg_adata = filtered_adata[filtered_adata.obs['tissue_general']==tg].copy()
            tg_adata.obs_names_make_unique()
            print(tg_adata.shape, flush=True)
            tg_path = os.path.join(output_dir, label+f'.tissue_general_{tg}.h5ad').replace(" ", "_")
            print(tg_path, flush=True)
            tg_adata.write_h5ad(tg_path)

            


if __name__ == "__main__":
    leiden_clustering_tissue_general_subset()