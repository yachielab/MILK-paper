import os
import gzip
import scanpy as sc
import pandas as pd
from argparse import ArgumentParser
from sklearn.metrics import adjusted_rand_score,adjusted_mutual_info_score,homogeneity_score
import numpy as np
import itertools
import sys

import seaborn as sns
import matplotlib.pyplot as plt
from glob import glob

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-a','--adata-path',type=str,required=True,help="")
    parser.add_argument('-r','--resolution',type=int,required=True,help="")
    parser.add_argument('-o','--output-dir',type=str,required=True,help="")
    return parser.parse_args()

def leiden_clustering_screen_tissue_general():
    args = parse_arguments()

    adata_path = args.adata_path
    resolution = 2**(args.resolution-6)
    output_dir = args.output_dir

    model=os.path.basename(adata_path).split('.')[3].split('_')[1]
    metric='euclidean'
    sampling_method = 'cell_type_disease'
    print(f'input adata path: {adata_path}', flush=True)

    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"

    adata = sc.read_h5ad(adata_path)
    adata.obs_names_make_unique()
    print(f'adata shape before processing: {adata.shape}', flush=True)

    label=os.path.basename(adata_path).replace('.h5ad',f'.{metric}.{sampling_method}_ari')
    output_path = os.path.join(output_dir, label+f".leiden_resolution_{args.resolution-6}.csv.gz")
    if os.path.exists(output_path):
        sys.exit("File output path already exists.")
    print(f'output file path: {output_path}', flush=True)

    adata.obs[f'{sampling_method}'] = adata.obs['_'.join(sampling_method.split('_')[:-1])].astype(str)+"|"+adata.obs[sampling_method.split('_')[-1]].astype(str)
    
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

    adata.obs[sampling_method] = adata.obs['_'.join(sampling_method.split('_')[:-1])].astype(str)+"|"+adata.obs[sampling_method.split('_')[-1]].astype(str)

    #adata = adata[adata.obs['cell_class'].notna() & adata.obs['cell_subclass'].notna() & adata.obs['system'].notna() & adata.obs['organ'].notna()]
    #print(f'adata shape after dropping NaN cell_class, cell_subclass, system, organ entries: {adata.shape}', flush=True)

    adata = adata.copy()
    adata.obsm[f'X_{model}'] = np.nan_to_num(adata.obsm[f'X_{model}'], nan=0.0)

    cell_type_map = { val:i for i,val in enumerate(adata.obs["cell_type"].unique()) }
    cell_class_map = { val:i for i,val in enumerate(adata.obs["cell_class"].unique()) }
    cell_subclass_map = { val:i for i,val in enumerate(adata.obs["cell_subclass"].unique()) }
    tissue_map = { val:i for i,val in enumerate(adata.obs["tissue"].unique()) }
    organ_map = { val:i for i,val in enumerate(adata.obs["organ"].unique()) }
    tissue_type_map = { val:i for i,val in enumerate(adata.obs["tissue_type"].unique()) }
    tissue_general_map = { val:i for i,val in enumerate(adata.obs["tissue_general"].unique()) }
    system_map = { val:i for i,val in enumerate(adata.obs["system"].unique()) }
    development_stage_map = { val:i for i,val in enumerate(adata.obs["development_stage"].unique()) }
    disease_map = { val:i for i,val in enumerate(adata.obs["disease"].unique()) }
    dataset_id_map = { val:i for i,val in enumerate(adata.obs["dataset_id"].unique()) }
    donor_id_map = { val:i for i,val in enumerate(adata.obs["donor_id"].unique()) }
    assay_map = { val:i for i,val in enumerate(adata.obs["assay"].unique()) }
    suspension_type_map = { val:i for i,val in enumerate(adata.obs["suspension_type"].unique()) }
    sampling_method_map = { val:i for i,val in enumerate(adata.obs[sampling_method].unique()) }

    results_dict = {
        
        "label":[],
        "leiden_resolution":[],
        "cell_type_ari":[],"cell_type_ami":[],"cell_type_homogeneity":[],
        "cell_class_ari":[],"cell_class_ami":[],"cell_class_homogeneity":[],
        "cell_subclass_ari":[],"cell_subclass_ami":[],"cell_subclass_homogeneity":[],
        "tissue_ari":[],"tissue_ami":[],"tissue_homogeneity":[],
        "organ_ari":[],"organ_ami":[],"organ_homogeneity":[],
        "tissue_type_ari":[],"tissue_type_ami":[],"tissue_type_homogeneity":[],
        "tissue_general_ari":[],"tissue_general_ami":[],"tissue_general_homogeneity":[],
        "system_ari":[],"system_ami":[],"system_homogeneity":[],
        "development_stage_ari":[],"development_stage_ami":[],"development_stage_homogeneity":[],
        "disease_ari":[],"disease_ami":[],"disease_homogeneity":[],
        "dataset_id_ari":[],"dataset_id_ami":[],"dataset_id_homogeneity":[],
        "donor_id_ari":[],"donor_id_ami":[],"donor_id_homogeneity":[],
        "assay_ari":[],"assay_ami":[],"assay_homogeneity":[],
        "suspension_type_ari":[],"suspension_type_ami":[],"suspension_type_homogeneity":[],
        "sampling_method_ari":[],"sampling_method_ami":[],"sampling_method_homogeneity":[],
        "replicate":[]
    }

    sc.pp.neighbors(adata,metric=metric,n_neighbors=50,use_rep=f"X_{model}")
    print("Finished computing nearest neighbors graph.",flush=True)

    for i in range(10):
        print(f"Iteration: {i+1}",flush=True)
        sc.tl.leiden(adata,resolution=resolution,neighbors_key="neighbors",random_state=i)
    
        print(f"  Finished clustering...",flush=True)
        cell_type_labels = []
        cell_class_labels = []
        cell_subclass_labels = []
        tissue_labels = []
        organ_labels = []
        tissue_type_labels = []
        tissue_general_labels = []
        system_labels = []
        development_stage_labels = []
        disease_labels = []
        dataset_id_labels = []
        donor_id_labels = []
        assay_labels = []
        suspension_type_labels = []
        sampling_method_labels = []
        leiden_labels = []
        
        for idx,row in adata.obs.iterrows():
            cell_type_labels.append(cell_type_map[row['cell_type']])
            cell_class_labels.append(cell_class_map[row['cell_class']] if row['cell_class'] in cell_class_map.keys() else np.nan)
            cell_subclass_labels.append(cell_subclass_map[row['cell_subclass']] if row['cell_subclass'] in cell_subclass_map.keys() else np.nan)
            tissue_labels.append(tissue_map[row['tissue']])
            organ_labels.append(organ_map[row['organ']] if row['organ'] in organ_map.keys() else np.nan)
            tissue_type_labels.append(tissue_type_map[row['tissue_type']])
            tissue_general_labels.append(tissue_general_map[row['tissue_general']])
            system_labels.append(system_map[row['system']] if row['system'] in system_map.keys() else np.nan)
            development_stage_labels.append(development_stage_map[row['development_stage']])
            disease_labels.append(disease_map[row['disease']])
            dataset_id_labels.append(dataset_id_map[row['dataset_id']])
            donor_id_labels.append(donor_id_map[row['donor_id']])
            assay_labels.append(assay_map[row['assay']])
            suspension_type_labels.append(suspension_type_map[row['suspension_type']])
            sampling_method_labels.append(sampling_method_map[row[sampling_method]])
            leiden_labels.append(row["leiden"])
    
        results_dict["label"].append(label)
        results_dict["leiden_resolution"].append(resolution)
    
        ########### ari ###########
        cell_type_ari = adjusted_rand_score(cell_type_labels, leiden_labels)
        cell_class_ari = np.nan if np.any(np.isnan(cell_class_labels)) else adjusted_rand_score(cell_class_labels, leiden_labels) 
        cell_subclass_ari = np.nan if np.any(np.isnan(cell_subclass_labels)) else adjusted_rand_score(cell_subclass_labels, leiden_labels)
        tissue_ari = adjusted_rand_score(tissue_labels, leiden_labels)
        organ_ari = np.nan if np.any(np.isnan(organ_labels)) else adjusted_rand_score(organ_labels, leiden_labels)
        tissue_type_ari = adjusted_rand_score(tissue_type_labels, leiden_labels)
        tissue_general_ari = adjusted_rand_score(tissue_general_labels, leiden_labels)
        system_ari = np.nan if np.any(np.isnan(system_labels)) else adjusted_rand_score(system_labels, leiden_labels)
        development_stage_ari = adjusted_rand_score(development_stage_labels, leiden_labels)
        disease_ari = adjusted_rand_score(disease_labels, leiden_labels)
        dataset_id_ari = adjusted_rand_score(dataset_id_labels,leiden_labels)
        donor_id_ari = adjusted_rand_score(donor_id_labels,leiden_labels)
        assay_ari = adjusted_rand_score(assay_labels,leiden_labels)
        suspension_type_ari = adjusted_rand_score(suspension_type_labels,leiden_labels)
        sampling_method_ari = adjusted_rand_score(sampling_method_labels,leiden_labels)
    
        print(f"Cell type ARI: {cell_type_ari}", flush=True)
        print(f"Cell class ARI: {cell_class_ari}", flush=True)
        print(f"Cell subclass ARI: {cell_subclass_ari}", flush=True)
        print(f"Tissue ARI: {tissue_ari}", flush=True)
        print(f"Organ ARI: {organ_ari}", flush=True)
        print(f"Tissue type ARI: {tissue_type_ari}", flush=True)
        print(f"Tissue general type ARI: {tissue_general_ari}", flush=True)
        print(f"System ARI: {system_ari}", flush=True)
        print(f"Development stage ARI: {development_stage_ari}", flush=True)
        print(f"Disease ARI: {disease_ari}", flush=True)
        print(f"Dataset ID ARI: {dataset_id_ari}",flush=True)
        print(f"Assay ARI: {assay_ari}",flush=True)
        print(f"Suspension type ARI: {suspension_type_ari}", flush=True)
        print(f"Sampling Method ARI: {sampling_method_ari}", flush=True)
    
        results_dict['cell_type_ari'].append(cell_type_ari)
        results_dict['cell_class_ari'].append(cell_class_ari)
        results_dict['cell_subclass_ari'].append(cell_subclass_ari)
        results_dict["tissue_ari"].append(tissue_ari)
        results_dict["organ_ari"].append(organ_ari)
        results_dict["tissue_type_ari"].append(tissue_type_ari)
        results_dict["tissue_general_ari"].append(tissue_general_ari)
        results_dict["system_ari"].append(system_ari)
        results_dict["development_stage_ari"].append(development_stage_ari)
        results_dict["disease_ari"].append(disease_ari)
        results_dict["dataset_id_ari"].append(dataset_id_ari)
        results_dict["donor_id_ari"].append(donor_id_ari)
        results_dict["assay_ari"].append(assay_ari)
        results_dict["suspension_type_ari"].append(suspension_type_ari)
        results_dict["sampling_method_ari"].append(sampling_method_ari)
    
        ########### ami ###########
        cell_type_ami = adjusted_mutual_info_score(cell_type_labels, leiden_labels)
        cell_class_ami = np.nan if np.any(np.isnan(cell_class_labels)) else adjusted_mutual_info_score(cell_class_labels, leiden_labels)
        cell_subclass_ami = np.nan if np.any(np.isnan(cell_subclass_labels)) else adjusted_mutual_info_score(cell_subclass_labels, leiden_labels)
        tissue_ami = adjusted_mutual_info_score(tissue_labels, leiden_labels)
        organ_ami = np.nan if np.any(np.isnan(organ_labels)) else adjusted_mutual_info_score(organ_labels, leiden_labels)
        tissue_type_ami = adjusted_mutual_info_score(tissue_type_labels, leiden_labels)
        tissue_general_ami = adjusted_mutual_info_score(tissue_general_labels, leiden_labels)
        system_ami = np.nan if np.any(np.isnan(system_labels)) else adjusted_mutual_info_score(system_labels, leiden_labels)
        development_stage_ami = adjusted_mutual_info_score(development_stage_labels, leiden_labels)
        disease_ami = adjusted_mutual_info_score(disease_labels, leiden_labels)
        dataset_id_ami = adjusted_mutual_info_score(dataset_id_labels,leiden_labels)
        donor_id_ami = adjusted_mutual_info_score(donor_id_labels,leiden_labels)
        assay_ami = adjusted_mutual_info_score(assay_labels,leiden_labels)
        suspension_type_ami = adjusted_mutual_info_score(suspension_type_labels,leiden_labels)
        sampling_method_ami = adjusted_mutual_info_score(sampling_method_labels,leiden_labels)
    
        print(f"Cell type AMI: {cell_type_ami}", flush=True)
        print(f"Cell class AMI: {cell_class_ami}", flush=True)
        print(f"Cell subclass AMI: {cell_subclass_ami}", flush=True)
        print(f"Tissue AMI: {tissue_ami}", flush=True)
        print(f"Organ AMI: {organ_ami}", flush=True)
        print(f"Tissue type AMI: {tissue_type_ami}", flush=True)
        print(f"Tissue general type AMI: {tissue_general_ami}", flush=True)
        print(f"System AMI: {system_ami}", flush=True)
        print(f"Development stage AMI: {development_stage_ami}", flush=True)
        print(f"Disease AMI: {disease_ami}", flush=True)
        print(f"Dataset ID AMI: {dataset_id_ami}",flush=True)
        print(f"Assay AMI: {assay_ami}",flush=True)
        print(f"Suspension type AMI: {suspension_type_ami}", flush=True)
        print(f"Sampling Method AMI: {sampling_method_ami}", flush=True)
    
        results_dict['cell_type_ami'].append(cell_type_ami)
        results_dict['cell_class_ami'].append(cell_class_ami)
        results_dict['cell_subclass_ami'].append(cell_subclass_ami)
        results_dict["tissue_ami"].append(tissue_ami)
        results_dict["organ_ami"].append(organ_ami)
        results_dict["tissue_type_ami"].append(tissue_type_ami)
        results_dict["tissue_general_ami"].append(tissue_general_ami)
        results_dict["system_ami"].append(system_ami)
        results_dict["development_stage_ami"].append(development_stage_ami)
        results_dict["disease_ami"].append(disease_ami)
        results_dict["dataset_id_ami"].append(dataset_id_ami)
        results_dict["donor_id_ami"].append(donor_id_ami)
        results_dict["assay_ami"].append(assay_ami)
        results_dict["suspension_type_ami"].append(suspension_type_ami)
        results_dict["sampling_method_ami"].append(sampling_method_ami)
    
        ########### homogeneity ###########
        cell_type_homogeneity = homogeneity_score(cell_type_labels, leiden_labels)
        cell_class_homogeneity = np.nan if np.any(np.isnan(cell_class_labels)) else homogeneity_score(cell_class_labels, leiden_labels)
        cell_subclass_homogeneity = np.nan if np.any(np.isnan(cell_subclass_labels)) else homogeneity_score(cell_subclass_labels, leiden_labels)
        tissue_homogeneity = homogeneity_score(tissue_labels, leiden_labels)
        organ_homogeneity = np.nan if np.any(np.isnan(organ_labels)) else homogeneity_score(organ_labels, leiden_labels)
        tissue_type_homogeneity = homogeneity_score(tissue_type_labels, leiden_labels)
        tissue_general_homogeneity = homogeneity_score(tissue_general_labels, leiden_labels)
        system_homogeneity = np.nan if np.any(np.isnan(system_labels)) else homogeneity_score(system_labels, leiden_labels)
        development_stage_homogeneity = homogeneity_score(development_stage_labels, leiden_labels)
        disease_homogeneity = homogeneity_score(disease_labels, leiden_labels)
        dataset_id_homogeneity = homogeneity_score(dataset_id_labels,leiden_labels)
        donor_id_homogeneity = homogeneity_score(donor_id_labels,leiden_labels)
        assay_homogeneity = homogeneity_score(assay_labels,leiden_labels)
        suspension_type_homogeneity = homogeneity_score(suspension_type_labels,leiden_labels)
        sampling_method_homogeneity = homogeneity_score(sampling_method_labels,leiden_labels)
    
        print(f"Cell type homogeneity: {cell_type_homogeneity}", flush=True)
        print(f"Cell class homogeneity: {cell_class_homogeneity}", flush=True)
        print(f"Cell subclass homogeneity: {cell_subclass_homogeneity}", flush=True)
        print(f"Tissue homogeneity: {tissue_homogeneity}", flush=True)
        print(f"Organ homogeneity: {organ_homogeneity}", flush=True)
        print(f"Tissue type homogeneity: {tissue_type_homogeneity}", flush=True)
        print(f"Tissue general type homogeneity: {tissue_general_homogeneity}", flush=True)
        print(f"System homogeneity: {system_homogeneity}", flush=True)
        print(f"Development stage homogeneity: {development_stage_homogeneity}", flush=True)
        print(f"Disease homogeneity: {disease_homogeneity}", flush=True)
        print(f"Dataset ID homogeneity: {dataset_id_homogeneity}",flush=True)
        print(f"Assay homogeneity: {assay_homogeneity}",flush=True)
        print(f"Suspension type homogeneity: {suspension_type_homogeneity}", flush=True)
        print(f"Sampling Method homogeneity: {sampling_method_homogeneity}", flush=True)
    
        results_dict['cell_type_homogeneity'].append(cell_type_homogeneity)
        results_dict['cell_class_homogeneity'].append(cell_class_homogeneity)
        results_dict['cell_subclass_homogeneity'].append(cell_subclass_homogeneity)
        results_dict["tissue_homogeneity"].append(tissue_homogeneity)
        results_dict["organ_homogeneity"].append(organ_homogeneity)
        results_dict["tissue_type_homogeneity"].append(tissue_type_homogeneity)
        results_dict["tissue_general_homogeneity"].append(tissue_general_homogeneity)
        results_dict["system_homogeneity"].append(system_homogeneity)
        results_dict["development_stage_homogeneity"].append(development_stage_homogeneity)
        results_dict["disease_homogeneity"].append(disease_homogeneity)
        results_dict["dataset_id_homogeneity"].append(dataset_id_homogeneity)
        results_dict["donor_id_homogeneity"].append(donor_id_homogeneity)
        results_dict["assay_homogeneity"].append(assay_homogeneity)
        results_dict["suspension_type_homogeneity"].append(suspension_type_homogeneity)
        results_dict["sampling_method_homogeneity"].append(sampling_method_homogeneity)
    
        results_dict["replicate"].append(i)
    
    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(output_path,compression="gzip",index=False)

    print(f"Done {label}, iteration {i+1}!", flush=True)
    


if __name__ == "__main__":
    leiden_clustering_screen_tissue_general()
