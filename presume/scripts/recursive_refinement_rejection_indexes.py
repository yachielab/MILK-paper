import os
import gzip
import numpy as np
from pyfastx import Fasta
from itertools import combinations
from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-s','--sample_path',type=str,required=True,help="")
    parser.add_argument('-f','--fasta_path',type=str,required=True,help="")
    parser.add_argument('-n','--sample_size',type=int,default=100,help="")
    return parser.parse_args()

def load_rejection_sampling_index(path):
    indexes = {}
    with gzip.open(path,"rt") as handle:
        for line in handle:
            entry = line.strip().split("\t")
            if len(entry) == 1:
                representative_id = entry[0]
                index = []
            else:
                representative_id,index_string = entry
                index = index_string.split(",")
            indexes[representative_id] = index
    return indexes

def hamming_distance(seq_i,seq_j):
    return np.sum([ 1 for nuc_i,nuc_j in zip(seq_i,seq_j) if nuc_i != nuc_j ])

def determine_rejection_sampling_threshold(seqs,percentile):
    distances = []
    for seq_i,seq_j in combinations(seqs,2):
        distances.append(hamming_distance(seq_i,seq_j))
    return np.percentile(distances,percentile)

def rejection_sampling(fasta_dict,threshold):
    accepted_dict = {}
    indexes = {}
    for candidate_id,candidate_seq in fasta_dict.items():
        accepted_flag = True
        for accepted_id,accepted_seq in accepted_dict.items():
            if hamming_distance(accepted_seq,candidate_seq) <= threshold:
                accepted_flag = False
                indexes[accepted_id].append(candidate_id)
                break
        if accepted_flag:
            accepted_dict[candidate_id]   = candidate_seq
            indexes[candidate_id] = []
    return indexes

def recursive_rejection_sampling(indexes,fasta_dict,percentile,sample_size):
    lens = [len(index) for index in indexes.values() ]
    assert np.sum(lens) + len(indexes) == 100000

    if len(indexes) <= sample_size:
        return indexes

    accepted_ids = set(indexes)
    removal_list = [ seq_id for seq_id in fasta_dict if seq_id not in accepted_ids ]
    for seq_id in removal_list:
        del fasta_dict[seq_id]

    threshold = determine_rejection_sampling_threshold(fasta_dict.values(),percentile)

    indexes_super  = rejection_sampling(fasta_dict,threshold)
    indexes_update = {}
    for accepted_id,index_super in indexes_super.items():
        indexes_update[accepted_id] = indexes[accepted_id]
        indexes_update[accepted_id].extend(index_super)
        for subaccepted_id in index_super:
            indexes_update[accepted_id].extend(indexes[subaccepted_id])
    indexes = indexes_update

    return recursive_rejection_sampling(indexes,fasta_dict,percentile,sample_size)

def write_rejection_index(indexes,path):
    with gzip.open(path,"wt") as handle:
        for representative_id,index in indexes.items():
            handle.write(f"{representative_id}\t{','.join(index)}\n")
    return

def recursive_refinement_rejection_indexes():
    args = parse_arguments()

    sampling_info  = os.path.basename(args.sample_path).split(".")
    percentile     = int(sampling_info[1].replace("percentile",""))

    rejection_indexes = load_rejection_sampling_index(args.sample_path)
    fasta_dict        = { seq_id:seq for seq_id,seq in Fasta(args.fasta_path,build_index=False) }
    rejection_indexes = recursive_rejection_sampling(rejection_indexes,fasta_dict,percentile,args.sample_size)

    lens = [len(index) for index in rejection_indexes.values() ]
    assert np.sum(lens) + len(rejection_indexes) == 100000
    assert len(rejection_indexes) <= args.sample_size

    sample_outpath = args.sample_path.replace(".rejection_index.txt.gz",".rejection_index.recursion.txt.gz")
    print(f"Output sample path: {sample_outpath}",flush=True)
    write_rejection_index(rejection_indexes,sample_outpath)

    print("Done!",flush=True)

if __name__ == "__main__":
    recursive_refinement_rejection_indexes()
