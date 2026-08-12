import wot
import pandas as pd

from argparse import ArgumentParser

def parse_arguments():
    parser = ArgumentParser(description="")
    parser.add_argument('-t','--tmaps-dir',type=str,required=True,help="")
    parser.add_argument('-p','--pairs-path',type=str,required=True,help="")
    parser.add_argument('-s','--stage',type=int,required=True,help="")
    parser.add_argument('-o','--output-path',type=str,required=True,help="")
    return parser.parse_args()

def wot_as_a_predictor_of_development_stage_analysis():
    args = parse_arguments()

    tmap_model = wot.tmap.TransportMapModel.from_directory(args.tmaps_dir)

    pairs_df = pd.read_csv(args.pairs_path)
    pairs_dict = {}
    for row in pairs_df.itertuples(index=False):
        if row.development_stage_i > row.development_stage_j:
            pairs_dict[(row.cell_j,row.cell_i)] = (row.development_stage_j,row.development_stage_i)
        elif row.development_stage_i < row.development_stage_j:
            pairs_dict[(row.cell_i,row.cell_j)] = (row.development_stage_i,row.development_stage_j)
        else:
            pass

    results_dict = {
        "cell_i":[],
        "development_stage_i":[],
        "cell_j":[],
        "development_stage_j":[],
        "stage_diff":[],
        "transport_value":[]
    }

    print(args.stage,flush=True)
    for stage_j in range(args.stage+1,28):
        print(" ",stage_j,flush=True)
        tmap = tmap_model.get_coupling(args.stage,stage_j)
        cells_i = set(tmap.obs_names)
        cells_j = set(tmap.var_names)
        id_map_i = {id_i:i for i,id_i in enumerate(tmap.obs_names)}
        id_map_j = {id_j:j for j,id_j in enumerate(tmap.var_names)}
        for cell_i,cell_j in pairs_dict:
            if cell_i in cells_i and cell_j in cells_j:
                results_dict["cell_i"].append(cell_i)
                results_dict["development_stage_i"].append(args.stage)
                results_dict["cell_j"].append(cell_j)
                results_dict["development_stage_j"].append(stage_j)
                results_dict["stage_diff"].append(stage_j-args.stage)
                results_dict["transport_value"].append(tmap.X[id_map_i[cell_i],id_map_j[cell_j]])

    results_df = pd.DataFrame(results_dict)
    results_df.to_csv(args.output_path,compression="gzip",index=False)

    print("Done!",flush=True)

if __name__ == "__main__":
    wot_as_a_predictor_of_development_stage_analysis()
