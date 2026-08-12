using GZip
using Random
using ArgParse
using Distances
using StatsBase
using Statistics
using Base.Threads
using Base.Iterators

function load_input_as_dictionary(path)
    input_dict = Dict{String,Vector{Float32}}()
    GZip.open(path,"r") do handle
        # readline(handle)
        for line in readlines(handle)
            entry = split(line,",")
            id = entry[1]
            pcs = parse.(Float32,entry[2:end])
            input_dict[id] = pcs
        end
    end
    return input_dict
end

function load_comparisons_list(path)
    comparisons_list = Vector{Tuple{String,String}}()
    GZip.open(path,"r") do handle
        for line in readlines(handle)
            entry = split(line,"\t")
            id_i = entry[1]
            for id_j in split(entry[2],",")
                if id_i == id_j continue end
                push!(comparisons_list,(id_i,id_j))
            end
        end
    end
    return comparisons_list
end

function compute_cosine_distance(vec_i,vec_j)
    return cosine_dist(vec_i,vec_j)
end

function parse_arguments()
    args = ArgParseSettings()
    @add_arg_table args begin
        "--input-path","-i"
            required = true
        "--subsample-path","-s"
            default  = 1
        "--output-path","-o"
            required = true
    end
    return parse_args(args)
end

function main()
    args = parse_arguments()

    input_dict = load_input_as_dictionary(args["input-path"])
    comparisons_list = load_comparisons_list(args["subsample-path"])

    GZip.open(args["output-path"],"w") do handle
        for (id_i,id_j) in comparisons_list
            d = cosine_dist(input_dict[id_i],input_dict[id_j])
            write(handle,"$id_i,$id_j,$d\n")
        end
    end

    println("Done!")
end

main()