using Distances
using CodecZlib
using Logging
using Base.Threads
using GZip
using Random
using ArgParse
using StatsBase
using Statistics
using Base.Iterators

function open_file_read(f::Function, path; gzip=true)
    stream = gzip ? GzipDecompressorStream(open(path,"r")) : open(path, "r")
    try
        return f(stream)  # Pass the stream to the function
    finally
        close(stream)  # Ensure the stream is closed properly
    end
end

function load_input_array_as_dictionary(path)
    input_dict = Dict{String,Vector{Float32}}()
    open_file_read(path,gzip=true) do handle
        for line in readlines(handle)
            entry = split(line,",")
            id = entry[1]
            vec = parse.(Float32,entry[2:end])
            input_dict[id] = vec
        end
    end
    return input_dict
end

function compute_cosine_distance(vec_i,vec_j)
    return cosine_dist(vec_i,vec_j)
end

function map_distance_function(metric)
    if metric == "cosine"
        distance_function = compute_cosine_distance
    elseif metric == "euclidean"
        distance_function = compute_euclidean_distance
    elseif metric == "manhattan"
        distance_function = compute_manhattan_distance
    else
        throw("Specified metric ($metric) not supported!")
    end
    return distance_function
end

# Helper function
function pairwise_distance_thread(data_dict,pair_list,distance_function)
    results = Vector{Tuple{String,String,Float32}}(undef,length(pair_list))
    for (x,(id_i,id_j)) in enumerate(pair_list)
        results[x] = (id_i,id_j,distance_function(data_dict[id_i],data_dict[id_j]))
    end
    return results
end

function pairwise_distances(data_dict,threads,perc,distance_function)

    ids = collect(keys(data_dict))
    index_map = Dict( ids[i] => i for i in eachindex(ids) )
    n = length(ids)

    indices = [ (ids[i],ids[j]) for i in 1:n-1 for j in i+1:n ]
    L = length(indices)

    # Multithreaded computation of pairwise distances
    partitions = Iterators.partition(indices,ceil(Int,L/threads))
    tasks = [@spawn pairwise_distance_thread(data_dict,p,distance_function) for p in partitions]
    results = fetch.(tasks)

    D = zeros(Float32,n,n)
    for result in results
        for (id_i,id_j,d) in result
            i = index_map[id_i]
            j = index_map[id_j]
            D[i,j] = d
            D[j,i] = d
        end
    end
    return D,index_map,ids
end

function parse_arguments()
    args = ArgParseSettings()
    @add_arg_table args begin
        "--input_path","-i"
            required = true
        "--outpath","-o"
            required = true
    end
    return parse_args(args)
end

function main()
    args = parse_arguments()

    threads = Threads.nthreads()
    data_dict = load_input_array_as_dictionary(args["input_path"])
    distance_function = map_distance_function("cosine")
    D,index_map,ids = pairwise_distances(data_dict,threads,1,distance_function)

    GZip.open(args["outpath"],"w") do handle
        for id in ids
            vec = D[index_map[id],:]
            write(handle,"$(id),$(join(vec,','))\n")
        end
    end

    println("Done!")
end

main()
