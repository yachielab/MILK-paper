using GZip
using Random
using FastaIO
using ArgParse
using StatsBase
using Base.Iterators

function parse_arguments()
    args = ArgParseSettings()
    @add_arg_table args begin
        "--fasta_path","-f"
            required = true
        "--sampled_fasta_path","-s"
            required = true
        "--percentile","-p"
            required = true
            arg_type = Int
        "--sample_size","-n"
            default  = -1
            arg_type = Int
        "--seed","-r"
            default  = 1
            arg_type = Int
        "--output_path","-o"
            required = true
    end
    return parse_args(args)
end

function hamming_distance(seq_i,seq_j)
    L = length(seq_i)
    if L != length(seq_j)
        throw(DimensionMismatch("Sequence lengths unequal! ($L != $(length(seq_j)))"))
    end
    hd = 0
    @inbounds @simd for x in 1:L
        hd += (seq_i[x] != seq_j[x])
    end
    return hd
end

function rejection_sampling(fasta_path,threshold)
    accepted_dict   = Dict{String,String}()
    rejection_index = Dict{String,Vector{String}}()
    FastaReader(fasta_path) do handle
        for (candidate_id,candidate_seq) in handle
            accepted_flag = true
            for (accepted_id,accepted_seq) in accepted_dict
                if hamming_distance(accepted_seq,candidate_seq) <= threshold
                    accepted_flag = false
                    push!(rejection_index[accepted_id],candidate_id)
                    break
                end
            end
            if accepted_flag
                accepted_dict[candidate_id]   = candidate_seq
                rejection_index[candidate_id] = []
            end
        end
    end
    return rejection_index
end

function write_rejection_index_results(rejection_index,path)
    GZip.open(path,"w") do handle
        for representative_id in keys(rejection_index)
            write(handle,"$representative_id\t$(join(rejection_index[representative_id],','))\n")
        end
    end
end

function parse_fasta(path)
    seq_dict = Dict{String,String}()
    FastaReader(path) do handle
        for (id,seq) in handle
            seq_dict[id] = seq
        end
    end
    return seq_dict
end

function determine_rejection_sampling_threshold(seqs,perc)
    n         = length(seqs)
    indices   = Vector{Tuple{UInt16,UInt16}}([ (i,j) for (i,j) in product(1:n,1:n) if i < j ])
    distances = Vector{Float32}(undef,length(indices))
    @inbounds for (x,(i,j)) in enumerate(indices)
        @views distances[x] = hamming_distance(seqs[i],seqs[j])
    end
    return percentile(distances,perc)
end

function main()
    args = parse_arguments()

    seed = args["seed"]
    Random.seed!(seed)
    println("Random seed: $seed")
    flush(stdout)

    sample_dict = parse_fasta(args["sampled_fasta_path"])
    threshold   = determine_rejection_sampling_threshold(collect(values(sample_dict)),args["percentile"])
    println("Threshold: $threshold")
    flush(stdout)

    rejection_index = rejection_sampling(args["fasta_path"],threshold)
    println("Number of accepted samples: $(length(rejection_index))")
    flush(stdout)

    write_rejection_index_results(rejection_index,args["output_path"])
end

main()
