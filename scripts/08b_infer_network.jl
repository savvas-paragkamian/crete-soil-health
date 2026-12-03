# 08b_infer_network.jl
#
# Purpose: the co-occurrence network of the taxa, inferred with FlashWeave
#          from the table scripts/08a_prepare_network.R wrote. An edge joins
#          two taxa whose abundances stay associated when the other taxa
#          are accounted for (conditional independence tests), which removes
#          most indirect associations. FlashWeave normalises the raw reads
#          itself: a centred log-ratio on the non-zero values, zeros as absences.
# Inputs:  results/tables/08a_network_abundance.tsv    samples in rows, sample_id first
#          results/tables/08a_flashweave_options.tsv   option, value (config.yml, networks block)
# Outputs: results/objects/08b_network.edgelist   source, target, weight, after two comment lines
#          results/objects/08b_network.gml        the same network for Gephi or igraph
#          results/tables/08b_network_versions.tsv   Julia, FlashWeave, workers, options, minutes
#
# The packages are those of the project in julia/ (FlashWeave 0.19.2),
# installed once with: julia --project=julia -e 'using Pkg; Pkg.instantiate()'
# The workers are Julia processes, one per core beyond the first.
#
# Run it from the repository root (scripts/run_scripts.sbatch does):
#   julia --project=julia -p 7 scripts/08b_infer_network.jl > results/logs/08b_infer_network.log 2>&1

using Distributed
using Pkg
@everywhere using FlashWeave

# 1. The options, "option<TAB>value" under a header line ----
options = Dict{String,String}()
for line in Iterators.drop(eachline("results/tables/08a_flashweave_options.tsv"), 1)
    key, value = split(line, '\t')
    options[key] = value
end
flag(key) = parse(Bool, options[key])

# 2. Infer the network ----
started = time()
network = learn_network("results/tables/08a_network_abundance.tsv";
                        sensitive=flag("sensitive"), heterogeneous=flag("heterogeneous"), normalize=flag("normalize"),
                        max_k=parse(Int, options["max_k"]), alpha=parse(Float64, options["alpha"]), FDR=flag("FDR"),
                        n_obs_min=parse(Int, options["n_obs_min"]), verbose=true)
minutes = round((time() - started) / 60, digits=1)

# 3. Save it ----
# Each file gets its name only when it is complete.
for extension in ("edgelist", "gml")
    part_file = "results/objects/08b_network.part." * extension
    save_network(part_file, network)
    mv(part_file, "results/objects/08b_network." * extension; force=true)
end

# 4. Record what ran ----
open("results/tables/08b_network_versions.tsv", "w") do io
    println(io, "item\tvalue")
    println(io, "julia\t", VERSION)
    println(io, "FlashWeave\t", only(p.version for p in values(Pkg.dependencies()) if p.name == "FlashWeave"))
    println(io, "workers\t", nworkers())
    for key in sort(collect(keys(options)))
        println(io, key, "\t", options[key])
    end
    println(io, "minutes\t", minutes)
end
println("network saved after ", minutes, " min")
