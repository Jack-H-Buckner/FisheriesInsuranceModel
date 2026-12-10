#####################################################################
#####################################################################
### Welfare gain (% change in CE consumption) between the arms of a
### solved V2 analysis: insurance vs no insurance, with and without
### relief, relief vs neither, and index designs vs no insurance.
### See value_diffs_V2.jl for the method.
###
### Usage (from anywhere, where results/V2/<analysis>/ holds the solves):
###   julia src/run_value_diffs_V2.jl <analysis> [--lh=RA_short,RA_long]
###         [--T=2500] [--burnin=500] [--seed=123] [--headrooms=0.25,0.5,1,2,3.5]
###
###   --lh         life histories to include (default: every one found)
###   --headrooms  savings - s̄ at which the CE is compared
###
### Only reads the solves. Output: results/V2/value_diffs/<analysis>.csv,
### one row per (life history, q, contrast, headroom).
### Jack H. Buckner, Oregon State University, 2026
#####################################################################
#####################################################################
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using Printf

const USAGE = "usage: julia src/run_value_diffs_V2.jl <analysis> [--lh=A,B --T= --burnin= --seed= --headrooms=a,b,c]"

function parse_value_diff_args(args)
    pos = String[]
    o = Dict{Symbol,Any}(:lh => nothing, :T => 2500, :burnin => 500, :seed => 123,
                         :headrooms => [0.25, 0.5, 1.0, 2.0, 3.5])
    for a in args
        if !startswith(a, "--")
            push!(pos, a); continue
        end
        m = match(r"^--(\w+)=(.*)$", a)
        (m === nothing || !haskey(o, Symbol(m[1]))) && error("unknown option $a\n$USAGE")
        k = Symbol(m[1])
        o[k] = k in (:T, :burnin, :seed) ? parse(Int, m[2]) :
               k == :headrooms ? parse.(Float64, split(m[2], ",")) :
               String.(split(m[2], ","))
    end
    length(pos) == 1 || error(USAGE)
    return pos[1], o
end

const ANALYSIS, OPTS = parse_value_diff_args(ARGS)

# model.jl only for the population model, utility and the parameter files'
# calibration; the value functions are read layout independently
include(joinpath(@__DIR__, "model.jl"))
include(joinpath(@__DIR__, "value_diffs_V2.jl"))
include(joinpath(@__DIR__, "../parameters/V2/disaster_relief.jl")) # pR, for the disaster flag path
const PR = pR

"""
    load_params(lh, analysis, q) -> p

Build `p` as run_scenario.jl did for the solve: the parameter files read the
globals `analysis` and `analysis_args` (the `_q` suffix of the solve folder).
"""
function load_params(lh, analysis, q)
    args = isempty(q) ? String[] : String.(split(q, "_"))
    Core.eval(Main, :(analysis = $analysis; analysis_args = $args))
    Base.include(Main, joinpath(@__DIR__, "..", "parameters", "V2", "$lh.jl"))
    return Main.p
end

fmtv(v::AbstractFloat) = isfinite(v) ? @sprintf("%.6g", v) : "NaN"
fmtv(v) = string(v)

function main()
    root = normpath(joinpath(@__DIR__, ".."))
    pairs = arm_pairs(joinpath(root, "results", "V2", ANALYSIS), ANALYSIS; lhs = OPTS[:lh])
    isempty(pairs) && error("no arm pairs to compare in analysis $ANALYSIS")
    println("analysis $ANALYSIS: $(length(pairs)) contrasts; T = $(OPTS[:T]), burnin = $(OPTS[:burnin]), seed = $(OPTS[:seed])")

    hdr = ["analysis", "lh", "q", "arm", "reference", "headroom", "savings", "CE_arm", "CE_ref",
           "pct_gain", "frac_out_of_grid", "pending_relief_share", "pR", "gamma", "delta", "T", "burnin", "seed"]
    rows = Vector{Vector{Any}}()
    cache = Dict{Tuple{String,String},Any}() # (lh, q) -> (p, states): every contrast of a group sees the same states
    for pr in pairs
        p, states = get!(cache, (pr.lh, pr.q)) do
            p = load_params(pr.lh, ANALYSIS, pr.q)
            st = stationary_stock_states(p; T = OPTS[:T], burnin = OPTS[:burnin], seed = OPTS[:seed], pR = PR)
            @printf("%s q'%s': relief pending in %.1f%% of typical mortality states (pR = %.3f)\n",
                    pr.lh, pr.q, 100 * pending_relief_share(st), PR)
            p, st
        end
        Va = load_value_function(joinpath(pr.arm_dir, "sol.jld2"))
        Vr = load_value_function(joinpath(pr.ref_dir, "sol.jld2"))
        oog = frac_out_of_grid(Va, states)
        oog > 0.05 && @warn "$(round(100oog, digits = 1))% of stationary states lie outside the solve's stock grid ($(pr.lh) q$(pr.q))"
        for r in ce_gain(Va, Vr, p, states; headrooms = OPTS[:headrooms])
            push!(rows, Any[ANALYSIS, pr.lh, pr.q, pr.arm, pr.reference, r.headroom, r.savings,
                            r.CE_arm, r.CE_ref, r.pct_gain, oog, pending_relief_share(states), PR, p.γ, p.δ, OPTS[:T], OPTS[:burnin], OPTS[:seed]])
        end
    end

    out = joinpath(root, "results", "V2", "value_diffs", "$ANALYSIS.csv")
    mkpath(dirname(out))
    open(out, "w") do io
        println(io, join(hdr, ","))
        foreach(r -> println(io, join(fmtv.(r), ",")), rows)
    end

    println(rpad("life history", 18), rpad("q", 12), rpad("contrast", 26),
            join(lpad.(string.(OPTS[:headrooms]), 9)))
    for k in unique([(r[2], r[3], r[4], r[5]) for r in rows])
        gains = [r[10] for r in rows if (r[2], r[3], r[4], r[5]) == k]
        println(rpad(k[1], 18), rpad(k[2], 12), rpad("$(k[3]) - $(k[4])", 26),
                join(lpad.([@sprintf("%.2f%%", g) for g in gains], 9)))
    end
    println("\nwrote $out")
end

main()
