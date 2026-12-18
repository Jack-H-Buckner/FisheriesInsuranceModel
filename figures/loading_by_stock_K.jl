#####################################################################
### Insurance loading as a function of stock biomass for the insurer
### fixed participation cost K of the insurer_K sweep (runs/insurer_K.sh):
### half the baseline, the baseline and twice the baseline. Intermediate
### life history, variable strike (ξ = 0.75), Δ log stock = 0 and the typical
### mortality state: the same quantity and style as loading_by_stock.jl
### (main_loading_by_stock), with K in place of the life history.
###
###   loading = 1 + c_v + c_k(B)   (η̄ / El, as plot_loading)
### The model is not solved: the loading is a function of the state alone.
###
### Usage (from the repo root):  julia --project=. figures/loading_by_stock_K.jl [--from-csv]
###   figures/outputs/loading_by_stock_K.{png,pdf}
###
### Data: loading_by_stock_K.csv (columns biomass, K, strike, loading; '#' lines are
### provenance). With --from-csv the Monte Carlo is skipped and the figure is
### redrawn from that CSV.
### Env overrides (used by manuscript/make_figures.jl):
###   LOADING_DATA_DIR  where the CSV goes   (default figures/data)
###   FIGURE_OUT_DIR    where figures go     (default figures/outputs)
#####################################################################
using Pkg, Plots, LaTeXStrings
using Plots.Measures: mm

const ROOT = joinpath(@__DIR__, "..")
const FROM_CSV = "--from-csv" in ARGS
const DATA_DIR = get(ENV, "LOADING_DATA_DIR", joinpath(ROOT, "figures", "data"))
const OUT_DIR  = get(ENV, "FIGURE_OUT_DIR", joinpath(ROOT, "figures", "outputs"))
const NAME = "loading_by_stock_K"
isdefined(Main, :savefig_dpi) || include(joinpath(ROOT, "index_model/analysis/png_dpi.jl"))
analysis = "variable_strike"   # read by the life-history file; sets ξ = 0.75
if !FROM_CSV   # the model is only needed to compute the loadings
    include(joinpath(ROOT, "src/model.jl"))
    include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl")) # K_baseline, n, Q_base, CV, α, τ, c_v
end

# The K values of runs/insurer_K.sh (baseline K = 0.0125, parameters/V2/insurer_capital_model.jl)
const K_LEVELS = [
    (K = 0.00625, label = "K = 0.00625 (half)",       color = :royalblue),
    (K = 0.0125,  label = "K = 0.0125 (baseline)",    color = :goldenrod),
    (K = 0.025,   label = "K = 0.025 (twice)",        color = :firebrick),
]

# Grid and Monte Carlo settings as loading_by_stock.jl (see the notes there on min_pay and seeds)
B_grid  = range(0.02, 1.2, length = 200)
Δb      = 0.0   # Δ log stock
mt      = 1.0   # typical mortality state
Nmc     = 10_000
seeds   = 1:5
min_pay = 0.005

csv_path() = joinpath(DATA_DIR, "$NAME.csv")

function write_loadings(loadings, strikes)
    mkpath(DATA_DIR)
    open(csv_path(), "w") do io
        println(io, "# figures/loading_by_stock_K.jl, intermediate life history, variable strike")
        println(io, "# Nmc = $Nmc, seeds = $seeds, min_pay = $min_pay, Δ log stock = $Δb, mortality state = $mt")
        println(io, "# c_v = $c_v (loading with no capital cost = 1 + c_v)")
        println(io, "biomass,K,strike,loading")
        for k in K_LEVELS, (i, B) in enumerate(B_grid)
            println(io, string(Float64(B)), ",", string(k.K), ",", string(strikes[i]), ",",
                    string(loadings[k.K][i]))
        end
    end
    println("[$NAME] wrote $(csv_path())")
end

function read_loadings()
    isfile(csv_path()) || error("no loading data at $(csv_path()); run without --from-csv first")
    lines = readlines(csv_path())
    cv = parse(Float64, split(only(filter(l -> startswith(l, "# c_v = "), lines)))[4])
    rows = [split(l, ",") for l in lines if !startswith(l, "#")][2:end]
    B = Float64[]; loadings = Dict{Float64,Vector{Float64}}()
    for r in rows
        K = parse(Float64, r[2])
        K == K_LEVELS[1].K && push!(B, parse(Float64, r[1]))
        push!(get!(loadings, K, Float64[]), parse(Float64, r[4]))
    end
    return B, loadings, cv
end

function compute_loadings()
    include(joinpath(ROOT, "parameters/V2/RA_intermidiate.jl"))   # defines p
    rule = make_strike("variable")
    loadings = Dict(k.K => fill(NaN, length(B_grid)) for k in K_LEVELS)
    strikes  = zeros(length(B_grid))
    for (i, B) in enumerate(B_grid)
        s0 = [log(B), Δb, mt]
        zc = rule(s0, p)
        strikes[i] = zc
        # too few payouts in any seed -> blank for every K (the payout draws do not depend on K)
        enough = all(seeds) do seed
            _, x = insurer_samples(s0, zc, p, round(Int, n), Q_base, CV; Nmc = Nmc, seed = seed)
            mean(x .> 0) >= min_pay
        end
        enough || continue
        for k in K_LEVELS
            loadings[k.K][i] = mean(unit_premiums(s0, zc, p, k.K, round(Int, n), Q_base, CV, α, τ, c_v;
                                                  Nmc = Nmc, seed = seed) for seed in seeds)
        end
    end
    println("[$NAME] computed loadings for K = $(join([k.K for k in K_LEVELS], ", "))")
    return loadings, strikes
end

function loading_figure(B, loadings, cv)
    fig = Plots.plot(; xlabel = "Stock biomass (fraction of unfished)",
        ylabel = "Insurance loading",
        legend = :outerbottom, legend_columns = -1, framestyle = :box, xlims = (0, 1.2),
        size = (700, 500), dpi = 300,
        legend_foreground_color = :transparent,
        legendfontsize = 10, tickfontsize = 10, guidefontsize = 12,
        left_margin = 5mm, bottom_margin = 5mm, top_margin = 3mm, right_margin = 3mm)
    Plots.hline!(fig, [1 + cv]; color = :grey, linestyle = :dash, label = "") # no capital cost: 1 + c_v
    for k in K_LEVELS
        Plots.plot!(fig, B, loadings[k.K]; color = k.color, linewidth = 2, label = k.label)
    end
    return fig
end

mkpath(OUT_DIR)
if FROM_CSV
    B, loadings, cv = read_loadings()
else
    loadings, strikes = compute_loadings()
    write_loadings(loadings, strikes)
    B, cv = collect(B_grid), c_v
end
fig = loading_figure(B, loadings, cv)
savefig_dpi(fig, joinpath(OUT_DIR, "$NAME.png"); dpi = 300)
Plots.savefig(fig, joinpath(OUT_DIR, "$NAME.pdf"))
println("[$NAME] wrote $(joinpath(OUT_DIR, NAME)).{png,pdf}")
