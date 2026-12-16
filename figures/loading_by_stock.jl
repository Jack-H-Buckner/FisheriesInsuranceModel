#####################################################################
### Insurance loading as a function of stock biomass for the three life
### histories (short, intermediate, long), holding Δ log stock = 0 and the
### typical mortality state.
###
### The loading is the price per unit of expected payout,
###     loading = 1 + c_v + c_k(B),
### the same quantity plotted by `plot_loading` (η̄ / El). c_k is the marginal
### capital cost at the competitive equilibrium of the insurer model, so it
### depends on the stock only through the distribution of the next-year index.
### The model is not solved: the loading is a function of the state alone.
###
### Two strike rules (see `strike_rules` below), one figure each:
###   fixed     strike = 0.5 (b_target + b_limit), as in run_scenario.jl
###   variable  strike = ξ x current biomass, ξ = 0.75 (make_strike("variable"))
###   figures/outputs/loading_by_stock.{png,pdf}
###   figures/outputs/loading_by_stock_variable_strike.{png,pdf}
###
### Usage (from the repo root):  julia --project=. figures/loading_by_stock.jl [--from-csv] [rule ...]
###
### Data: each rule's loadings are also written to <name>.csv (columns biomass,
### life_history, strike, loading; '#' lines are provenance). With --from-csv the
### Monte Carlo is skipped and the figure is redrawn from that CSV.
### Env overrides (used by manuscript/make_figures.jl):
###   LOADING_DATA_DIR  where the CSVs go   (default figures/data)
###   FIGURE_OUT_DIR    where figures go    (default figures/outputs)
#####################################################################
using Pkg, Plots, LaTeXStrings
using Plots.Measures: mm

const ROOT = joinpath(@__DIR__, "..")
const FROM_CSV = "--from-csv" in ARGS
rule_args = filter(!=("--from-csv"), ARGS)
const DATA_DIR = get(ENV, "LOADING_DATA_DIR", joinpath(ROOT, "figures", "data"))
const OUT_DIR  = get(ENV, "FIGURE_OUT_DIR", joinpath(ROOT, "figures", "outputs"))
isdefined(Main, :savefig_dpi) || include(joinpath(ROOT, "index_model/analysis/png_dpi.jl"))
analysis = "variable_strike"   # read by the life-history files; sets ξ = 0.75
if !FROM_CSV   # the model is only needed to compute the loadings
    include(joinpath(ROOT, "src/model.jl"))
    include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl"))
end


# Refined grid in stock biomass (unfished biomass b0 = 1). The Monte Carlo draws
# are common across states (seeded), so the curves are smooth in B.
B_grid = range(0.02, 1.2, length = 200)
Δb = 0.0   # Δ log stock
mt = 1.0   # typical mortality state

life_histories = [
    (file = "RA_short",         label = "Short",        color = :firebrick),
    (file = "RA_intermidiate",  label = "Intermediate", color = :goldenrod),
    (file = "RA_long",          label = "Long",         color = :royalblue),
]

# Strike rules: strike(s, p) with s = (log stock, Δ log stock, mortality state).
# (rule is a thunk so make_strike is only called when the model is loaded)
strike_rules = [
    (name = "loading_by_stock", variable = false,
     rule = () -> ((s, p) -> 0.5 * (p.b_target + p.b_limit))),
    (name = "loading_by_stock_variable_strike", variable = true,
     # strike = ξ x current biomass, with ξ = 0.75 (p.ξ, set by the "variable_strike" analysis)
     rule = () -> make_strike("variable")),
]
# Optional: run only the rules whose name contains an argument, e.g.
#   julia --project=. figures/loading_by_stock.jl variable
isempty(rule_args) || filter!(sr -> any(a -> occursin(a, sr.name), rule_args), strike_rules)

# The capital-cost model is estimated by Monte Carlo (Nmc draws of the next-year
# stock). Where almost no draw pays out the normalised payout and the equilibrium
# solve are dominated by a handful of draws (and with zero payouts the code falls
# back to c_k = 0), so the loading is left blank - as `plot_loading` does where the
# expected payout is ~0. min_pay is the smallest share of draws that must pay out.
# Each estimate is also noisy through the tail set: single draws with large payouts
# enter and leave the worst-1% set as B changes, which makes c_k jump. The jumps
# sit at different B for different seeds, so the loading is averaged over `seeds`
# (each with Nmc draws). A grid point is blank unless every seed has enough payouts.
Nmc     = 10_000
seeds   = 1:5
min_pay = 0.005

csv_path(sr) = joinpath(DATA_DIR, "$(sr.name).csv")

# Long format: one row per (life history, biomass). NaN = left blank (too few payouts).
function write_loadings(sr, loadings, strikes)
    mkpath(DATA_DIR)
    open(csv_path(sr), "w") do io
        println(io, "# figures/loading_by_stock.jl, strike rule $(sr.name)")
        println(io, "# Nmc = $Nmc, seeds = $seeds, min_pay = $min_pay, Δ log stock = $Δb, mortality state = $mt")
        println(io, "# c_v = $c_v (loading with no capital cost = 1 + c_v)")
        println(io, "biomass,life_history,strike,loading")
        for lh in life_histories, (i, B) in enumerate(B_grid)
            println(io, string(Float64(B)), ",", lh.file, ",", string(strikes[lh.file][i]), ",",
                    string(loadings[lh.file][i]))
        end
    end
    println("[$(sr.name)] wrote $(csv_path(sr))")
end

function read_loadings(sr)
    isfile(csv_path(sr)) || error("no loading data at $(csv_path(sr)); run without --from-csv first")
    lines = readlines(csv_path(sr))
    cv_line = only(filter(l -> startswith(l, "# c_v = "), lines))
    cv = parse(Float64, split(cv_line)[4])
    rows = [split(l, ",") for l in lines if !startswith(l, "#")][2:end]
    B = Float64[]; loadings = Dict{String,Vector{Float64}}(); strikes = Dict{String,Vector{Float64}}()
    for r in rows
        lh = String(r[2])
        lh == life_histories[1].file && push!(B, parse(Float64, r[1]))
        push!(get!(strikes, lh, Float64[]), parse(Float64, r[3]))
        push!(get!(loadings, lh, Float64[]), parse(Float64, r[4]))
    end
    return B, loadings, strikes, cv
end

function compute_loadings(sr)
    rule = sr.rule()
    loadings = Dict{String,Vector{Float64}}()
    strikes  = Dict{String,Vector{Float64}}()
    for lh in life_histories
        include(joinpath(ROOT, "parameters/V2/$(lh.file).jl"))   # defines p
        l  = fill(NaN, length(B_grid))
        zs = zeros(length(B_grid))
        for (i, B) in enumerate(B_grid)
            s0 = [log(B), Δb, mt]
            zc = rule(s0, p)
            zs[i] = zc
            vals = Float64[]
            for seed in seeds
                _, x = insurer_samples(s0, zc, p, round(Int, n), Q_base, CV; Nmc = Nmc, seed = seed)
                mean(x .> 0) < min_pay && break
                push!(vals, unit_premiums(s0, zc, p, K, round(Int, n), Q_base, CV, α, τ, c_v;
                                          Nmc = Nmc, seed = seed))
            end
            length(vals) == length(seeds) && (l[i] = mean(vals))
        end
        loadings[lh.file] = l
        strikes[lh.file]  = zs
        println("[$(sr.name)] computed loading for $(lh.label)")
    end
    return loadings, strikes
end

function loading_figure(sr, B, loadings, strikes, cv)
    fig = Plots.plot(; xlabel = "Stock biomass (fraction of unfished)",
        ylabel = "Insurance loading",
        legend = :outerbottom, legend_columns = -1, framestyle = :box, xlims = (0, 1.2),
        size = (700, 500), dpi = 300,
        legend_foreground_color = :transparent,
        legendfontsize = 10, tickfontsize = 10, guidefontsize = 12,
        left_margin = 5mm, bottom_margin = 5mm, top_margin = 3mm, right_margin = 3mm)

    # Loading with no capital cost: 1 + c_v
    Plots.hline!(fig, [1 + cv]; color = :grey, linestyle = :dash, label = "")
    if !sr.variable
        # The fixed strike is the same for all life histories (universal b_target, b_limit)
        Plots.vline!(fig, [strikes["RA_short"][1]]; color = :grey, linestyle = :dot, label = "Strike")
    end

    for lh in life_histories
        Plots.plot!(fig, B, loadings[lh.file]; color = lh.color, linewidth = 2,
            label = lh.label)
    end
    return fig
end

mkpath(OUT_DIR)
for sr in strike_rules
    if FROM_CSV
        B, loadings, strikes, cv = read_loadings(sr)
    else
        loadings, strikes = compute_loadings(sr)
        write_loadings(sr, loadings, strikes)
        B, cv = collect(B_grid), c_v
    end
    fig = loading_figure(sr, B, loadings, strikes, cv)
    savefig_dpi(fig, joinpath(OUT_DIR, "$(sr.name).png"); dpi = 300)
    Plots.savefig(fig, joinpath(OUT_DIR, "$(sr.name).pdf"))
    println("[$(sr.name)] wrote $(joinpath(OUT_DIR, sr.name)).{png,pdf}")
end
