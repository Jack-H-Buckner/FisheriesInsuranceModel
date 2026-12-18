#####################################################################
### Three panel comparison of solved scenarios (script version of
### notebooks/simulations.ipynb).
###
### Each panel is one solved scenario: a life history + an analysis in
### parameters/V2/analyses/ + its analysis arguments, read from the solution
### src/run_scenario.jl wrote (with or without disaster relief, see `relief` below).
###
### Figure 1 (<name>_simulation.png): a simulation under the optimal
###   policy. Rows: biomass, income, spending; one column per panel.
###   Each row has the same y axis in all three columns; legends on the right.
###   <name>_simulation_savings.png is the same figure with a fourth row: the
###   savings held by the insured fisher, with the borrowing limit s̄.
### Figure 2 (<name>_heatmap.png): an optimal action over the stock x
###   savings grid, with the simulated trajectory on top. One colour scale
###   for all three panels, colour bar on the right.
### Composite (<composite name>_heatmap.png): the heatmap rows of several
###   figure sets stacked top to bottom, one colour bar per row (COMPOSITE_SETS).
###
### Usage (from anywhere):  julia figures/scenario_comparison.jl [--from-csv] [--simulation-only] [set name ...]  (see FIGURE_SETS)
###   --simulation-only skips the heatmap grid (most of the run time): simulation figures only
###   disaster relief sets run in their own call, e.g.
###   julia figures/scenario_comparison.jl life_history_composite_rel
### Output: figures/outputs/<name>_{simulation,simulation_savings,heatmap}.{pdf,png} (PNG at 600 dpi)
###
### Panel data: every computed panel is also written to figures/data/ as
###   <panel>_actions.csv     optimal actions on the heatmap grid (one row per grid point)
###   <panel>_trajectory.csv  the simulated trajectory (one row per year)
### where <panel> = <life_history>_<analysis>[_<args>]_<ins|noins>[_rel]. With --from-csv the
### figures are redrawn from these files: no sol.jld2 is read and no actions are recomputed,
### so only plotting settings can change. Grid and simulation settings (HEATMAP_NS/NB/SMAX/BMAX,
### INITIAL_*, N_YEARS, SEED, NKAPPA, NETA) need a run without --from-csv to take effect.
#####################################################################

#####################################################################
###  SETTINGS: edit this block
#####################################################################

# Figure sets: each makes <name>_simulation.png and <name>_heatmap.png from three panels.
# Run all of them, or only some by name:
#   julia figures/scenario_comparison.jl                     # every set
#   julia figures/scenario_comparison.jl life_history_RA     # one set
#
# One entry per panel (left to right).
#   title         -> panel title
#   life_history  -> file in parameters/V2/ (RA_short, RA_intermidiate, RA_long)
#   analysis      -> file in parameters/V2/analyses/
#   analysis_args -> the extra arguments the scenario was run with (strings), [] if none
#   insurance     -> true for the "_ins" solution, false for "_noins"
#   relief        -> true for the "_rel" solution (disaster relief), false for "_norel"
#   sol           -> path to sol.jld2, or nothing to use the path run_scenario.jl writes:
#                    results/V2/<analysis>/<life_history>_<ins|noins>_<rel|norel>[_q<args>]/sol.jld2
#
# Relief and no relief sets need different model files (model_with_relief.jl vs model.jl),
# which cannot both be loaded in one Julia session: run them in separate calls.
# With no arguments, every set without relief is run.
panel(title, life_history, analysis, args = String[]; insurance = true, relief = false, sol = nothing) =
    (; title, life_history, analysis, analysis_args = args, insurance, relief, sol)

const FIGURE_SETS = [
    (name = "borrowing_rate_RA", panels = [
        panel("kb = 0.04", "RA_intermidiate", "borrowing_rate_RA", ["0.04"]),
        panel("kb = 0.08", "RA_intermidiate", "borrowing_rate_RA", ["0.08"]),
        panel("kb = 0.1",  "RA_intermidiate", "borrowing_rate_RA", ["0.1"]),
    ]),
    (name = "life_history_RA", panels = [
        panel("Short", "RA_short",        "variable_strike"),
        panel("Intermediate", "RA_intermidiate", "variable_strike"),
        panel("Long",  "RA_long",         "variable_strike"),
    ]),
    (name = "life_history_no_RA", panels = [
        panel("Short", "RA_short",        "variable_strike_no_RA"),
        panel("Intermediate", "RA_intermidiate", "variable_strike_no_RA"),
        panel("Long",  "RA_long",         "variable_strike_no_RA"),
    ]),
    # the same with disaster relief (insurance and relief together, the "_ins_rel" solves)
    (name = "life_history_RA_rel", panels = [
        panel("Short", "RA_short",        "variable_strike"; relief = true),
        panel("Intermediate", "RA_intermidiate", "variable_strike"; relief = true),
        panel("Long",  "RA_long",         "variable_strike"; relief = true),
    ]),
    (name = "life_history_no_RA_rel", panels = [
        panel("Short", "RA_short",        "variable_strike_no_RA"; relief = true),
        panel("Intermediate", "RA_intermidiate", "variable_strike_no_RA"; relief = true),
        panel("Long",  "RA_long",         "variable_strike_no_RA"; relief = true),
    ]),
    # no risk aversion (linear utility): risk aversion only through bankruptcy.
    # Solves from runs/borrowing_rate.sh, runs/limit_ref.sh and runs/mortality_prob.sh.
    (name = "borrowing_rate_no_RA", panels = [
        panel("kb = 0.04", "RA_intermidiate", "borrowing_rate_no_RA", ["0.04"]),
        panel("kb = 0.08", "RA_intermidiate", "borrowing_rate_no_RA", ["0.08"]),
        panel("kb = 0.1",  "RA_intermidiate", "borrowing_rate_no_RA", ["0.1"]),
    ]),
    (name = "limit_ref_no_RA", panels = [
        panel("b_limit = 0.05", "RA_intermidiate", "limit_ref_no_RA", ["0.05"]),
        panel("b_limit = 0.1",  "RA_intermidiate", "limit_ref_no_RA", ["0.1"]),
        panel("b_limit = 0.2",  "RA_intermidiate", "limit_ref_no_RA", ["0.2"]),
    ]),
    (name = "mortality_prob_no_RA", panels = [
        panel("q = 0.01", "RA_intermidiate", "mortality_prob_no_RA", ["0.01"]),
        panel("q = 0.05", "RA_intermidiate", "mortality_prob_no_RA", ["0.05"]),
        panel("q = 0.1",  "RA_intermidiate", "mortality_prob_no_RA", ["0.1"]),
    ]),
]

# Composite heatmaps: stack the heatmap rows of several figure sets above one another
# (<name>_heatmap.png). Each row keeps its own colour scale and colour bar.
#   rows -> (row label, figure set name), top to bottom
#   julia figures/scenario_comparison.jl life_history_composite   # computes both sets' panels
const COMPOSITE_SETS = [
    (name = "life_history_composite", rows = [
        ("Risk averse",  "life_history_RA"),
        ("Risk neutral", "life_history_no_RA"),
    ]),
    # borrowing rate kb in the columns instead of life history (intermediate life history)
    (name = "borrowing_rate_composite", rows = [
        ("Risk averse",  "borrowing_rate_RA"),
        ("Risk neutral", "borrowing_rate_no_RA"),
    ]),
    (name = "life_history_composite_rel", rows = [
        ("Risk averse",  "life_history_RA_rel"),
        ("Risk neutral", "life_history_no_RA_rel"),
    ]),
    # with and without relief in one figure: --from-csv only (the panels come from the
    # two composites above, which have to be computed in separate calls)
    (name = "life_history_composite_all", rows = [
        ("Risk averse",           "life_history_RA"),
        ("Risk neutral",          "life_history_no_RA"),
        ("Risk averse, relief",   "life_history_RA_rel"),
        ("Risk neutral, relief",  "life_history_no_RA_rel"),
    ]),
]

# Grids. The state grids (NS, NB, NΔB) and NQUAD must match the run that produced
# the solutions (runs/*.sh use 20, 15, 10, 10). The action grids (NKAPPA, NETA) can differ.
const NKAPPA = "20"
const NETA   = "12"
const NS     = "20"
const NB     = "15"
const NΔB    = "10"
const NQUAD  = "10"

# Simulation (the same seed in every panel, so all three see the same shocks)
const INITIAL_SAVINGS = 0.5     # savings - s̄
const INITIAL_STOCK   = nothing # biomass; nothing -> each panel's p.b_target
const INITIAL_ΔLOGB   = -0.05   # change in log stock
const N_YEARS         = 150
const SEED            = 1234

# Heatmap
const HEATMAP_FIELD  = :w          # :κ consumption, :η premiums, :ϕ coverage, :w claims after a high mortality event
const HEATMAP_LABEL  = "Coverage"  # colour bar title
const HEATMAP_NS     = 30          # grid points along the savings axis
const HEATMAP_NB     = 30          # grid points along the biomass axis
const HEATMAP_SMAX   = 7.0         # largest savings - s̄ on the grid
const HEATMAP_BMAX   = 1.0         # largest biomass on the grid
const HEATMAP_YMAX   = 5.0         # top of the savings axis
const TRAJ_COLOR     = :red        # simulated trajectory drawn over the heatmap

#####################################################################
###  Code
#####################################################################
#####################################################################
###  Select the figure sets (before loading a model: relief needs its own)
#####################################################################
const FROM_CSV = "--from-csv" in ARGS
# --simulation-only: skip the heatmap action grid (900 optimal action solves per panel,
# most of a panel's run time); only the trajectory CSV is read or written, and only the
# simulation figures are drawn (no heatmaps, no composites)
const SIM_ONLY = "--simulation-only" in ARGS
set_args = filter(a -> !(a in ("--from-csv", "--simulation-only")), ARGS)
set_by_name = Dict(s.name => s for s in FIGURE_SETS)
all_names = [[s.name for s in FIGURE_SETS]; [s.name for s in COMPOSITE_SETS]]
unknown = setdiff(set_args, all_names)
isempty(unknown) || error("unknown figure set(s) $(unknown); choose from $(all_names)")
for s in COMPOSITE_SETS, (_, name) in s.rows
    haskey(set_by_name, name) || error("composite $(s.name): no figure set named $name")
end
is_relief_set(name) = any(c -> c.relief, set_by_name[name].panels)
is_relief_composite(s) = any(is_relief_set(name) for (_, name) in s.rows)
# no arguments: every set without relief (relief sets need a separate call, see SETTINGS)
selected = isempty(set_args) ? filter(s -> !is_relief_set(s.name), FIGURE_SETS) :
                               filter(s -> s.name in set_args, FIGURE_SETS)
selected_composites = isempty(set_args) ? filter(!is_relief_composite, COMPOSITE_SETS) :
                                          filter(s -> s.name in set_args, COMPOSITE_SETS)
SIM_ONLY && !isempty(selected_composites) &&
    error("--simulation-only skips the heatmap grid, so composites ($(join([s.name for s in selected_composites], ", "))) cannot be drawn")
# every figure set whose panels are needed (for its own figures or for a composite)
needed = unique([[s.name for s in selected]; [name for s in selected_composites for (_, name) in s.rows]])
relief_needed = unique(is_relief_set.(needed))
# Mixing is fine when redrawing from CSV: no model is used then.
length(relief_needed) > 1 && !FROM_CSV && error("sets with and without disaster relief need different model files: " *
    "run them in separate calls, or redraw from saved panel data with --from-csv " *
    "(with relief: $(filter(is_relief_set, needed)))")
const WITH_RELIEF = relief_needed == [true]

using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
using JLD2, ComponentArrays, Plots
using ValueFunctionIterations
const ROOT = joinpath(@__DIR__, "..")
# analysis.jl loads model.jl unless a model is already loaded; relief needs model_with_relief.jl first
WITH_RELIEF && include(joinpath(ROOT, "src/model_with_relief.jl"))
include(joinpath(ROOT, "src/analysis.jl"))  # model.jl, plotting.jl, rebuild_model, simulate_, optimal_actions
include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl")) # insurer_pars

with_params(p, nt) = ComponentArray(merge(NamedTuple(p), nt))

solution_path(c) = c.sol !== nothing ? c.sol : joinpath(ROOT, "results", "V2", c.analysis,
    "$(c.life_history)_$(c.insurance ? "ins" : "noins")_$(c.relief ? "rel" : "norel")" *
    (isempty(c.analysis_args) ? "" : "_q" * join(c.analysis_args, "_")), "sol.jld2")

# Build the parameters exactly as run_scenario.jl does: the life history file includes
# universal_params.jl and then analyses/<analysis>.jl, which reads `analysis_args`;
# with relief, pR from disaster_relief.jl is added to p.
function load_parameters(c)
    global analysis = c.analysis
    global analysis_args = c.analysis_args
    include(joinpath(ROOT, "parameters/V2/$(c.life_history).jl")) # defines p and strike_type in Main
    # rebuild insurer_pars for this panel: an analysis may override K (K_insurer, universal_params.jl);
    # rebuild_model reads the global insurer_pars
    include(joinpath(ROOT, "parameters/V2/insurer_capital_model.jl"))
    p = with_params(Main.p, insurer_pars)
    if c.relief
        include(joinpath(ROOT, "parameters/V2/disaster_relief.jl")) # defines pR in Main
        p = with_params(p, (pR = Main.pR,))
    end
    return p, Main.strike_type
end

# Optimal actions over a (savings - s̄) x biomass grid, solvent with low mortality and Δ log stock = 0
# (and, with relief, no disaster declared, i.e. no relief pending)
function actions_on_grid(p, prob, F_at, index_, strike; Ns = HEATMAP_NS, Nb = HEATMAP_NB,
                         smin = 0.025, smax = HEATMAP_SMAX, bmin = 0.025, bmax = HEATMAP_BMAX)
    disc = encode_state(0, 0, 0); Δb = 0.0
    s_grid = range(smin, smax, length = Ns)
    b_grid = range(bmin, bmax, length = Nb)
    A = Dict(k => zeros(Ns, Nb) for k in (:κ, :η, :ϕ, :w))
    for (i, s) in enumerate(s_grid), (j, b) in enumerate(b_grid)
        A[:κ][i,j], A[:η][i,j], A[:ϕ][i,j], A[:w][i,j] =
            optimal_actions([disc, log(s), log(b), Δb], p, prob, F_at, index_, strike)
    end
    return s_grid, b_grid, A
end

function run_panel(c)
    path = solution_path(c)
    isfile(path) || error("no solution at $path")
    println("== $(c.title): $(c.life_history), $(c.analysis) $(join(c.analysis_args, " ")), " *
            "insurance = $(c.insurance), relief = $(c.relief)\n   $path")
    p, strike_type = load_parameters(c)
    prob, F_at, strike, Xmc, index_ = rebuild_model(c.life_history, p, NKAPPA, NETA, NS, NB, NΔB, NQUAD;
                                                    insurance = c.insurance, strike_type = strike_type,
                                                    with_relief = c.relief)
    prob.V = load(path)["Vfun"]

    b0 = INITIAL_STOCK === nothing ? p.b_target : INITIAL_STOCK
    s0 = [encode_state(0, 0, 0), log(INITIAL_SAVINGS), log(b0), INITIAL_ΔLOGB]
    # rt: relief paid each year (0 without relief)
    st, bt, ϕt, wt, yt, κt, ηt, Mt, ξt, rt = simulate_(s0, p, prob, F_at, index_, strike; N = N_YEARS, seed = SEED)

    if SIM_ONLY
        s_grid, b_grid, A = nothing, nothing, nothing
    else
        println("   actions on the $(HEATMAP_NS) (savings) x $(HEATMAP_NB) (biomass) grid")
        s_grid, b_grid, A = actions_on_grid(p, prob, F_at, index_, strike)
    end
    r = (; c.title, c.relief, p, st, bt, wt, yt, κt, ηt, Mt, rt, s_grid, b_grid, A)
    save_panel_data(c, r)
    return r
end

#####################################################################
###  Panel data in figures/data/ (plain CSV, no package needed)
#####################################################################
# PANEL_DATA_DIR overrides the location (manuscript/make_figures.jl points it at manuscript/data/panels)
const DATA_DIR = get(ENV, "PANEL_DATA_DIR", joinpath(ROOT, "figures", "data"))

panel_stem(c) = "$(c.life_history)_$(c.analysis)" *
    (isempty(c.analysis_args) ? "" : "_" * join(c.analysis_args, "_")) *
    "_$(c.insurance ? "ins" : "noins")" * (c.relief ? "_rel" : "")
actions_csv(c)    = joinpath(DATA_DIR, panel_stem(c) * "_actions.csv")
trajectory_csv(c) = joinpath(DATA_DIR, panel_stem(c) * "_trajectory.csv")

# Lines starting with '#' are comments (provenance); the next line is the header.
# Float64 values are written with Julia's shortest round-trip printing, so reading
# them back gives exactly the same numbers (NaN included).
function write_csv(path, comments, header, cols)
    open(path, "w") do io
        foreach(l -> println(io, "# ", l), comments)
        println(io, join(header, ","))
        for i in eachindex(cols[1])
            println(io, join((string(Float64(col[i])) for col in cols), ","))
        end
    end
end

function read_csv(path)
    lines = filter(l -> !isempty(l) && !startswith(l, "#"), readlines(path))
    header = split(lines[1], ",")
    rows = [parse.(Float64, split(l, ",")) for l in lines[2:end]]
    return Dict(String(h) => [row[k] for row in rows] for (k, h) in enumerate(header))
end

function save_panel_data(c, r)
    mkpath(DATA_DIR)
    comments = ["solution: $(relpath(solution_path(c), ROOT))",
                "life_history = $(c.life_history), analysis = $(c.analysis), " *
                "analysis_args = [$(join(c.analysis_args, " "))], insurance = $(c.insurance), relief = $(c.relief)",
                "NKAPPA = $NKAPPA, NETA = $NETA, NS = $NS, NB = $NB, NΔB = $NΔB, NQUAD = $NQUAD",
                "s_bar = $(r.p.s̄) (borrowing limit; savings below are savings - s_bar)"]
    # actions: savings varies fastest, so each column reshapes to (Ns, Nb)
    if r.A !== nothing
        Ns, Nb = length(r.s_grid), length(r.b_grid)
        write_csv(actions_csv(c),
                  [comments; "grid: $Ns savings x $Nb biomass, solvent, low mortality, Δ log stock = 0"],
                  ["savings", "biomass", "s_bar", "consumption", "premium", "coverage", "claims"],
                  [repeat(collect(r.s_grid), Nb), repeat(collect(r.b_grid), inner = Ns), fill(r.p.s̄, Ns*Nb),
                   vec(r.A[:κ]), vec(r.A[:η]), vec(r.A[:ϕ]), vec(r.A[:w])])
    end
    write_csv(trajectory_csv(c),
              [comments; "simulation: N_YEARS = $N_YEARS, SEED = $SEED, INITIAL_SAVINGS = $INITIAL_SAVINGS, " *
                         "INITIAL_STOCK = $(something(INITIAL_STOCK, "b_target")), INITIAL_ΔLOGB = $INITIAL_ΔLOGB";
               "savings here is the level (not savings - s_bar); consumption is NaN once bankrupt"],
              ["year", "savings", "biomass", "claims", "income", "consumption", "premium", "high_mortality", "s_bar", "relief"],
              [1:length(r.st), r.st, r.bt, r.wt, r.yt, r.κt, r.ηt, r.Mt, fill(r.p.s̄, length(r.st)), r.rt])
    println("   wrote ", r.A === nothing ? "" : "$(relpath(actions_csv(c), ROOT)), ",
            relpath(trajectory_csv(c), ROOT))
end

# Rebuild a panel's results from figures/data/ (same fields as run_panel returns)
panel_files(c) = SIM_ONLY ? (trajectory_csv(c),) : (actions_csv(c), trajectory_csv(c))

function load_panel_data(c)
    for f in panel_files(c)
        isfile(f) || error("$(c.title): no panel data at $f; run without --from-csv first")
    end
    println("== $(c.title): from $(relpath(trajectory_csv(c), ROOT))")
    t = read_csv(trajectory_csv(c))
    if SIM_ONLY
        s_grid, b_grid, A = nothing, nothing, nothing
    else
        a = read_csv(actions_csv(c))
        s_grid = unique(a["savings"]); b_grid = unique(a["biomass"])
        Ns, Nb = length(s_grid), length(b_grid)
        A = Dict(k => reshape(a[col], Ns, Nb) for (k, col) in
                 ((:κ, "consumption"), (:η, "premium"), (:ϕ, "coverage"), (:w, "claims")))
    end
    p = (; s̄ = t["s_bar"][1])  # the only parameter the figures use
    # CSVs written before relief was supported have no relief column: none was paid
    rt = get(t, "relief", zeros(length(t["year"])))
    return (; c.title, c.relief, p, st = t["savings"], bt = t["biomass"], wt = t["claims"], yt = t["income"],
            κt = t["consumption"], ηt = t["premium"], Mt = t["high_mortality"], rt, s_grid, b_grid, A)
end


finite(xs...) = filter(isfinite, vcat(xs...))
function shared_limits(vals; pad = 0.05)
    lo, hi = extrema(vals)
    d = hi > lo ? pad*(hi - lo) : 0.1*max(abs(hi), 1.0)
    return (lo - d, hi + d)
end

# size of markers in the legend (Plots' GR default is 2.0, which makes them barely visible)
Plots.gr_legend_marker_to_line_factor[] = 7.0

line_kw(color) =(color = color, markershape = :circle, markersize = 3, markerstrokewidth = 0, lw = 1.5)
const mortality_kw = (seriestype = :scatter, color = :red, markersize = 4, markerstrokewidth = 0)

# rows of the simulation figure: (y label, series per panel as (data, label, style))
const ROWS = [
    ("Biomass", r -> [(r.bt, "Stock", line_kw(:black)),
                      (ifelse.(r.Mt .== 1, r.bt, NaN), "High mortality", mortality_kw)]),
    # with relief, the relief payment (0 in most years) is a third series
    ("Income",  r -> vcat([(r.yt, "Fishing income", line_kw(:black)),
                           (r.wt, "Insurance claims", line_kw(:grey))],
                          r.relief ? [(r.rt, "Disaster relief", line_kw(:steelblue))] : [])),
    ("Spending", r -> [(r.κt, "Consumption", line_kw(:black)),
                       (r.ηt, "Premiums", line_kw(:grey))]),
]
# extra row for the savings figure: savings held by the insured fisher (blank once bankrupt)
# and the borrowing limit s̄ they cannot go below
const SAVINGS_ROW = ("Savings", r -> [(ifelse.(isnan.(r.κt), NaN, r.st), "Savings", line_kw(:black)),
                                      (fill(r.p.s̄, N_YEARS), "Borrowing limit", (color = :grey, ls = :dash, lw = 1.5))])

#####################################################################
###  Figure 1: simulations, one y scale per row, legends on the right
#####################################################################
function simulation_figure(results; rows = ROWS)
    ylims_row = [shared_limits(finite([s[1] for r in results for s in f(r)]...)) for (_, f) in rows]
    subplots = Any[]
    for (k, (ylab, f)) in enumerate(rows)
        for (j, r) in enumerate(results)
            plt = plot(legend = false, ylims = ylims_row[k], xlims = (0, N_YEARS + 1),
                       ylabel = j == 1 ? ylab : "", yformatter = j == 1 ? :auto : (_ -> ""),
                       xlabel = k == length(rows) ? "Year" : "",
                       xformatter = k == length(rows) ? :auto : (_ -> ""),
                       title = k == 1 ? r.title : "")
            for (y, _, kw) in f(r)
                plot!(plt, 1:N_YEARS, y; kw...)
            end
            push!(subplots, plt)
        end
        # legend for the row, drawn in its own column on the right
        leg = plot(framestyle = :none, legend = :left, xlims = (0, 1), ylims = (0, 1), foreground_color_legend = nothing)
        for (_, lab, kw) in f(results[1])
            # GR draws scatter legend markers at the font size, ignoring markersize; draw
            # them as a path with an invisible line so gr_legend_marker_to_line_factor sets their size
            kw = get(kw, :seriestype, :path) === :scatter ?
                merge(kw, (seriestype = :path, linealpha = 0, markershape = :circle)) : kw
            plot!(leg, [NaN], [NaN]; kw..., label = lab)
        end
        push!(subplots, leg)
    end
    return plot(subplots..., layout = grid(length(rows), 4, widths = [0.27, 0.27, 0.27, 0.19]),
                size = (1300, 80 + 200*length(rows)), guidefontsize = 16, tickfontsize = 13, legendfontsize = 13,
                titlefontsize = 16, left_margin = 6Plots.mm, bottom_margin = 8Plots.mm, top_margin = 2Plots.mm)
end

#####################################################################
###  Figure 2: heatmaps of the optimal action, one colour scale
#####################################################################
# One row of heatmaps (one per panel, one colour scale) followed by its colour bar.
#   ylabel -> y axis label of the first panel; titles/xlabels -> draw panel titles / x axis labels
function heatmap_row(results; ylabel = "Savings", titles = true, xlabels = true)
    clims = shared_limits(finite([r.A[HEATMAP_FIELD] for r in results]...); pad = 0.0)
    hm = Any[]
    for (j, r) in enumerate(results)
        plt = heatmap(r.b_grid, r.s_grid .+ r.p.s̄, r.A[HEATMAP_FIELD]; c = :viridis, clims = clims,
                      colorbar = false, title = titles ? r.title : "",
                      xlabel = xlabels ? "Stock (biomass)" : "", xformatter = xlabels ? :auto : (_ -> ""),
                      ylabel = j == 1 ? ylabel : "", yformatter = j == 1 ? :auto : (_ -> ""),
                      ylims = (r.p.s̄ - 0.25, HEATMAP_YMAX), xlims = (0, HEATMAP_BMAX))
        plot!(plt, r.bt, r.st; line_kw(TRAJ_COLOR)..., legend = false)
        push!(hm, plt)
    end
    # colour bar only: points outside xlims, so only the bar is drawn
    cbar = scatter([0, 0], [0, 1]; zcolor = collect(clims), clims = clims, c = :viridis, xlims = (1, 1.1),
                   framestyle = :none, label = "", colorbar = true, colorbar_title = HEATMAP_LABEL)
    return [hm..., cbar]
end

const HEATMAP_WIDTHS = [0.3, 0.3, 0.3, 0.1]

function heatmap_figure(results)
    return plot(heatmap_row(results)..., layout = grid(1, 4, widths = HEATMAP_WIDTHS),
                size = (1300, 400), guidefontsize = 12, tickfontsize = 10, titlefontsize = 13,
                left_margin = 5Plots.mm, bottom_margin = 6Plots.mm)
end

# Rows of heatmaps stacked top to bottom; rows = [(row label, results), ...].
# Panel titles only on the top row, x axis labels only on the bottom row.
function composite_heatmap_figure(rows)
    n = length(rows)
    subplots = Any[]
    for (k, (label, results)) in enumerate(rows)
        append!(subplots, heatmap_row(results; ylabel = "$(label)\nSavings",
                                      titles = k == 1, xlabels = k == n))
    end
    return plot(subplots..., layout = grid(n, 4, widths = HEATMAP_WIDTHS),
                size = (1300, 60 + 340*n), guidefontsize = 12, tickfontsize = 10, titlefontsize = 13,
                left_margin = 7Plots.mm, bottom_margin = 6Plots.mm)
end

#####################################################################
###  Run the selected figure sets
#####################################################################
# (the sets were selected at the top of the code, before the model was loaded)
# check every input exists before spending time on any of them
for name in needed, c in set_by_name[name].panels
    if FROM_CSV
        for f in panel_files(c)
            isfile(f) || error("$(name), $(c.title): no panel data at $f; run without --from-csv first")
        end
    else
        isfile(solution_path(c)) || error("$(name), $(c.title): no solution at $(solution_path(c))")
    end
end

# Publication output: a vector PDF and a PNG at PNG_DPI. Plots reads `size` as pixels
# at 100 dpi, so dpi = 600 scales the PNG 6x without changing the layout.
const PNG_DPI = 600
function save_figure(plt, stem)
    savefig(plt, stem * ".pdf")
    savefig(plot(plt, dpi = PNG_DPI), stem * ".png")
end

# FIGURE_OUT_DIR overrides the output location (used by manuscript/make_figures.jl)
outdir = get(ENV, "FIGURE_OUT_DIR", joinpath(ROOT, "figures", "outputs")); mkpath(outdir)
# panels are computed once per figure set and shared with the composites
results_by_set = Dict{String,Any}()
function set_results(name)
    get!(results_by_set, name) do
        println("######## $(name)")
        [FROM_CSV ? load_panel_data(c) : run_panel(c) for c in set_by_name[name].panels]
    end
end

for s in selected
    results = set_results(s.name)
    save_figure(simulation_figure(results), joinpath(outdir, "$(s.name)_simulation"))
    save_figure(simulation_figure(results; rows = [ROWS; SAVINGS_ROW]), joinpath(outdir, "$(s.name)_simulation_savings"))
    SIM_ONLY && (println("wrote $(joinpath(outdir, s.name))_{simulation,simulation_savings}.{png,pdf}"); continue)
    save_figure(heatmap_figure(results), joinpath(outdir, "$(s.name)_heatmap"))
    println("wrote $(joinpath(outdir, s.name))_{simulation,simulation_savings,heatmap}.{png,pdf}")
end

for s in selected_composites
    rows = [(label, set_results(name)) for (label, name) in s.rows]
    save_figure(composite_heatmap_figure(rows), joinpath(outdir, "$(s.name)_heatmap"))
    println("wrote $(joinpath(outdir, s.name))_heatmap.{png,pdf}")
end
