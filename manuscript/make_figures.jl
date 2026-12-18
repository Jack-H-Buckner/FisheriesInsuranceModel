#####################################################################
### Every manuscript figure in one go.
###
###   julia --project=. manuscript/make_figures.jl          # redraw from manuscript/data (CSV only)
###   julia --project=. manuscript/make_figures.jl --data   # regenerate manuscript/data first
###
### Output: manuscript/figures/<name>.{pdf,png}  (PNG at 600 dpi; 300 for the loading figure)
###
###   main_loading_by_stock                  figures/loading_by_stock.jl (variable strike)
###   si_loading_by_stock_K                  figures/loading_by_stock_K.jl (insurer fixed cost K, intermediate)
###   main_life_history_RA_simulation        figures/scenario_comparison.jl life_history_RA
###   main_life_history_composite_heatmap    figures/scenario_comparison.jl life_history_composite
###   main_bankruptcy_P25                    value_differences.ipynb code cell 1
###   main_hazard_reduction                  value_differences.ipynb code cell 2 (bugs fixed)
###   main_P25_reduction                     as main_hazard_reduction, % reduction in P25 (insurance vs nothing)
###   main_P25_ins_added_to_relief           %-point reduction in P25 from adding insurance to relief
###   main_P100_ins_added_to_relief          the same within 100 yr
###   main_ce_gain                           value_differences.ipynb code cell 4
###   main_sensitivity                       value_differences.ipynb code cell 5
###   main_index_f1                          value_differences.ipynb code cell 6
###   main_life_history_composite_all_heatmap  the two composites stacked (4 rows), life_history_composite_all
###   si_life_history_no_RA_simulation       figures/scenario_comparison.jl life_history_no_RA (bankruptcy only)
###   si_borrowing_rate_RA_simulation_savings  figures/scenario_comparison.jl borrowing_rate_RA (with savings row)
###   si_borrowing_rate_composite_heatmap    figures/scenario_comparison.jl borrowing_rate_composite (kb in the columns)
###   si_life_history_RA_rel_simulation      figures/scenario_comparison.jl life_history_RA_rel (with relief)
###   si_life_history_no_RA_rel_simulation   figures/scenario_comparison.jl life_history_no_RA_rel (with relief, bankruptcy only)
###   si_life_history_composite_rel_heatmap  figures/scenario_comparison.jl life_history_composite_rel
###   si_mortality_sensitivity               value_differences.ipynb, mortality frequency/severity/persistence
###   si_mortality_hazard_reduction          the same sweeps, % reduction in bankruptcy hazard
###   si_mortality_P25_reduction             the same sweeps, %-point reduction in P25
###   si_mortality_bankruptcy_P25            the same sweeps, P(bankrupt within 25 yr) with and without insurance
###
### Data (manuscript/data/, tracked in git; everything the figures read):
###   panels/*_{actions,trajectory}.csv      heatmap grids and simulated trajectories
###   loading_by_stock_variable_strike.csv   loading vs biomass by life history
###   value_diffs/<analysis>.csv             copied from results/V2/value_diffs/
###   bankruptcy_*.csv                       copied from manuscript/ (src/merge_bankruptcy_V2.jl)
###
### --data needs the local solves in results/V2/ (not in git) and recomputes the
### panels and the loading Monte Carlo (tens of minutes). Without --data nothing
### outside manuscript/data is read.
#####################################################################
using Dates

const ROOT     = normpath(joinpath(@__DIR__, ".."))
const DATA     = joinpath(@__DIR__, "data")
const PANELS   = joinpath(DATA, "panels")
const OUT      = joinpath(@__DIR__, "figures")
const MAKE_DATA = "--data" in ARGS

include(joinpath(@__DIR__, "figures_value_diffs.jl"))
isdefined(Main, :savefig_dpi) || include(joinpath(ROOT, "index_model/analysis/png_dpi.jl"))

# Figures drawn by the scripts in figures/, each in its own Julia process
# (relief and no relief sets need different model files, which cannot share a session).
#   (script, arguments, [(file the script writes, manuscript name, png dpi)])
const SCRIPT_FIGURES = [
    ("figures/loading_by_stock.jl", ["variable"],
        [("loading_by_stock_variable_strike", "main_loading_by_stock", 300)]),
    # loading by stock for the insurer fixed cost K of runs/insurer_K.sh (intermediate life history)
    ("figures/loading_by_stock_K.jl", String[],
        [("loading_by_stock_K", "si_loading_by_stock_K", 300)]),
    # life_history_no_RA (the bankruptcy-only, linear utility solves) shares its panels
    # with the composite, so they are computed once
    ("figures/scenario_comparison.jl", ["life_history_RA", "life_history_no_RA", "life_history_composite"],
        [("life_history_RA_simulation",     "main_life_history_RA_simulation",     600),
         ("life_history_no_RA_simulation",  "si_life_history_no_RA_simulation",    600),
         ("life_history_composite_heatmap", "main_life_history_composite_heatmap", 600)]),
    # borrowing (interest) rate kb = 0.04, 0.08, 0.1, intermediate life history: the risk averse
    # simulation with the savings row, and the coverage heatmaps (risk averse and risk neutral)
    ("figures/scenario_comparison.jl", ["borrowing_rate_RA", "borrowing_rate_composite"],
        [("borrowing_rate_RA_simulation_savings", "si_borrowing_rate_RA_simulation_savings", 600),
         ("borrowing_rate_composite_heatmap",     "si_borrowing_rate_composite_heatmap",     600)]),
    # with disaster relief (insurance + relief solves): simulations for the risk averse and
    # bankruptcy-only cases, which share their panels with the relief composite
    ("figures/scenario_comparison.jl", ["life_history_RA_rel", "life_history_no_RA_rel", "life_history_composite_rel"],
        [("life_history_RA_rel_simulation",     "si_life_history_RA_rel_simulation",     600),
         ("life_history_no_RA_rel_simulation",  "si_life_history_no_RA_rel_simulation",  600),
         ("life_history_composite_rel_heatmap", "si_life_history_composite_rel_heatmap", 600)]),
    # all four rows (with and without relief): always redrawn from the panel CSVs the
    # two calls above wrote, since relief and no relief solves cannot share a session
    ("figures/scenario_comparison.jl", ["--from-csv", "life_history_composite_all"],
        [("life_history_composite_all_heatmap", "main_life_history_composite_all_heatmap", 600)]),
]

#####################################################################
### --data: refresh manuscript/data
#####################################################################
function copy_table(src, dst)
    isfile(src) || error("missing $src")
    mkpath(dirname(dst))
    cp(src, dst; force = true)
    println("   $(relpath(dst, ROOT))  <-  $(relpath(src, ROOT))  (modified $(unix2datetime(mtime(src))) UTC)")
end

if MAKE_DATA
    println("== copying tables into $(relpath(DATA, ROOT))")
    println("   (check the dates: value diffs and bankruptcy tables go stale when solves are resynced)")
    for f in unique([f for (_, _, inputs) in VALUE_DIFF_FIGURES for f in inputs])
        src = startswith(f, "value_diffs/") ? joinpath(ROOT, "results", "V2", f) : joinpath(@__DIR__, f)
        copy_table(src, joinpath(DATA, f))
    end
    copy_table(joinpath(@__DIR__, "bankruptcy_index_no_RA.csv"), joinpath(DATA, "bankruptcy_index_no_RA.csv"))
end

#####################################################################
### Check every input exists before drawing anything
#####################################################################
if !MAKE_DATA
    needed = unique([joinpath(DATA, f) for (_, _, inputs) in VALUE_DIFF_FIGURES for f in inputs])
    push!(needed, joinpath(DATA, "loading_by_stock_variable_strike.csv"))
    push!(needed, joinpath(DATA, "loading_by_stock_K.csv"))
    missing_files = filter(!isfile, needed)
    isempty(missing_files) || error("missing input data (run with --data first):\n  " *
                                    join(relpath.(missing_files, ROOT), "\n  "))
    # the panel CSVs are checked by scenario_comparison.jl itself (--from-csv)
end

#####################################################################
### Draw
#####################################################################
mkpath(OUT)
stage = mktempdir()
env = ["PANEL_DATA_DIR" => PANELS, "LOADING_DATA_DIR" => DATA, "FIGURE_OUT_DIR" => stage]

for (script, args, outputs) in SCRIPT_FIGURES
    flags = (MAKE_DATA || "--from-csv" in args) ? String[] : ["--from-csv"]
    cmd = `$(Base.julia_cmd()) --project=$(ROOT) $(joinpath(ROOT, script)) $flags $args`
    println("== $(script) $(join([flags; args], " "))")
    run(addenv(cmd, env...))
    for (file, name, dpi) in outputs
        for ext in (".pdf", ".png")
            cp(joinpath(stage, file * ext), joinpath(OUT, name * ext); force = true)
        end
        set_png_dpi!(joinpath(OUT, name * ".png"), dpi)
        println("   -> $(relpath(joinpath(OUT, name), ROOT)).{pdf,png}")
    end
end

for (name, f, _) in VALUE_DIFF_FIGURES
    println("== $(name)")
    plt = f(DATA)
    Plots.savefig(plt, joinpath(OUT, name * ".pdf"))
    # Plots reads `size` as pixels at 100 dpi, so dpi = 600 renders 6x without changing the layout
    savefig_dpi(plot(plt, dpi = 600), joinpath(OUT, name * ".png"); dpi = 600)
    println("   -> $(relpath(joinpath(OUT, name), ROOT)).{pdf,png}")
end

rm(stage; recursive = true)
println("done: $(length(readdir(OUT))) files in $(relpath(OUT, ROOT))")
