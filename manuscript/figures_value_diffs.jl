#####################################################################
### Manuscript figures built from the value diff and bankruptcy tables:
### the script version of the code cells in notebooks/value_differences.ipynb.
###
###   fig_bankruptcy_P25(dir)     code cell 1  P(bankrupt within 25 yr) by life history and policy
###   fig_hazard_reduction(dir)   code cell 2  % reduction in bankruptcy hazard, ins_rel vs noins_rel
###   fig_ce_gain(dir)            code cell 4  % increase in CE over no insurance, by policy:
###                                            (a) risk averse, (b) no risk aversion (bankruptcy only)
###   fig_sensitivity(dir)        code cell 5  four panel sensitivity of the value of insurance
###   fig_index_f1(dir)           code cell 6  value / bankruptcy of index insurance vs F1
###
### `dir` holds the input CSVs (manuscript/data by default):
###   dir/bankruptcy_variable_strike_no_RA.csv, ..._contrasts.csv   (src/merge_bankruptcy_V2.jl)
###   dir/bankruptcy_index_no_RA_contrasts.csv
###   dir/value_diffs/<analysis>.csv                                (src/run_value_diffs_V2.jl)
###
### Every function only reads CSVs: nothing here needs results/ or a solve.
### Used by manuscript/make_figures.jl and by the notebook.
#####################################################################
using CSV, DataFrames, Plots

const VD_DATA_DIR = joinpath(@__DIR__, "data")

const LH_ORDER  = ["RA_short", "RA_intermidiate", "RA_long"]
const LH_LABELS = Dict("RA_short" => "Short", "RA_intermidiate" => "Intermediate", "RA_long" => "Long")

const CASE_LABELS = Dict("noins_norel" => "No insurance", "ins_norel" => "Insurance",
                         "noins_rel" => "Relief, no insurance", "ins_rel" => "Relief + insurance")
const CASE_COLORS = Dict("noins_norel" => :grey40, "ins_norel" => :steelblue,
                         "noins_rel" => :darkorange, "ins_rel" => :purple)

value_diffs(dir, analysis) =
    CSV.read(joinpath(dir, "value_diffs", "$analysis.csv"), DataFrame; types = Dict(:q => String))

#####################################################################
### Code cell 1: P25 by life history and policy (no risk aversion)
#####################################################################
function fig_bankruptcy_P25(dir = VD_DATA_DIR)
    df = CSV.read(joinpath(dir, "bankruptcy_variable_strike_no_RA.csv"), DataFrame)
    # groups in the order (and colours) the notebook's groupedbar drew them
    groups = [("ins_norel", "Insurance", :steelblue), ("noins_norel", "Nothing", :darkorange),
              ("noins_rel", "Relief", :purple), ("ins_rel", "Relief and Insurance", :forestgreen)]
    total_width = 0.7; w = total_width / length(groups)
    plt = plot(xticks = (1:length(LH_ORDER), [LH_LABELS[l] for l in LH_ORDER]),
               xlims = (0.5, length(LH_ORDER) + 0.5),
               xlab = "Life history", ylab = "Probability of bankruptcy\nover a 25 year period",
               titlefontsize = 16, guidefontsize = 14, tickfontsize = 12, legendfontsize = 11,
               legendtitlefontsize = 12, legend = :topleft)
    for (k, (case, label, color)) in enumerate(groups)
        d = df[df.case .== case, :]
        d = d[indexin(LH_ORDER, d.lh), :]
        x = (1:length(LH_ORDER)) .+ (k - (length(groups) + 1) / 2) * w
        bar!(plt, x, d.P25; bar_width = w, color = color, label = label,
             yerr = (d.P25 .- d.P25_lo, d.P25_hi .- d.P25), linecolor = :black)
    end
    return plt
end

#####################################################################
### Code cell 2: % reduction in the bankruptcy hazard from adding insurance
### when relief is already available (ins_rel vs noins_rel), no risk aversion.
### Fixed relative to the notebook: bars at 1:3 (Short, Intermediate, Long)
### under their tick labels, and a y label for what is plotted.
#####################################################################
function fig_hazard_reduction(dir = VD_DATA_DIR)
    df = CSV.read(joinpath(dir, "bankruptcy_variable_strike_no_RA_contrasts.csv"), DataFrame)
    d = df[(df.arm .== "ins_rel") .& (df.reference .== "noins_rel"), :]
    d = d[indexin(LH_ORDER, d.lh), :]
    y = 100 .* (1 .- d.lambda_ratio)
    # % reduction falls as the ratio rises, so the ratio's upper end gives the lower error bar
    errs = (100 .* (d.lambda_ratio_hi .- d.lambda_ratio), 100 .* (d.lambda_ratio .- d.lambda_ratio_lo))
    return bar(1:length(LH_ORDER), y; yerr = errs, bar_width = 0.7, color = :steelblue,
               linecolor = :black, label = "",
               xticks = (1:length(LH_ORDER), [LH_LABELS[l] for l in LH_ORDER]),
               xlims = (0.5, length(LH_ORDER) + 0.5),
               xlab = "Life history", ylab = "% reduction in annual\nbankruptcy hazard",
               titlefontsize = 16, guidefontsize = 14, tickfontsize = 12, legendfontsize = 11)
end

#####################################################################
### Code cell 4 (with the CE table from code cell 3): % increase in CE
### over no insurance, by life history and policy (risk averse)
#####################################################################
# One CE per (life history, headroom, case): stack the arm and reference columns
function ce_long(df_values)
    unique(vcat(
        select(df_values, :lh, :headroom, :savings, :arm => :case, :CE_arm => :CE),
        select(df_values, :lh, :headroom, :savings, :reference => :case, :CE_ref => :CE)),
        [:lh, :headroom, :case])
end

# % gain in CE of each policy over noins_norel, summarised per (life history, case):
# point = headroom 1.0; error bars = min/max across all headrooms tested
function ce_gain_summary(dir, analysis)
    ce = ce_long(value_diffs(dir, analysis))
    base = rename(ce[ce.case .== "noins_norel", [:lh, :headroom, :CE]], :CE => :CE_base)
    gain = innerjoin(ce[ce.case .!= "noins_norel", :], base, on = [:lh, :headroom])
    gain.pct = 100 .* (gain.CE ./ gain.CE_base .- 1)
    combine(groupby(gain, [:lh, :case]),
        [:headroom, :pct] => ((h, p) -> p[h .== 1.0][1]) => :pct_mid,
        :pct => minimum => :pct_lo, :pct => maximum => :pct_hi)
end

# Two panels on one y axis: (a) risk averse (variable_strike) and (b) no risk
# aversion (variable_strike_no_RA), where bankruptcy is the only reason to care about risk.
const CE_GAIN_PANELS = [("(a) Risk averse", "variable_strike"),
                        ("(b) No risk aversion (bankruptcy only)", "variable_strike_no_RA")]

function fig_ce_gain(dir = VD_DATA_DIR)
    summs = [(title, ce_gain_summary(dir, analysis)) for (title, analysis) in CE_GAIN_PANELS]
    ylo = min(0.0, 1.08 * minimum(minimum(s.pct_lo) for (_, s) in summs))
    yhi = 1.08 * maximum(maximum(s.pct_hi) for (_, s) in summs)

    gain_cases = ["ins_norel", "noins_rel", "ins_rel"]
    offsets = Dict(zip(gain_cases, (-0.2, 0.0, 0.2)))
    panels = map(enumerate(summs)) do (k, (title, summ))
        p = plot(title = title, titlelocation = :left, titlefontsize = 14,
            xticks = (1:length(LH_ORDER), [LH_LABELS[l] for l in LH_ORDER]),
            xlims = (0.5, length(LH_ORDER) + 0.5), ylims = (ylo, yhi),
            xlab = "Life history", ylab = k == 1 ? "% increase in CE\nover no insurance" : "",
            legend = k == 1 ? :topleft : false,
            guidefontsize = 14, tickfontsize = 12, legendfontsize = 11)
        ylo < 0 && hline!(p, [0], color = :grey70, linestyle = :dash, label = "")
        for c in gain_cases
            d = summ[summ.case .== c, :]
            d = d[indexin(LH_ORDER, d.lh), :]
            scatter!(p, (1:length(LH_ORDER)) .+ offsets[c], d.pct_mid,
                yerr = (d.pct_mid .- d.pct_lo, d.pct_hi .- d.pct_mid),
                label = CASE_LABELS[c], color = CASE_COLORS[c], markerstrokecolor = CASE_COLORS[c],
                markersize = 7, linewidth = 2)
        end
        p
    end
    return plot(panels..., layout = (1, 2), size = (1300, 450), margin = 6Plots.mm,
                left_margin = 12Plots.mm, bottom_margin = 8Plots.mm)
end

#####################################################################
### Code cell 5: four panel sensitivity of the value of insurance
#####################################################################
const SENS_PANELS = [
    (title = "(a) Life history", xlab = "Life history",
     ra = "variable_strike", no_ra = "variable_strike_no_RA", key = :lh,
     levels = ["RA_short", "RA_intermidiate", "RA_long"], labels = ["Short", "Intermediate", "Long"],
     baseline = "RA_intermidiate"),
    (title = "(b) High mortality events", xlab = "Annual probability",
     ra = "mortality_prob_RA", no_ra = "mortality_prob_no_RA", key = :q,
     levels = nothing, labels = nothing, baseline = "0.025"),
    (title = "(c) Limit reference point", xlab = "Limit reference point",
     ra = "limit_ref_RA", no_ra = "limit_ref_no_RA", key = :q,
     levels = nothing, labels = nothing, baseline = "0.2"),
    (title = "(d) Borrowing rate", xlab = "Borrowing rate",
     ra = "borrowing_rate_RA", no_ra = "borrowing_rate_no_RA", key = :q,
     levels = nothing, labels = nothing, baseline = "0.08"),
]
const SENS_SERIES = [(:ra, "Risk averse", :steelblue), (:no_ra, "No risk aversion", :grey40)]

function ins_gain_summary(dir, analysis, key)
    d = value_diffs(dir, analysis)
    d = d[(d.arm .== "ins_norel") .& (d.reference .== "noins_norel"), :]
    d.x = String.(coalesce.(d[!, key], ""))
    combine(groupby(d, :x),
        [:headroom, :pct_gain] => ((h, p) -> p[h .== 1.0][1]) => :pct_mid,
        :pct_gain => minimum => :pct_lo, :pct_gain => maximum => :pct_hi)
end

function fig_sensitivity(dir = VD_DATA_DIR)
    sens_data = map(SENS_PANELS) do pn
        [(s, ins_gain_summary(dir, getfield(pn, s[1]), pn.key)) for s in SENS_SERIES]
    end
    sens_ymax = 1.08 * maximum(maximum(d.pct_hi) for ser in sens_data for (_, d) in ser)

    sens_plots = map(enumerate(zip(SENS_PANELS, sens_data))) do (k, (pn, ser))
        levels = pn.levels === nothing ? sort(unique(ser[1][2].x), by = x -> parse(Float64, x)) : pn.levels
        labels = pn.labels === nothing ? levels : pn.labels
        p = plot(title = pn.title, xlab = pn.xlab,
            ylab = isodd(k) ? "% increase in CE\nover no insurance" : "",
            xticks = (1:length(levels), labels), xlims = (0.5, length(levels) + 0.5),
            ylims = (0, sens_ymax), legend = k == 1 ? :topleft : false,
            titlefontsize = 14, guidefontsize = 12, tickfontsize = 10, legendfontsize = 10,
            titlelocation = :left)
        vline!(p, [findfirst(==(pn.baseline), levels)], color = :grey70, linestyle = :dash, label = "")
        for (i, (s, d)) in enumerate(ser)
            d = d[indexin(levels, d.x), :]
            scatter!(p, (1:length(levels)) .+ (i - 1.5) * 0.25, d.pct_mid,
                yerr = (d.pct_mid .- d.pct_lo, d.pct_hi .- d.pct_mid),
                label = s[2], color = s[3], markerstrokecolor = s[3], markersize = 6, linewidth = 2)
        end
        p
    end
    return plot(sens_plots..., layout = (2, 2), size = (1000, 750), margin = 5Plots.mm)
end

#####################################################################
### Code cell 6: index insurance value and bankruptcy vs index accuracy (F1)
#####################################################################
f1(pr, re) = 2pr * re / (pr + re)
function split_q(q)
    pr, re = parse.(Float64, split(q, "_"))
    (pr = pr, re = re, F1 = f1(pr, re))
end
const IDX_SERIES = [("Recall = 1", :darkorange, re -> re == 1.0), ("Recall < 1", :steelblue, re -> re < 1.0)]

function index_value_summary(dir, analysis)
    d = value_diffs(dir, analysis)
    d = d[(d.arm .== "ins_norel") .& (d.reference .== "noins_norel"), :]
    s = combine(groupby(d, :q),
        [:headroom, :pct_gain] => ((h, p) -> p[h .== 1.0][1]) => :y,
        :pct_gain => minimum => :lo, :pct_gain => maximum => :hi)
    hcat(s, DataFrame(split_q.(s.q)))
end

# Unlike the notebook this errors if the merged table is missing, so the
# manuscript figure cannot silently lose panel (c).
function index_bankruptcy_summary(path)
    isfile(path) || error("no merged index bankruptcy results at $path " *
                          "(src/merge_bankruptcy_V2.jl --analysis=index_no_RA)")
    d = CSV.read(path, DataFrame)
    d = d[startswith.(d.arm, "ins_norel_q"), :]
    H = first(filter(c -> c in names(d), ["P50_diff", "P25_diff", "P10_diff"]))
    s = DataFrame(q = replace.(d.arm, "ins_norel_q" => ""), y = 100 .* d[!, H],
                  lo = 100 .* d[!, H * "_lo"], hi = 100 .* d[!, H * "_hi"])
    hcat(s, DataFrame(split_q.(s.q))), replace(H, "_diff" => "")
end

function f1_panel!(p, s)
    perfect = (s.pr .== 1) .& (s.re .== 1)
    for (lab, col, keep) in IDX_SERIES
        d = sort(s[keep.(s.re) .| perfect, :], :F1)
        plot!(p, d.F1, d.y, color = col, linewidth = 2, label = "")
        d = d[.!((d.pr .== 1) .& (d.re .== 1)), :]
        scatter!(p, d.F1, d.y, yerr = (d.y .- d.lo, d.hi .- d.y), color = col,
            markerstrokecolor = col, markersize = 6, label = lab)
    end
    d = s[perfect, :]
    scatter!(p, d.F1, d.y, yerr = (d.y .- d.lo, d.hi .- d.y), color = :black,
        markerstrokecolor = :black, markersize = 6, label = "Perfect index")
    p
end

function fig_index_f1(dir = VD_DATA_DIR)
    idx_style = (xlab = "Index accuracy (F1 score)", xlims = (0.3, 1.03),
        titlefontsize = 14, guidefontsize = 12, tickfontsize = 10, legendfontsize = 10, titlelocation = :left)
    idx_val = [("(a) Risk averse", index_value_summary(dir, "index_RA")),
               ("(b) No risk aversion", index_value_summary(dir, "index_no_RA"))]
    idx_ymax = 1.08 * maximum(maximum(s.hi) for (_, s) in idx_val) # one y axis for both value panels
    idx_plots = map(enumerate(idx_val)) do (k, (title, s))
        p = plot(; title = title, ylab = "Change in CE consumption\nover no insurance (%)",
            ylims = (0, idx_ymax), legend = k == 1 ? :topleft : false, idx_style...)
        f1_panel!(p, s)
    end

    s, H = index_bankruptcy_summary(joinpath(dir, "bankruptcy_index_no_RA_contrasts.csv"))
    p = plot(; title = "(c) Bankruptcy, no risk aversion",
        ylab = "Change in P(bankrupt within $(H[2:end]) yr)\nover no insurance (%-points)",
        legend = false, idx_style...)
    hline!(p, [0], color = :grey70, linestyle = :dash, label = "")
    push!(idx_plots, f1_panel!(p, s))

    return plot(idx_plots..., layout = (1, length(idx_plots)), size = (520 * length(idx_plots), 420),
        margin = 5Plots.mm, left_margin = 10Plots.mm, bottom_margin = 8Plots.mm)
end

# name => (function, CSV inputs relative to the data dir); used by make_figures.jl
const VALUE_DIFF_FIGURES = [
    ("main_bankruptcy_P25",    fig_bankruptcy_P25,   ["bankruptcy_variable_strike_no_RA.csv"]),
    ("main_hazard_reduction",  fig_hazard_reduction, ["bankruptcy_variable_strike_no_RA_contrasts.csv"]),
    ("main_ce_gain",           fig_ce_gain,
        ["value_diffs/$(a).csv" for (_, a) in CE_GAIN_PANELS]),
    ("main_sensitivity",       fig_sensitivity,
        ["value_diffs/$(getfield(pn, s)).csv" for pn in SENS_PANELS for s in (:ra, :no_ra)]),
    ("main_index_f1",          fig_index_f1,
        ["value_diffs/index_RA.csv", "value_diffs/index_no_RA.csv", "bankruptcy_index_no_RA_contrasts.csv"]),
]
