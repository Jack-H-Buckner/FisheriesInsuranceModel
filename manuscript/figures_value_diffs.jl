#####################################################################
### Manuscript figures built from the value diff and bankruptcy tables:
### the script version of the code cells in notebooks/value_differences.ipynb.
###
###   fig_bankruptcy_P25(dir)     code cell 1  P(bankrupt within 25 yr) by life history and policy
###   fig_hazard_reduction(dir)   code cell 2  % reduction in bankruptcy hazard, ins_rel vs noins_rel
###   fig_P25_reduction(dir)      as fig_hazard_reduction: % reduction in P25, insurance vs nothing
###   fig_mortality_P25_reduction(dir)  SI: the same across the mortality sweeps (ins_norel vs noins_norel)
###   fig_P25_ins_added_to_relief(dir), fig_P100_...  %-point reduction in P25 / P100 from adding
###                                            insurance to relief (relief only - relief + insurance)
###   fig_ce_gain(dir)            code cell 4  % increase in CE over no insurance, by policy:
###                                            (a) risk averse, (b) no risk aversion (bankruptcy only)
###   fig_sensitivity(dir)        code cell 5  four panel sensitivity of the value of insurance
###   fig_mortality_sensitivity(dir)  SI: the same, across the frequency, severity and
###                                            persistence of high mortality events
###   fig_mortality_hazard_reduction(dir)  SI: % reduction in bankruptcy hazard from insurance
###                                            across the same three sweeps (no risk aversion)
###   fig_mortality_bankruptcy_P25(dir)  SI: P(bankrupt within 25 yr), insurance vs nothing,
###                                            across the same three sweeps (no risk aversion)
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
### As fig_hazard_reduction, with the % reduction in P(bankrupt within 25 yr)
### from the uninsured level, 100 (1 - P25_ins / P25_noins), for insurance
### only vs nothing (ins_norel vs noins_norel, no risk aversion)
#####################################################################
# rows of a contrasts table => reduction in P(bankrupt within 25 yr), %-points, with
# 95% interval half widths: the diff's upper end gives the lower error bar
P25_reduction(d) = (y = -100 .* d.P25_diff, lo = 100 .* (d.P25_diff_hi .- d.P25_diff),
                    hi = 100 .* (d.P25_diff .- d.P25_diff_lo))
const P25_REDUCTION_YLAB = "%-point reduction in\nP(bankrupt within 25 yr)"
# the same as a % of the reference level: P25_ratio (src/merge_bankruptcy_V2.jl,
# bootstrap interval on the log ratio)
P25_pct_reduction(d) = (y = 100 .* (1 .- d.P25_ratio), lo = 100 .* (d.P25_ratio_hi .- d.P25_ratio),
                        hi = 100 .* (d.P25_ratio .- d.P25_ratio_lo))

function fig_P25_reduction(dir = VD_DATA_DIR)
    df = CSV.read(joinpath(dir, "bankruptcy_variable_strike_no_RA_contrasts.csv"), DataFrame)
    # insurance only vs nothing (the Insurance and Nothing bars of fig_bankruptcy_P25);
    # unlike fig_hazard_reduction, which compares ins_rel vs noins_rel
    d = df[(df.arm .== "ins_norel") .& (df.reference .== "noins_norel"), :]
    d = d[indexin(LH_ORDER, d.lh), :]
    r = P25_pct_reduction(d)
    return bar(1:length(LH_ORDER), r.y; yerr = (r.lo, r.hi), bar_width = 0.7, color = :steelblue,
               linecolor = :black, label = "",
               xticks = (1:length(LH_ORDER), [LH_LABELS[l] for l in LH_ORDER]),
               xlims = (0.5, length(LH_ORDER) + 0.5),
               ylims = (min(0.0, 1.08 * minimum(r.y .- r.lo)), 1.08 * maximum(r.y .+ r.hi)),
               xlab = "Life history", ylab = "% reduction in P(bankrupt\nwithin 25 yr)",
               titlefontsize = 16, guidefontsize = 14, tickfontsize = 12, legendfontsize = 11)
end

#####################################################################
### Reduction in P(bankrupt within H yr) from adding insurance to relief:
### relief only minus relief + insurance (noins_rel - ins_rel, no risk
### aversion), %-points, i.e. the purple - green bars of fig_bankruptcy_P25.
### Style of fig_hazard_reduction, which uses the same contrast.
### H = 10, 25, 50 or 100 (the P<H>_diff columns of the contrasts table).
#####################################################################
function fig_P_ins_added_to_relief(dir = VD_DATA_DIR; H = 25)
    df = CSV.read(joinpath(dir, "bankruptcy_variable_strike_no_RA_contrasts.csv"), DataFrame)
    d = df[(df.arm .== "ins_rel") .& (df.reference .== "noins_rel"), :]
    d = d[indexin(LH_ORDER, d.lh), :]
    diff, dlo, dhi = d[!, "P$(H)_diff"], d[!, "P$(H)_diff_lo"], d[!, "P$(H)_diff_hi"]
    # reduction = -diff, so the diff's upper end gives the lower error bar
    y = -100 .* diff
    lo, hi = 100 .* (dhi .- diff), 100 .* (diff .- dlo)
    return bar(1:length(LH_ORDER), y; yerr = (lo, hi), bar_width = 0.7, color = :steelblue,
               linecolor = :black, label = "",
               xticks = (1:length(LH_ORDER), [LH_LABELS[l] for l in LH_ORDER]),
               xlims = (0.5, length(LH_ORDER) + 0.5),
               ylims = (min(0.0, 1.08 * minimum(y .- lo)), 1.08 * maximum(y .+ hi)),
               xlab = "Life history",
               ylab = "%-point reduction in\nP(bankrupt within $H yr)",
               left_margin = 4Plots.mm, titlefontsize = 16, guidefontsize = 14, tickfontsize = 12, legendfontsize = 11)
end
fig_P25_ins_added_to_relief(dir = VD_DATA_DIR)  = fig_P_ins_added_to_relief(dir; H = 25)
fig_P100_ins_added_to_relief(dir = VD_DATA_DIR) = fig_P_ins_added_to_relief(dir; H = 100)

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

# One panel per entry of `panels`, on a shared y axis. A panel's x levels are its `levels`
# or, if nothing, the sorted numeric values of `key`; `labels` (or a function of the level
# string, e.g. severity = 1 - low_survival) gives the tick labels, and `order` (a function
# of the level string) can override the sort.
function sens_panel_plots(dir, panels; ylab = "% increase in CE\nover no insurance",
                          ylab_panels = 1:2:length(panels))
    sens_data = map(panels) do pn
        [(s, ins_gain_summary(dir, getfield(pn, s[1]), pn.key)) for s in SENS_SERIES]
    end
    sens_ymax = 1.08 * maximum(maximum(d.pct_hi) for ser in sens_data for (_, d) in ser)

    map(enumerate(zip(panels, sens_data))) do (k, (pn, ser))
        order = hasproperty(pn, :order) ? pn.order : (x -> parse(Float64, x))
        levels = pn.levels === nothing ? sort(unique(ser[1][2].x), by = order) : pn.levels
        labels = pn.labels === nothing ? levels :
                 pn.labels isa Function ? pn.labels.(levels) : pn.labels
        p = plot(title = pn.title, xlab = pn.xlab,
            ylab = k in ylab_panels ? ylab : "",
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
end

fig_sensitivity(dir = VD_DATA_DIR) =
    plot(sens_panel_plots(dir, SENS_PANELS)..., layout = (2, 2), size = (1000, 750), margin = 5Plots.mm)

#####################################################################
### SI: the value of insurance across the high mortality event process
### (frequency, severity, persistence), in the style of fig_sensitivity
#####################################################################
# severity is reported as the fraction of the stock lost in a high mortality year,
# 1 - low_survival (the swept parameter, stored in q)
severity_label(q) = string(round(1 - parse(Float64, q), digits = 3))

const MORT_PANELS = [
    (title = "(a) Frequency", xlab = "Annual probability of an event",
     ra = "mortality_prob_RA", no_ra = "mortality_prob_no_RA", key = :q,
     levels = nothing, labels = nothing, baseline = "0.025"),
    (title = "(b) Severity", xlab = "Fraction of stock lost in an event",
     ra = "mortality_severity_RA", no_ra = "mortality_severity_no_RA", key = :q,
     levels = nothing, labels = severity_label, baseline = "0.333",
     order = q -> 1 - parse(Float64, q)),
    (title = "(c) Persistence", xlab = "P(event continues next year)",
     ra = "mortality_persistence_RA", no_ra = "mortality_persistence_no_RA", key = :q,
     levels = nothing, labels = nothing, baseline = "0.5"),
]

fig_mortality_sensitivity(dir = VD_DATA_DIR) =
    plot(sens_panel_plots(dir, MORT_PANELS; ylab_panels = 1:1)..., layout = (1, 3),
         size = (1350, 420), margin = 5Plots.mm, left_margin = 10Plots.mm, bottom_margin = 8Plots.mm)

#####################################################################
### SI: % reduction in the bankruptcy hazard from insurance (ins_norel vs
### noins_norel, no risk aversion) across the high mortality event process,
### drawn as fig_hazard_reduction and laid out as fig_mortality_sensitivity
#####################################################################
# MORT_PANELS analysis => bankruptcy contrasts table (src/merge_bankruptcy_V2.jl)
mort_bankruptcy_file(pn) = "bankruptcy_$(pn.no_ra)_contrasts.csv"

function mort_hazard_summary(dir, pn; metric = :hazard)
    df = CSV.read(joinpath(dir, mort_bankruptcy_file(pn)), DataFrame; types = Dict(:q => String))
    d = df[startswith.(df.arm, "ins_norel") .& startswith.(df.reference, "noins_norel"), :]
    order = hasproperty(pn, :order) ? pn.order : (x -> parse(Float64, x))
    d = d[sortperm(d.q, by = order), :]
    metric == :P25 && return hcat(DataFrame(x = d.q), DataFrame(P25_reduction(d)))
    DataFrame(x = d.q, y = 100 .* (1 .- d.lambda_ratio),
              # % reduction falls as the ratio rises, so the ratio's upper end gives the lower error bar
              lo = 100 .* (d.lambda_ratio_hi .- d.lambda_ratio),
              hi = 100 .* (d.lambda_ratio .- d.lambda_ratio_lo))
end

# metric = :hazard (% reduction in the annual hazard) or :P25 (%-point reduction in P25)
function fig_mortality_hazard_reduction(dir = VD_DATA_DIR; metric = :hazard)
    summs = [mort_hazard_summary(dir, pn; metric) for pn in MORT_PANELS]
    ymin = min(0.0, 1.08 * minimum(minimum(d.y .- d.lo) for d in summs))
    ymax = 1.08 * maximum(maximum(d.y .+ d.hi) for d in summs)
    ylab = metric == :P25 ? P25_REDUCTION_YLAB : "% reduction in annual\nbankruptcy hazard"
    panels = map(enumerate(zip(MORT_PANELS, summs))) do (k, (pn, d))
        labels = pn.labels === nothing ? d.x : pn.labels isa Function ? pn.labels.(d.x) : pn.labels
        # the baseline is named under its tick (a dashed line would cut through the bar)
        labels = [x == pn.baseline ? "$l\n(baseline)" : l for (x, l) in zip(d.x, labels)]
        n = nrow(d)
        p = bar(1:n, d.y; yerr = (d.lo, d.hi), bar_width = 0.7, color = :steelblue,
            linecolor = :black, label = "", title = pn.title, xlab = pn.xlab,
            ylab = k == 1 ? ylab : "",
            xticks = (1:n, labels), xlims = (0.5, n + 0.5), ylims = (ymin, ymax),
            titlefontsize = 14, guidefontsize = 12, tickfontsize = 10, titlelocation = :left)
        p
    end
    return plot(panels..., layout = (1, 3), size = (1350, 450), margin = 5Plots.mm,
                left_margin = 10Plots.mm, bottom_margin = 12Plots.mm)
end

fig_mortality_P25_reduction(dir = VD_DATA_DIR) = fig_mortality_hazard_reduction(dir; metric = :P25)

#####################################################################
### SI: P(bankrupt within 25 yr) with and without insurance (no risk aversion)
### across the high mortality event process, drawn as fig_bankruptcy_P25
### (same colours) and laid out as fig_mortality_sensitivity
#####################################################################
mort_bankruptcy_levels_file(pn) = "bankruptcy_$(pn.no_ra).csv"

const MORT_P25_GROUPS = [("ins_norel", "Insurance", :steelblue), ("noins_norel", "Nothing", :darkorange)]

function fig_mortality_bankruptcy_P25(dir = VD_DATA_DIR)
    tabs = [CSV.read(joinpath(dir, mort_bankruptcy_levels_file(pn)), DataFrame; types = Dict(:q => String))
            for pn in MORT_PANELS]
    ymax = 1.08 * maximum(maximum(t.P25_hi) for t in tabs)
    w = 0.7 / length(MORT_P25_GROUPS)
    panels = map(enumerate(zip(MORT_PANELS, tabs))) do (k, (pn, df))
        order = hasproperty(pn, :order) ? pn.order : (x -> parse(Float64, x))
        levels = sort(unique(df.q), by = order)
        labels = pn.labels === nothing ? levels : pn.labels isa Function ? pn.labels.(levels) : pn.labels
        labels = [x == pn.baseline ? "$l\n(baseline)" : l for (x, l) in zip(levels, labels)]
        n = length(levels)
        p = plot(title = pn.title, xlab = pn.xlab,
            ylab = k == 1 ? "Probability of bankruptcy\nover a 25 year period" : "",
            xticks = (1:n, labels), xlims = (0.5, n + 0.5), ylims = (0, ymax),
            legend = k == 1 ? :topleft : false,
            titlefontsize = 14, guidefontsize = 12, tickfontsize = 10, legendfontsize = 10,
            titlelocation = :left)
        for (g, (case, label, color)) in enumerate(MORT_P25_GROUPS)
            d = df[startswith.(df.case, case * "_q"), :]
            d = d[indexin(levels, d.q), :]
            x = (1:n) .+ (g - (length(MORT_P25_GROUPS) + 1) / 2) * w
            bar!(p, x, d.P25; bar_width = w, color = color, label = label,
                 yerr = (d.P25 .- d.P25_lo, d.P25_hi .- d.P25), linecolor = :black)
        end
        p
    end
    return plot(panels..., layout = (1, 3), size = (1350, 450), margin = 5Plots.mm,
                left_margin = 10Plots.mm, bottom_margin = 12Plots.mm)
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
    ("main_P25_reduction",     fig_P25_reduction,    ["bankruptcy_variable_strike_no_RA_contrasts.csv"]),
    ("main_P25_ins_added_to_relief",  fig_P25_ins_added_to_relief,  ["bankruptcy_variable_strike_no_RA_contrasts.csv"]),
    ("main_P100_ins_added_to_relief", fig_P100_ins_added_to_relief, ["bankruptcy_variable_strike_no_RA_contrasts.csv"]),
    ("main_ce_gain",           fig_ce_gain,
        ["value_diffs/$(a).csv" for (_, a) in CE_GAIN_PANELS]),
    ("main_sensitivity",       fig_sensitivity,
        ["value_diffs/$(getfield(pn, s)).csv" for pn in SENS_PANELS for s in (:ra, :no_ra)]),
    ("si_mortality_sensitivity", fig_mortality_sensitivity,
        ["value_diffs/$(getfield(pn, s)).csv" for pn in MORT_PANELS for s in (:ra, :no_ra)]),
    ("si_mortality_hazard_reduction", fig_mortality_hazard_reduction,
        [mort_bankruptcy_file(pn) for pn in MORT_PANELS]),
    ("si_mortality_P25_reduction", fig_mortality_P25_reduction,
        [mort_bankruptcy_file(pn) for pn in MORT_PANELS]),
    ("si_mortality_bankruptcy_P25", fig_mortality_bankruptcy_P25,
        [mort_bankruptcy_levels_file(pn) for pn in MORT_PANELS]),
    ("main_index_f1",          fig_index_f1,
        ["value_diffs/index_RA.csv", "value_diffs/index_no_RA.csv", "bankruptcy_index_no_RA_contrasts.csv"]),
]
