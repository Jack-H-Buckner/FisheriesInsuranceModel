#####################################################################
#####################################################################
### Bankruptcy rates: insurance vs disaster relief vs neither.
###
### Reads the per trajectory part tables written by run_bankruptcy.jl
### (one or more per life history x case), pairs the arms of each life
### history on the trajectory id, and writes
###   manuscript/bankruptcy_<analysis>.csv            one row per LH x arm
###   manuscript/bankruptcy_<analysis>_contrasts.csv  paired differences
###
### Usage (wherever the parts are; seconds, no model loaded):
###   julia src/merge_bankruptcy_V2.jl [--analysis=variable_strike_no_RA | index_no_RA | mortality_prob_no_RA | ...]
###         [--quick] [--B=2000] [--boot_seed=456] [--outdir=DIR]
###   --quick reads parts_quick/ and writes next to it, never to manuscript/.
###
### Estimates, per arm (trajectory i is the same stock and mortality path
### in every arm, see bankruptcy_V2.jl):
###   P_H     share of trajectories bankrupt within H years, H = 10, 25, 50,
###           100 (those <= T). Every trajectory is followed to T or to
###           bankruptcy, so for H <= T this is an exact proportion: no
###           constant hazard assumption. The headline number.
###   lambda  Poisson MLE hazard, bankruptcies / solvent firm years. With T
###           long enough that most firms fail, 1/lambda is the mean time to
###           bankruptcy, i.e. the bankruptcy rate in a fishery where failed
###           firms are replaced by new entrants with no savings.
###   P10_hazard = 1 - exp(-10 lambda), the Table 4 statistic, kept for
###           continuity; compare with P_10 to see what the constant hazard
###           assumption does.
### Contrasts, per life history: insurance - neither, relief - neither,
### insurance - relief, insurance + relief - neither, insurance + relief -
### relief (the value of insurance when relief is also available), as
### differences in P_H, ratios of P_H (P<H>_ratio) and ratios of lambda. For an
### index analysis: each contract design (ins_norel_q<pr>_<re>) - the
### uninsured baseline (noins_norel_q1.0_1.0).
### Sweep analyses (mortality_prob_no_RA, mortality_severity_no_RA,
### mortality_persistence_no_RA, ...; arms <case>_q<v>, run_bankruptcy.jl
### --design=<v>): each sweep value is its own group, since its stock and
### mortality paths differ from the other values'. The arms of one value
### are paired, the contrasts above are taken within it (e.g.
### ins_norel_q<v> - noins_norel_q<v>), and both tables get a `q` column.
### 95% intervals: percentile bootstrap over trajectory ids, resampling an
### id in all arms at once, so the common random numbers are kept and the
### intervals on the contrasts are not inflated by shared variation.
### Jack H. Buckner, Oregon State University, 2026
#####################################################################
#####################################################################

using Random, Statistics, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const CASE_ORDER = ["ins_norel", "noins_rel", "noins_norel", "ins_rel"]
const CONTRASTS = [("ins_norel", "noins_norel"), ("noins_rel", "noins_norel"), ("ins_norel", "noins_rel"),
                   ("ins_rel", "noins_norel"), ("ins_rel", "noins_rel")]
const META = ["analysis", "lh", "case", "seed", "T", "burnin", "savings", "Nkappa", "Neta", "Nquad"]
const HORIZONS = [10, 25, 50, 100]

function parse_merge_args(args)
    o = Dict{Symbol,Any}(:analysis => "variable_strike_no_RA", :quick => false,
                         :B => 2000, :boot_seed => 456, :outdir => nothing)
    for a in args
        if a == "--quick"; o[:quick] = true; continue; end
        m = match(r"^--(\w+)=(.*)$", a)
        (m === nothing || !haskey(o, Symbol(m[1]))) && error("unknown option $a")
        k = Symbol(m[1])
        o[k] = k in (:B, :boot_seed) ? parse(Int, m[2]) : String(m[2])
    end
    return o
end

#####################################################################
### Reading the parts
#####################################################################

# All parts of one analysis -> Dict (lh, case) => (meta, traj, t, event, IM0, logb0, mean_eta)
function read_parts(dir)
    isdir(dir) || error("no parts directory $dir; run runs/bankruptcy_no_RA.sh (or run_bankruptcy.jl) first")
    files = sort(filter(f -> endswith(f, ".csv"), readdir(dir; join = true)))
    isempty(files) && error("no part tables in $dir")
    arms = Dict{Tuple{String,String},Any}()
    for f in files
        lines = filter(!isempty, readlines(f))
        length(lines) < 2 && (println("skipping empty part ", basename(f)); continue)
        hdr = split(lines[1], ",")
        col(name) = (i = findfirst(==(name), hdr); i === nothing ? error("$f has no column $name") : i)
        rows = [split(l, ",") for l in lines[2:end]]
        meta = Dict(k => rows[1][col(k)] for k in META)
        all(r -> all(r[col(k)] == meta[k] for k in META), rows) || error("$f mixes settings across rows")
        key = (meta["lh"], meta["case"])
        a = get!(arms, key) do
            (meta = meta, traj = Int[], t = Int[], event = Bool[], IM0 = Int[], logb0 = Float64[], mean_eta = Float64[])
        end
        a.meta == meta || error("chunks of $key were run with different settings: $(basename(f))")
        append!(a.traj, parse.(Int, getindex.(rows, col("traj"))))
        append!(a.t, parse.(Int, getindex.(rows, col("t"))))
        append!(a.event, parse.(Int, getindex.(rows, col("event"))) .== 1)
        append!(a.IM0, parse.(Int, getindex.(rows, col("IM0"))))
        append!(a.logb0, parse.(Float64, getindex.(rows, col("logb0"))))
        append!(a.mean_eta, parse.(Float64, getindex.(rows, col("mean_eta"))))
    end
    for (key, a) in arms
        allunique(a.traj) || error("$key has duplicate trajectory ids: overlapping --start chunks")
    end
    return arms
end

# Sweep value of an arm of a sweep analysis: "<case>_q<v>" -> "_q<v>"; "" for an arm
# without one and for every arm of an index analysis (its designs share one group).
function sweep_suffix(case, is_index)
    is_index && return ""
    m = match(r"^(?:ins|noins)_(?:rel|norel)(_q.+)$", case)
    return m === nothing ? "" : String(m[1])
end

# Cases of one life history in table order: the fixed cases (with the group's sweep
# suffix `sfx`) first, then any others (the index designs, <case>_q<pr>_<re>, see
# run_bankruptcy.jl) sorted by name.
function lh_cases(arms, lh; sfx = "")
    present = [c for (l, c) in keys(arms) if l == lh]
    fixed = [c * sfx for c in CASE_ORDER if c * sfx in present]
    return vcat(fixed, sort(setdiff(present, fixed)))
end

# Contrasts among `cases`: the fixed ones (within the sweep value `sfx`), plus for an
# index analysis every insured design against the uninsured baseline (noins_norel_q...,
# one per analysis).
function lh_contrasts(cases; sfx = "")
    out = [(a * sfx, b * sfx) for (a, b) in CONTRASTS if a * sfx in cases && b * sfx in cases]
    isempty(sfx) || return out
    refs = filter(c -> startswith(c, "noins_norel_q"), cases)
    length(refs) > 1 && error("more than one uninsured index baseline: $refs")
    if length(refs) == 1
        append!(out, [(c, refs[1]) for c in cases if startswith(c, "ins_norel_q")])
    end
    return out
end

# The arms of one life history, restricted to the ids present in every arm and
# put in the same id order. Checks that they were run alike and started alike.
function align_arms(arms, lh; sfx = "")
    cases = lh_cases(arms, lh; sfx = sfx)
    ref = arms[(lh, cases[1])]
    for c in cases[2:end], k in ("seed", "T", "burnin", "savings", "analysis")
        arms[(lh, c)].meta[k] == ref.meta[k] ||
            error("$lh: $c has $k = $(arms[(lh, c)].meta[k]) but $(cases[1]) has $(ref.meta[k]); the arms cannot be paired")
    end
    ids = sort(collect(reduce(intersect, [Set(arms[(lh, c)].traj) for c in cases])))
    for c in cases
        n = length(arms[(lh, c)].traj)
        n > length(ids) && println("note: $lh $c has $(n - length(ids)) trajectories not in every arm; they are left out")
    end
    out = Dict{String,Any}()
    for c in cases
        a = arms[(lh, c)]
        pos = Dict(i => k for (k, i) in enumerate(a.traj))
        o = [pos[i] for i in ids]
        out[c] = (t = a.t[o], event = a.event[o], IM0 = a.IM0[o], logb0 = a.logb0[o], mean_eta = a.mean_eta[o])
    end
    # common random numbers: every arm must start trajectory i in the same state
    for c in cases[2:end]
        out[c].IM0 == out[cases[1]].IM0 && maximum(abs.(out[c].logb0 .- out[cases[1]].logb0); init = 0.0) < 1e-10 ||
            error("$lh: $c and $(cases[1]) start trajectories in different states; were they run with the same model version and seed?")
    end
    return cases, ids, out, ref.meta
end

#####################################################################
### Statistics
#####################################################################

hazard(t, ev) = sum(t) > 0 ? sum(ev) / sum(t) : NaN
p_within(t, ev, H) = mean(ev .& (t .<= H))
qci(v) = (u = filter(isfinite, v); isempty(u) ? (NaN, NaN) : Tuple(quantile(u, [0.025, 0.975])))

function lh_tables(lh, cases, ids, A, meta, B, boot_seed; sfx = "")
    T = parse(Int, meta["T"])
    Hs = filter(<=(T), HORIZONS)
    N = length(ids)
    contrasts = lh_contrasts(cases; sfx = sfx)
    # sweep analyses only: the sweep value, so the tables of other analyses are unchanged
    qcol = isempty(sfx) ? Pair{String,Any}[] : Pair{String,Any}["q" => sfx[3:end]]

    est(c, idx) = (λ = hazard(A[c].t[idx], A[c].event[idx]),
                   P = [p_within(A[c].t[idx], A[c].event[idx], H) for H in Hs])
    point = Dict(c => est(c, 1:N) for c in cases)

    rng = Random.Xoshiro(boot_seed)
    bλ = Dict(c => zeros(B) for c in cases)
    bP = Dict(c => zeros(B, length(Hs)) for c in cases)
    for b in 1:B
        idx = rand(rng, 1:N, N) # the same ids in every arm: paired
        for c in cases
            e = est(c, idx); bλ[c][b] = e.λ; bP[c][b, :] .= e.P
        end
    end

    arm_rows = map(cases) do c
        λ = point[c].λ; λlo, λhi = qci(bλ[c])
        row = Pair{String,Any}["analysis" => meta["analysis"], "lh" => lh, qcol..., "case" => c, "N" => N,
               "events" => count(A[c].event), "exposure" => sum(A[c].t),
               "lambda" => λ, "lambda_lo" => λlo, "lambda_hi" => λhi,
               "P10_hazard" => 1 - exp(-10λ), "P10_hazard_lo" => 1 - exp(-10λlo), "P10_hazard_hi" => 1 - exp(-10λhi)]
        for (j, H) in enumerate(Hs)
            lo, hi = qci(bP[c][:, j])
            append!(row, ["P$H" => point[c].P[j], "P$(H)_lo" => lo, "P$(H)_hi" => hi])
        end
        append!(row, ["mean_eta" => mean(A[c].mean_eta), "T" => T, "burnin" => meta["burnin"],
                      "seed" => meta["seed"], "savings" => meta["savings"], "B" => B])
        row
    end

    contrast_rows = map(contrasts) do (a, b)
        r = point[a].λ / point[b].λ
        rlo, rhi = qci(log.(bλ[a] ./ bλ[b])) # 0 events in a resample -> non finite, dropped
        row = Pair{String,Any}["analysis" => meta["analysis"], "lh" => lh, qcol..., "arm" => a, "reference" => b, "N" => N,
               "lambda_ratio" => r, "lambda_ratio_lo" => exp(rlo), "lambda_ratio_hi" => exp(rhi)]
        for (j, H) in enumerate(Hs)
            lo, hi = qci(bP[a][:, j] .- bP[b][:, j])
            append!(row, ["P$(H)_diff" => point[a].P[j] - point[b].P[j], "P$(H)_diff_lo" => lo, "P$(H)_diff_hi" => hi])
        end
        # P_H ratio (arm / reference; 1 - ratio is the proportional reduction), interval on
        # the log scale as for lambda; resamples with no reference bankruptcies are dropped
        for (j, H) in enumerate(Hs)
            rlo, rhi = qci(log.(bP[a][:, j] ./ bP[b][:, j]))
            append!(row, ["P$(H)_ratio" => point[a].P[j] / point[b].P[j],
                          "P$(H)_ratio_lo" => exp(rlo), "P$(H)_ratio_hi" => exp(rhi)])
        end
        # discordant pairs: how often one arm fails within T and the other does not
        append!(row, ["only_arm_bankrupt" => count(A[a].event .& .!A[b].event),
                      "only_reference_bankrupt" => count(A[b].event .& .!A[a].event)])
        row
    end
    return arm_rows, contrast_rows
end

#####################################################################
### Output
#####################################################################

fmtv(v::AbstractFloat) = isfinite(v) ? @sprintf("%.6g", v) : "NaN"
fmtv(v) = string(v)

function write_rows(path, rows)
    isempty(rows) && return
    hdr = first.(rows[1])
    all(r -> first.(r) == hdr, rows) || error("rows of $path have different columns (different T across life histories?)")
    open(path, "w") do io
        println(io, join(hdr, ","))
        foreach(r -> println(io, join(fmtv.(last.(r)), ",")), rows)
    end
end

getv(row, k) = last(row[findfirst(p -> first(p) == k, row)])
ci(row, k) = @sprintf("%.3f (%.3f, %.3f)", getv(row, k), getv(row, k * "_lo"), getv(row, k * "_hi"))

function main(args)
    o = parse_merge_args(args)
    base = joinpath(ROOT, "results", "V2", "bankruptcy", o[:analysis])
    arms = read_parts(joinpath(base, o[:quick] ? "parts_quick" : "parts"))
    outdir = o[:outdir] !== nothing ? o[:outdir] : o[:quick] ? base : joinpath(ROOT, "manuscript")
    stem = joinpath(outdir, "bankruptcy_" * o[:analysis] * (o[:quick] ? "_quick" : ""))

    # groups whose arms are paired: one per life history, and per sweep value in a sweep
    # analysis (its values have different stock and mortality paths, so cannot be paired)
    is_index = startswith(o[:analysis], "index")
    groups = sort(unique([(lh, sweep_suffix(c, is_index)) for (lh, c) in keys(arms)]);
                  by = g -> (g[1], something(tryparse(Float64, replace(g[2], r"^_q" => "")), -Inf), g[2]))
    arm_rows = Any[]; con_rows = Any[]
    for (lh, sfx) in groups
        garms = filter(kv -> kv[1][1] == lh && sweep_suffix(kv[1][2], is_index) == sfx, arms)
        cases, ids, A, meta = align_arms(garms, lh; sfx = sfx)
        a, c = lh_tables(lh, cases, ids, A, meta, o[:B], o[:boot_seed]; sfx = sfx)
        append!(arm_rows, a); append!(con_rows, c)
    end
    mkpath(outdir)
    write_rows(stem * ".csv", arm_rows)
    write_rows(stem * "_contrasts.csv", con_rows)

    o[:quick] && println("QUICK PARTS - plumbing check, not a result")
    H = any(r -> any(p -> first(p) == "P50", r), arm_rows) ? "P50" :
        any(r -> any(p -> first(p) == "P25", r), arm_rows) ? "P25" : "P10"
    println(rpad("life history", 18), rpad("arm", 24), lpad("N", 6), lpad("events", 8),
            lpad("P10", 26), lpad(H, 26), lpad("λ", 26))
    for r in arm_rows
        println(rpad(getv(r, "lh"), 18), rpad(getv(r, "case"), 24), lpad(getv(r, "N"), 6),
                lpad(getv(r, "events"), 8), lpad(ci(r, "P10"), 26), lpad(ci(r, H), 26), lpad(ci(r, "lambda"), 26))
    end
    println()
    println(rpad("life history", 18), rpad("contrast", 46), lpad("ΔP10", 26), lpad("Δ" * H, 26), lpad("λ ratio", 26))
    for r in con_rows
        println(rpad(getv(r, "lh"), 18), rpad(getv(r, "arm") * " - " * getv(r, "reference"), 46),
                lpad(ci(r, "P10_diff"), 26), lpad(ci(r, H * "_diff"), 26), lpad(ci(r, "lambda_ratio"), 26))
    end
    println("\nwrote ", stem, ".csv and ", stem, "_contrasts.csv")
    return 0
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit(main(ARGS))
end
