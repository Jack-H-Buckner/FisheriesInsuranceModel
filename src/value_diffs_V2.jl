#####################################################################
#####################################################################
### Welfare gain from insurance (and relief) in the V2 solves: the %
### change in certainty equivalent (CE) consumption between two arms
### of an analysis (src/run_scenario.jl output), at fixed savings,
### averaged over stationary stock states. The V2 version of
### `value_diffs` in analysis.jl.
###
### Used by src/run_value_diffs_V2.jl; generic, no top level work.
###
### Method
###   The value functions are read straight from sol.jld2 (`Vfun`), not
###   through a rebuilt problem, so the arms need not share a model
###   file: the discrete layout is read from the number of discrete
###   levels (4 = (:Ib,:IM), model.jl / model_index.jl; 8 =
###   (:Ib,:ID,:IM), model_with_relief.jl, see state_encoding.jl), and
###   relief, non-relief and index solves are compared in one session.
###   With relief the disaster flag ID is simulated along the stock
###   path with `relief` (disaster_relief.jl), as the model's F does:
###   a high mortality year always leaves a declaration, and a standing
###   declaration is paid and cleared with probability pR each year. So
###   ID = 1 in every high mortality state AND in the typical mortality
###   years after an event while relief is still pending (setting
###   ID = IM, as bankruptcy_V2.jl's start_state does, misses the
###   latter and understates the value of relief). ID is exogenous for
###   a solvent firm, so it is drawn from its own random stream and the
###   stock path is the same for every arm.
###
###   For headroom h = savings - s̄ and stock state x,
###       CE(h, x) = κ solving utility(κ) = (1-δ) V([disc, log h, x])
###   and the gain of `arm` over `reference` is
###       100 * (mean_x CE_arm - mean_x CE_ref) / mean_x CE_ref
###   (the V1 definition: a ratio of means over the stationary states).
###
### Differences from V1 value_diffs
###   - the CE inverts utility() exactly (V1 dropped the -1 below, which
###     is wrong whenever γ != 0, i.e. in every risk averse run);
###   - δ is p.δ (V1 hard coded 0.95);
###   - the stationary states drop a burn in.
### Jack H. Buckner, Oregon State University, 2026
#####################################################################
#####################################################################

using Statistics, Random
@isdefined(relief) || include(joinpath(@__DIR__, "disaster_relief.jl"))

const VALUE_DIFFS_V2_DEFAULTS = (
    headrooms = [0.25, 0.5, 1.0, 2.0, 3.5], # savings - s̄, as V1's st_vals .+ p.s̄
    T         = 2500, # population model years simulated for the stationary states
    burnin    = 500,  # of which dropped
    seed      = 123,
)

"""
    load_value_function(path) -> Vfun

The value function saved by `save_solution` in a run_scenario.jl solve.
"""
function load_value_function(path)
    isfile(path) || error("no solution at $path")
    return ValueFunctionIterations.JLD2.load(path, "Vfun")
end

"""
    solvent_disc(Vfun; IM, ID = 0)

Discrete index of a solvent state in the layout `Vfun` was solved with: 4 levels
`(:Ib,:IM)` or 8 levels `(:Ib,:ID,:IM)` (state_encoding.jl), independent of the
layout loaded in this session.
"""
function solvent_disc(Vfun; IM::Integer, ID::Integer = 0)
    n = length(Vfun.Bslines)
    if n == 4
        ID == 0 || throw(ArgumentError("ID = $ID, but the value function has no relief layout (4 discrete levels)"))
        return 1 + 2IM
    elseif n == 8
        return 1 + 2ID + 4IM
    end
    error("value function has $n discrete levels; expected 4 (:Ib,:IM) or 8 (:Ib,:ID,:IM)")
end
has_relief_layout(Vfun) = length(Vfun.Bslines) == 8

"""
    ce_consumption(V, δ, γ)

Constant consumption κ with utility(κ) = (1-δ) V: the exact inverse of `utility`
(income_model.jl). `inverse_utility` alone omits the +1 that `utility` adds, hence
the -1 (as `certainty_equivalent_income` in natural_capital.jl). NaN where the
value lies outside the range of utility (only possible with γ > 1).
"""
function ce_consumption(V, δ, γ)
    base = ((1 - δ) * V - 1) * (1 - γ) + 1
    base > 0 || return NaN
    return base^(1 / (1 - γ))
end

"""
    stationary_stock_states(p; T, burnin, seed, pR = nothing) -> 4 x (T-burnin) matrix

(log stock, Δ log stock, mortality state 1|2, disaster flag ID) from a `T` year
population trajectory under the harvest rule, burn in dropped.

ID follows `relief` (disaster_relief.jl) along the mortality path with relief
probability `pR` (parameters/V2/disaster_relief.jl), from its own random stream
(seeded by `seed`), so the stock rows do not depend on `pR`. With `pR = nothing`
the ID row is NaN, and relief value functions cannot be evaluated on the states.
"""
function stationary_stock_states(p; T::Int = VALUE_DIFFS_V2_DEFAULTS.T,
                                 burnin::Int = VALUE_DIFFS_V2_DEFAULTS.burnin,
                                 seed = VALUE_DIFFS_V2_DEFAULTS.seed, pR = nothing)
    burnin < T || throw(ArgumentError("burnin $burnin must be below T $T"))
    states, = simulate_trajectory(p, T; seed = seed)
    ID = fill(NaN, T + 1)
    if pR !== nothing
        rng = Random.Xoshiro(hash((seed, :relief)))
        prel = (pR = pR, Relief = 0.0) # only the declaration status is needed
        ID[1] = round(Int, states[3, 1]) - 1
        for t in 1:T
            IM_next = round(Int, states[3, t+1]) - 1
            ID[t+1], _ = relief(round(Int, ID[t]), IM_next, rand(rng), prel)
        end
    end
    return vcat(states, ID')[:, (burnin + 2):end] # column 1 is the initial state
end

"""
    pending_relief_share(states)

Share of typical mortality states with a declaration standing (relief still to
come): the states where ID differs from IM.
"""
function pending_relief_share(states)
    typical = states[3, :] .== 1
    return any(typical) ? mean(states[4, typical] .== 1) : NaN
end

"""
    frac_out_of_grid(Vfun, states)

Share of stock states outside the solve's log stock or Δ log stock grid; the value
function extrapolates flat there.
"""
function frac_out_of_grid(Vfun, states)
    _, bg, Δbg = Vfun.Bslines[1].grid # rows 3:4 of states (mortality, ID) are discrete
    out = [!(first(bg) <= x[1] <= last(bg)) || !(first(Δbg) <= x[2] <= last(Δbg)) for x in eachcol(states)]
    return mean(out)
end

"""
    mean_ce(Vfun, p, headroom, states)

Mean CE consumption over the stock states (columns of `states`) of a solvent firm
with savings - s̄ = `headroom`.
"""
function mean_ce(Vfun, p, headroom, states)
    headroom > 0 || throw(ArgumentError("headroom must be positive, got $headroom"))
    relief = has_relief_layout(Vfun)
    relief && any(isnan, view(states, 4, :)) &&
        error("relief value function, but the states carry no disaster flag: pass pR to stationary_stock_states")
    ces = map(eachcol(states)) do x
        IM = round(Int, x[3]) - 1
        disc = solvent_disc(Vfun; IM = IM, ID = relief ? round(Int, x[4]) : 0)
        ce_consumption(Vfun([disc, log(headroom), x[1], x[2]]), p.δ, p.γ)
    end
    any(isnan, ces) && @warn "CE undefined at $(count(isnan, ces)) of $(length(ces)) states (headroom $headroom); they are left out"
    return mean(filter(!isnan, ces))
end

"""
    ce_gain(arm_V, ref_V, p, states; headrooms)

One NamedTuple per headroom: `(headroom, savings, CE_arm, CE_ref, pct_gain)`.
"""
function ce_gain(arm_V, ref_V, p, states; headrooms = VALUE_DIFFS_V2_DEFAULTS.headrooms)
    map(headrooms) do h
        ca = mean_ce(arm_V, p, h, states)
        cr = mean_ce(ref_V, p, h, states)
        (headroom = h, savings = h + p.s̄, CE_arm = ca, CE_ref = cr, pct_gain = 100 * (ca - cr) / cr)
    end
end

#####################################################################
### Which arms to compare
#####################################################################

# (arm, reference); the same contrasts as merge_bankruptcy_V2.jl, plus ins_rel - noins_rel
const VALUE_DIFF_CONTRASTS = [("ins_norel", "noins_norel"), ("ins_rel", "noins_rel"),
                              ("noins_rel", "noins_norel"), ("ins_norel", "noins_rel")]
# without insurance every index design solves the same problem: one baseline (runs/index.sh)
const INDEX_BASELINE_Q = "1.0_1.0"

"""
    parse_solve_dir(name) -> (lh, case, q) or nothing

`<LH>_<ins|noins>_<rel|norel>[_q<args>]` -> e.g. ("RA_long", "ins_norel", "0.05");
q is "" without analysis arguments.
"""
function parse_solve_dir(name)
    m = match(r"^(.+)_((?:ins|noins)_(?:rel|norel))(?:_q(.+))?$", name)
    m === nothing && return nothing
    return (lh = String(m[1]), case = String(m[2]), q = m[3] === nothing ? "" : String(m[3]))
end

"""
    arm_pairs(analysis_dir, analysis; lhs = nothing)

The contrasts available among the solves in `analysis_dir` (folders with a
sol.jld2). Returns NamedTuples `(lh, q, arm, reference, arm_dir, ref_dir)`, where
`q` is the analysis arguments the parameters must be built with. Arms are paired
within a life history and q, except for index analyses, where every insured design
is compared with the one uninsured baseline. Missing arms are skipped with a note.
"""
function arm_pairs(analysis_dir, analysis; lhs = nothing)
    isdir(analysis_dir) || error("no analysis directory $analysis_dir")
    solves = Dict{Tuple{String,String,String},String}()
    for d in readdir(analysis_dir)
        k = parse_solve_dir(d)
        k === nothing && continue
        isfile(joinpath(analysis_dir, d, "sol.jld2")) || (println("note: $d has no sol.jld2; skipped"); continue)
        lhs === nothing || k.lh in lhs || continue
        solves[(k.lh, k.case, k.q)] = joinpath(analysis_dir, d)
    end
    isempty(solves) && error("no solves found in $analysis_dir")

    pairs = NamedTuple[]
    groups = sort(unique([(lh, q) for (lh, _, q) in keys(solves)]))
    if startswith(analysis, "index")
        for (lh, q) in groups
            haskey(solves, (lh, "ins_norel", q)) || continue
            ref = (lh, "noins_norel", INDEX_BASELINE_Q)
            if !haskey(solves, ref)
                println("note: $lh has no uninsured baseline noins_norel_q$INDEX_BASELINE_Q; design q$q skipped")
                continue
            end
            push!(pairs, (lh = lh, q = q, arm = "ins_norel", reference = "noins_norel",
                          arm_dir = solves[(lh, "ins_norel", q)], ref_dir = solves[ref]))
        end
    else
        for (lh, q) in groups, (a, r) in VALUE_DIFF_CONTRASTS
            if haskey(solves, (lh, a, q)) && haskey(solves, (lh, r, q))
                push!(pairs, (lh = lh, q = q, arm = a, reference = r,
                              arm_dir = solves[(lh, a, q)], ref_dir = solves[(lh, r, q)]))
            elseif a == "ins_norel" && r == "noins_norel"
                println("note: $lh q='$q' lacks $(haskey(solves, (lh, a, q)) ? r : a); the main contrast is skipped")
            end
        end
    end
    return pairs
end
