#####################################################################
#####################################################################
### Time to bankruptcy under the optimal policy of a solved V2
### scenario (src/run_scenario.jl), for the bankruptcy comparison
### insurance vs disaster relief vs neither.
###
### Used by src/run_bankruptcy.jl, one process per (life history,
### case): the relief model and the base model define different
### DISCRETE_FLAGS, so they cannot be loaded in one session. The
### including script loads the model, the parameters and the solved
### problem first; everything here is generic over the two models.
###
### Method
###   Each trajectory starts from a stationary stock state (a burn in
###   of the population model) with savings 0, solvent and, with relief,
###   a declared disaster iff the stock is in the high mortality state.
###   Each period the action is the argmax of the Bellman equation
###   (ENPV on the solved value function) and the next state is the
###   solved problem's own F, so the premiums, strike, relief and the
###   bankruptcy rule are exactly those of the solve. A trajectory stops
###   at its first bankruptcy or at T.
###
### Common random numbers
###   Trajectory i draws its burn in and its shocks from seeds that are a
###   function of (seed, i) only, and every period consumes exactly one
###   normal and two uniforms (the second uniform is the relief draw,
###   ignored without relief). Harvest follows the profit maximizing
###   effort rule, which does not depend on savings, so trajectory i has
###   the SAME stock and mortality path in every arm: the arms differ only
###   through insurance or relief. merge_bankruptcy_V2.jl pairs the arms
###   on the trajectory id.
### Jack H. Buckner, Oregon State University, 2026
#####################################################################
#####################################################################

using Random, Printf

const BANKRUPTCY_V2_DEFAULTS = (
    N       = 5000,  # trajectories per arm
    T       = 250,   # periods per trajectory (censoring horizon)
    burnin  = 250,   # population model years before the financial simulation
    seed    = 123,
    savings = 0.0,   # savings at the start of each trajectory
)

# Seeds for the two streams of trajectory i. Hashing avoids the correlation
# between adjacent seeds that seed + i would leave.
burnin_seed(seed, i) = hash((seed, i, :burnin))
shock_seed(seed, i)  = hash((seed, i, :shocks))

# Bankrupt discrete states have an even index in both layouts (state_encoding.jl).
is_bankrupt(s) = iseven(round(Int, s[1]))
# has_relief and encode_state are in state_encoding.jl

"""
    start_state(p, i; seed, burnin, savings) -> s0

Initial state of trajectory `i`, in the model's convention
`[disc, log(savings - s̄), log stock, Δ log stock]`. The stock state is the end
of a `burnin` year population trajectory. With relief the disaster flag starts
equal to the mortality flag: under `relief` (disaster_relief.jl) a high mortality
year always leaves a disaster declared.
"""
function start_state(p, i; seed, burnin, savings)
    savings > p.s̄ || throw(ArgumentError("savings $savings is at or below the borrowing floor s̄ = $(p.s̄)"))
    states, = simulate_trajectory(p, burnin; seed = burnin_seed(seed, i))
    logb, Δlogb, M = states[:, end]
    IM = round(Int, M) - 1
    disc = encode_state(0, has_relief() ? IM : 0, IM)
    return Float64[disc, log(savings - p.s̄), logb, Δlogb]
end

"""
    policy_step(prob, s, rng) -> (s_next, κ, η)

One period under the optimal policy: the Bellman argmax at `s`, then the solved
problem's state update `prob.F` at a single draw of the shocks. Always draws one
normal and two uniforms from `rng`.
"""
function policy_step(prob, s, rng)
    p = prob.p
    ε  = p.σ_R * randn(rng)  # recruitment deviation
    um = rand(rng)           # mortality transition (sample_markov_chain)
    ur = rand(rng)           # relief payment, paid when p.pR > ur
    Xi = has_relief() ? [p.μZ, p.μ_P, p.μ_Ce, ε, um, ur] :
                        [p.μZ, p.μ_P, p.μ_Ce, ε, um]
    _, u = ValueFunctionIterations.ENPV(s, prob.u, prob.X, prob.R, prob.F, p, prob.δ, prob.V)
    return prob.F(s, u, Xi, p), u[1], u[2]
end

"""
    time_to_bankruptcy(prob, s0, rng, T; record = false)

Simulate from `s0` until the first bankruptcy or `T` periods. Returns
`(t, event, mean_κ, mean_η)`: `t` is the period in which the firm went bankrupt
(1..T), or `T` if it never did (censored); `mean_κ`, `mean_η` are the average
consumption and premium spending while solvent. With `record = true` also returns
the path of states (4 x (t+1)).
"""
function time_to_bankruptcy(prob, s0, rng, T::Int; record::Bool = false)
    s = s0
    path = record ? [copy(s0)] : nothing
    sκ = 0.0; sη = 0.0
    for t in 1:T
        s, κ, η = policy_step(prob, s, rng)
        sκ += κ; sη += η
        record && push!(path, copy(s))
        if is_bankrupt(s)
            return (t = t, event = true, mean_κ = sκ/t, mean_η = sη/t,
                    path = record ? reduce(hcat, path) : nothing)
        end
    end
    return (t = T, event = false, mean_κ = sκ/T, mean_η = sη/T,
            path = record ? reduce(hcat, path) : nothing)
end

"""
    simulate_arm(prob; ids, T, burnin, seed, savings, verbose = true)

Time to bankruptcy for each trajectory id in `ids`, threaded over trajectories.
Each trajectory's result depends only on (seed, id), not on the thread count or
on which other ids are in the job, so an arm can be split into chunks freely.
Returns a NamedTuple of vectors, one entry per id.
"""
function simulate_arm(prob; ids, T::Int, burnin::Int, seed, savings, verbose::Bool = true)
    n = length(ids)
    t_out   = zeros(Int, n)
    event   = zeros(Bool, n) # Vector{Bool}, not a BitVector: safe to write from several threads
    IM0     = zeros(Int, n)
    logb0   = zeros(n);  Δlogb0 = zeros(n)
    mean_κ  = zeros(n);  mean_η = zeros(n)

    done = Threads.Atomic{Int}(0)
    every = max(1, n ÷ 20)
    t0 = time()
    Threads.@threads for k in 1:n
        i = ids[k]
        s0 = start_state(prob.p, i; seed = seed, burnin = burnin, savings = savings)
        rng = Random.Xoshiro(shock_seed(seed, i))
        r = time_to_bankruptcy(prob, s0, rng, T)
        t_out[k] = r.t; event[k] = r.event
        IM0[k] = last(decode_discrete(s0[1])); logb0[k] = s0[3]; Δlogb0[k] = s0[4]
        mean_κ[k] = r.mean_κ; mean_η[k] = r.mean_η
        d = Threads.atomic_add!(done, 1) + 1
        if verbose && d % every == 0
            @printf("  %6d / %d trajectories, %d bankrupt so far, %.1f min\n",
                    d, n, count(event), (time() - t0)/60)
            flush(stdout)
        end
    end
    return (traj = collect(ids), t = t_out, event = event, IM0 = IM0,
            logb0 = logb0, dlogb0 = Δlogb0, mean_kappa = mean_κ, mean_eta = mean_η)
end

"""
    write_part(path, res, meta)

One row per trajectory: the `meta` columns (the same on every row, so a part is
self describing and the merge can check that the arms it pairs were run alike),
then the per trajectory results.
"""
function write_part(path, res, meta::NamedTuple)
    mkpath(dirname(path))
    cols = (:traj, :t, :event, :IM0, :logb0, :dlogb0, :mean_kappa, :mean_eta)
    tmp = path * ".tmp"
    open(tmp, "w") do io
        println(io, join(vcat(collect(string.(keys(meta))), collect(string.(cols))), ","))
        mvals = join(string.(values(meta)), ",")
        for k in eachindex(res.traj)
            vals = (res.traj[k], res.t[k], Int(res.event[k]), res.IM0[k],
                    repr(res.logb0[k]), repr(res.dlogb0[k]),
                    repr(res.mean_kappa[k]), repr(res.mean_eta[k]))
            println(io, mvals, ",", join(vals, ","))
        end
    end
    mv(tmp, path; force = true) # a job killed mid write leaves no half part behind
    return path
end
