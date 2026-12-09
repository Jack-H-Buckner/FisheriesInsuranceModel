using ComponentArrays          # ComponentArray, ComponentArrays.valkeys (set_index_T, recursive_nt)
using LinearAlgebra            # kron, nullspace, I (joint_transition, stationary_distribution)
using ValueFunctionIterations  # sample_markov_chain, for drawing from the joint chain (draw_joint)

# calcualte transition matrix including the index.
function joint_transition_from_matrix(T_mx0,T_mx1,T_x)
    E0 = [1.0 0.0; 0.0 0.0]
    E1 = [0.0 0.0; 0.0 1.0]
    return kron(T_mx0, E0*T_x) .+ kron(T_mx1, E1*T_x)
end


function joint_transition(p_low,pr, re, p_stay)
    p_index = re*p_low/pr 
    b0      = p_low*(1-re)/(1-p_index) 

    T_mx0 = [(1-b0) (1-p_stay); b0 p_stay]
    T_mx1 = [(1-pr) (1-p_stay); pr p_stay] 
    T_x   = [(1-p_index) (1-p_index);  p_index p_index]

    joint_transition_from_matrix(T_mx0,T_mx1,T_x)
end 


# Derived quantities implied by a contract design.  Shared by the
# validation, the diagnostics and the scenario generator so the algebra
# is written down exactly once.
#
# p_index  P(payout)          = the actuarially fair premium rate
# b0       P(event | no payout) = false negative leakage
# fpr      P(payout | no event) = false positive rate
function index_moments(pr, re, p_low, p_stay)
    p_index = re * p_low / pr
    b0      = p_low * (1 - re) / (1 - p_index)
    fpr     = (p_index - re * p_low) / (1 - p_low)
    return (
        p_index       = p_index,
        b0            = b0,
        fpr           = fpr,
        return_period = 1 / p_index,
        premium_ratio = p_index / p_low, # premium relative to a perfect index
        p_low         = p_low,
        p_stay        = p_stay,
        pr            = pr,
        re            = re,
    )
end


# Check a contract design before it is used to build a transition matrix.
# p_index >= 1 is fatal: it is the denominator of b0.  p_index above
# max_p_index is legal but is not really insurance, so warn.
function validate_index_parameters(pr, re, p_low, p_stay; max_p_index = 0.25)
    (0 < pr <= 1)     || throw(ArgumentError("precision pr must be in (0,1], got $pr"))
    (0 < re <= 1)     || throw(ArgumentError("recall re must be in (0,1], got $re"))
    (0 < p_low < 1)   || throw(ArgumentError("p_low must be in (0,1), got $p_low"))
    (0 <= p_stay < 1) || throw(ArgumentError("p_stay must be in [0,1), got $p_stay"))

    p_index = re * p_low / pr
    p_index < 1 || throw(ArgumentError(
        "p_index = re*p_low/pr = $p_index must be < 1; " *
        "raise precision or lower recall"))
    if p_index > max_p_index
        @warn "payout rate p_index = $(round(p_index, digits=4)) " *
              "(1 in $(round(1/p_index, digits=1)) years) exceeds max_p_index = $max_p_index" pr re p_low
    end
    return nothing
end


# Check the assembled matrix.  Column stochasticity is the important one:
# MarkovChain in src/random_variables.jl throws above a 1e-6 error, and a
# matrix that is subtly off produces silently wrong expectations.
function validate_joint_transition(T, p_low, p_stay; tol = 1e-12)
    size(T) == (4, 4) || throw(ArgumentError("T must be 4x4, got $(size(T))"))
    all(0 .<= T .<= 1) || throw(ArgumentError("T has entries outside [0,1]"))

    colsums = vec(sum(T, dims = 1))
    err = maximum(abs.(colsums .- 1))
    err <= tol || throw(ArgumentError(
        "columns of T must sum to 1, max error $err > $tol; colsums = $colsums"))

    # The mortality marginal must be free of the contract design so that
    # event frequency and duration are held fixed across the sweep.
    T_M      = [1-p_low 1-p_stay; p_low p_stay]
    marginal = vcat((T[1, :] .+ T[2, :])', (T[3, :] .+ T[4, :])')
    expected = T_M[:, [1, 1, 2, 2]]
    merr = maximum(abs.(marginal .- expected))
    merr <= tol || throw(ArgumentError(
        "mortality marginal of T does not match [1-p_low 1-p_stay; p_low p_stay], " *
        "max error $merr > $tol"))

    return nothing
end


# Convert a ComponentArray back to a NamedTuple so that a field can be
# replaced with an array of a different size.
recursive_nt(x) = x
recursive_nt(x::ComponentArray) =
    NamedTuple{propertynames(x)}(map(k -> copy(recursive_nt(getproperty(x, k))),
                                     ComponentArrays.valkeys(x)))


"""
    set_index_T(p; pr, re, max_p_index = 0.25)

Return a copy of the parameter set `p` with the 4x4 joint (mortality, payout)
chain for the index contract appended as `p.T_joint`, over the joint state
`2*(M-1) + x`. The 2x2 mortality chain `p.T` is left unchanged.

  pr      precision, P(high mortality next | payout), given M = 1
  re      recall,    P(payout | high mortality next), given M = 1

The two matrices have separate jobs:
- `p.T` (2x2) drives the population dynamics: `update_stock`,
  `simulate_trajectory`, and the price and relief calibrations.
- `p.T_joint` (4x4) drives the insurance payout: `El`, `draw_joint`, and the
  solver's random variables, which are built from it.
`T_joint` is built from the onset rate p_low = `p.T[2,1]` (P(M'=2 | M=1)) and the
persistence p_stay = `p.T[2,2]` (P(M'=2 | M=2)), always read from `p.T`, so its
mortality marginal (summing out the payout) equals `p.T`: the contract design
changes only how payouts line up with mortality events, never their frequency or
duration. `validate_joint_transition` checks this. Call this after `p.T` is final
(i.e. after the parameter file, including any analysis override of `T`).
"""
function set_index_T(p; pr, re, max_p_index = 0.25)
    size(p.T) == (2, 2) || throw(ArgumentError(
        "p.T must be the 2x2 mortality chain, got size $(size(p.T)); " *
        "the joint chain belongs in p.T_joint"))
    p_low, p_stay = p.T[2, 1], p.T[2, 2]
    validate_index_parameters(pr, re, p_low, p_stay; max_p_index = max_p_index)
    T_joint = joint_transition(p_low, pr, re, p_stay)
    validate_joint_transition(T_joint, p_low, p_stay)
    return ComponentArray(merge(recursive_nt(p), (T_joint = T_joint,)))
end


# Stationary distribution of a column stochastic transition matrix.
function stationary_distribution(T)
    ns = nullspace(T - I)
    size(ns, 2) == 1 || throw(ArgumentError(
        "T has a $(size(ns,2))-dimensional stationary space; chain is reducible"))
    π = vec(real.(ns[:, 1]))
    return π ./ sum(π)
end


safediv(a, b) = b == 0 ? NaN : a / b

# Realised contract properties read back out of an assembled T, reported per
# current joint state.  Precision and recall match (pr, re) only in states 1
# and 2 (M = 1); in states 3 and 4 the index is uninformative by design, so
# precision collapses to the base rate p_stay.
function index_diagnostics(T)
    j = 1:4
    payout    = [T[2, i] + T[4, i] for i in j] # P(x'=2) = El
    event     = [T[3, i] + T[4, i] for i in j] # P(M'=2)
    precision = [safediv(T[4, i], T[2, i] + T[4, i]) for i in j]
    recall    = [safediv(T[4, i], T[3, i] + T[4, i]) for i in j]
    b0        = [safediv(T[3, i], T[1, i] + T[3, i]) for i in j]
    fpr       = [safediv(T[2, i], T[1, i] + T[2, i]) for i in j]
    return (
        state      = collect(j),
        M          = [1, 1, 2, 2],
        x          = [1, 2, 1, 2],
        payout     = payout,
        event      = event,
        precision  = precision,
        recall     = recall,
        b0         = b0,
        fpr        = fpr,
        stationary = stationary_distribution(T),
    )
end


# Human readable dump of index_diagnostics, printed by the run scripts so
# every solve is self documenting in its job log.
function print_index_diagnostics(T; io = stdout)
    d = index_diagnostics(T)
    println(io, "index diagnostics (columns = current joint state)")
    println(io, rpad("  state", 14), join(lpad.(string.(d.state), 10)))
    println(io, rpad("  M", 14),     join(lpad.(string.(d.M), 10)))
    println(io, rpad("  x", 14),     join(lpad.(string.(d.x), 10)))
    for (name, v) in (("El = P(payout)", d.payout), ("P(event)", d.event),
                      ("precision", d.precision), ("recall", d.recall),
                      ("b0", d.b0), ("fpr", d.fpr), ("stationary", d.stationary))
        println(io, rpad("  " * name, 14), join(lpad.(string.(round.(v, digits = 5)), 10)))
    end
    return nothing
end




# define index contracts

# The joint chain p.T_joint is over j = 2*(M-1) + x:
#
#   j | 1 | 2 | 3 | 4 |        M = 1 typical mortality,  M = 2 high mortality
#   M | 1 | 1 | 2 | 2 |        x = 1 no payout,          x = 2 payout
#   x | 1 | 2 | 1 | 2 |
#
# The model carries only M as a state. The payout flag x is drawn fresh each
# period jointly with M and paid into savings immediately; because the payout
# columns of joint_transition are identical, x says nothing about the future, so
# it is never carried.

# Column of p.T_joint to draw from, given the carried mortality state Mt_1 in {1,2}.
# Columns 2M-1 and 2M are identical, so either represents M.
joint_column(Mt_1) = 2*round(Int,Mt_1) - 1

# Split a joint outcome j in 1:4 into its mortality state (1 or 2) and payout flag.
joint_mortality(j) = (j + 1) ÷ 2    # 1,2 -> 1 ;  3,4 -> 2
joint_payout(j)    = iseven(j)      # x = 2

# Draw next period's joint (mortality, payout) outcome from the carried mortality
# state Mt_1 and a uniform number u (row 5 of the model's random variables). The
# rows are ordered so that j <= 2 exactly when M' = 1, i.e. the cut point between
# the mortality states is the same as in the 2x2 p.T: the same u gives the same
# mortality outcome under either matrix.
draw_joint(Mt_1, p, u) = sample_markov_chain(joint_column(Mt_1), p.T_joint, u)

# Index payout (1 or 0) for the population state before the update,
# pop_state = (log stock, Δ log stock, Mt_1), and random variables X (u = X[5]).
# The model's F draws the joint outcome once and uses it for both the stock and the
# payout; this is the same draw, for code that only needs the payout (e.g. simulation).
index(pop_state, X, p) = joint_payout(draw_joint(pop_state[3], p, X[5])) ? 1.0 : 0.0

# Check that p carries a joint chain consistent with its 2x2 mortality chain:
# summing the payout out of p.T_joint must give p.T exactly (to `tol`), so the index
# contract cannot change the population dynamics. Called at the top of init in
# model_index.jl, so every solve verifies it.
function check_index_chain(p; tol = 1e-12)
    hasproperty(p, :T_joint) || throw(ArgumentError(
        "p has no T_joint; build it with p = set_index_T(p; pr, re)"))
    size(p.T) == (2, 2) || throw(ArgumentError(
        "p.T must be the 2x2 mortality chain, got size $(size(p.T))"))
    validate_joint_transition(p.T_joint, p.T[2, 1], p.T[2, 2]; tol = tol)
    return nothing
end

# Coverage ϕ bought with premium spending η at price η̄ per unit of coverage.
# The nugget keeps the division finite where the expected payout is ~0.
# (Same as in insurnace_contracts.jl, which model_index.jl does not load.)
function coverage(η̄,η)
    nugget = 1e-12
    η/max(η̄,nugget)
end

# Append the insurer capital-model parameters to the parameter set so they travel
# with `p` (and `prob.p`). `insurer` is a NamedTuple with fields
# K, n, Q_base, CV, α, τ, c_v (see parameters/V2/insurer_capital_model.jl).
# (Same as in insurnace_contracts.jl, which model_index.jl does not load.)
function add_insurer_parameters(p, insurer)
    return ComponentArray(p; pairs(insurer)...)
end



# Expected losses: the probability that next period's joint draw lands in a
# payout state, i.e. the mass on rows 2 and 4 (x = 2) of the column of the joint
# chain p.T_joint that the carried mortality state Mt_1 (1 = typical, 2 = high)
# draws from. Must read the same matrix as draw_joint. Because the contract
# pays 1 per unit of coverage, this is also the expected payout of ϕ = 1, i.e. the
# actuarially fair premium rate.
#
# Under joint_transition it is the same for every state and equals
# p_index = re*p_low/pr, so the fair price is flat and the variation in coverage
# is demand rather than price.  Written state by state anyway, so a contract
# with a state dependent payout rate would still be priced correctly.
function El(Mt_1,p)
    sum(p.T_joint[[2,4],joint_column(Mt_1)])
end



# define insrance econtracts

# The price per unit of exposure equals one plus variable costs like taxes
# and commisions (c_v), and surplus capital costs (c_k). For the index contract
# the capital cost depends only on the carried mortality state Mt_1, through the
# payout probability (capital_costs(Mt_1, ...) in insurer_capital_model.jl).
# Distinct from the parametric unit_premiums(s0, strike_, ...) by argument count
# (9 here, 10 there).
function unit_premiums(Mt_1, pars, K, n, Q_base, CV, α, τ, c_v; Nmc = 20_000, seed = 1)
    c_k = capital_costs(Mt_1, pars, K, n, Q_base, CV, α, τ; Nmc = Nmc, seed = seed)
    return 1 + c_v + c_k
end



# Premium per unit of coverage (ϕ = 1) for the index contract in carried mortality
# state Mt_1: the unit premium (1 + c_v + c_k) from the insurer capital model times
# the expected payout El(Mt_1). The index pays a fixed 1 when the joint draw lands
# in a payout state, so neither the stock nor a strike enter, and El is exact (no
# quadrature). The insurer parameters (K, n, Q_base, CV, α, τ, c_v) are read from
# `pars` (see `add_insurer_parameters` above).
# Returns (η̄, El); the loading is η̄/El = 1 + c_v + c_k.
# Distinct from the parametric premium_per_coverage(s, X, pars, index, strike) by
# argument count.
function premium_per_coverage(Mt_1, pars; Nmc = 20_000, seed = 1)
    η1  = unit_premiums(Mt_1, pars, pars.K, round(Int,pars.n), pars.Q_base, pars.CV,
                        pars.α, pars.τ, pars.c_v; Nmc = Nmc, seed = seed)
    El_ = El(Mt_1, pars)
    return η1 * El_, El_
end

# The index premium depends only on the carried mortality state, so there are
# just two values to compute (once per solve, at init) and nothing to interpolate.
# Returns a function with the same call signature as the parametric model's
# premium interpolation, η̄(log stock, Δ log stock, mortality state), so model code
# written against that (e.g. `η̄_interp(Xt,ΔXt,Mt_1)` in F) works unchanged; the
# stock arguments are ignored. The two premiums are also returned, for logging.
function index_premiums(pars; Nmc = 20_000, seed = 1)
    η̄_M = [premium_per_coverage(M, pars; Nmc = Nmc, seed = seed)[1] for M in 1:2]
    η̄_fun(_, _, Mt_1) = η̄_M[round(Int, Mt_1)] # (log stock, Δ log stock) unused
    return η̄_fun, η̄_M
end

