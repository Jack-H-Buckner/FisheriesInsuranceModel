#####################################################################
### Solve one scenario: a life history x {insurance, no insurance}
### x {disaster relief, no relief}, for the parametric or the index
### insurance contract.
###
### Usage:
###   julia src/run_scenario.jl <params> <insurance 0|1> <relief 0|1> \
###         Nκ Nη Ns_grid Nb_grid NΔb_grid Nquad maxiter <analysis> [analysis args...]
###
###   analysis  -> name of a file in parameters/V2/analyses/ that overrides the
###                universal parameters (strike_type, ξ, ...); see runs/*.sh
###   analysis args -> optional, available to the analysis file as `analysis_args`
###                (strings); if given they are appended to the output folder name
###                as _q<arg>, e.g. the low -> high mortality probability
###
###   insurance = 0 -> premium spending is fixed at zero (η grid = [0.0])
###   relief    = 1 -> model_with_relief.jl (8 discrete states, p.Relief paid
###                    after a declared disaster); 0 -> model.jl (4 states)
###
### Contract:
###   parametric (default) -> pays max(0, strike - biomass); the strike is set by
###                `strike_type` ("fixed": ξ*b_target, "variable": ξ*current biomass)
###                and `ξ`, taken from the analysis file.
###   index      -> any analysis whose name starts with "index" (index_RA,
###                index_no_RA): model_index.jl, which pays 1 per unit of coverage
###                when the joint (mortality, payout) draw lands in a payout state.
###                The analysis file sets the design (index_pr, index_re) from its
###                two arguments, and the joint chain is appended here with
###                set_index_T after the parameter file is built and calibrated.
###                Relief is not available with the index contract.
###
### Value function interpolation: `vf_interp` from the parameter files, cubic
### B-spline for the risk averse analyses and linear for the no_RA ones (see
### parameters/V2/universal_params.jl). The saved sol.jld2 keeps its interpolation,
### so code that loads a solve needs no setting.
###
### Everything else (state grids, κ grid, η upper bound, discount rate,
### insurer parameters) is identical across scenarios and contracts, so value
### functions and policies are directly comparable. The grids come from
### scenario_setup.jl, shared with rebuild_model in analysis.jl.
### Output: results/V2/<analysis>/<params>_<ins|noins>_<rel|norel>[_q<arg>]/
#####################################################################
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
Pkg.instantiate()
using Plots, TOML
params, insurance, relief_flag, Nκ, Nη, Ns_grid, Nb_grid, NΔb_grid, Nquad, maxiter, analysis = ARGS[1:11]
analysis_args = ARGS[12:end] # optional extra arguments read by the analysis file, e.g. a probability
insurance = parse(Int, insurance) == 1
with_relief = parse(Int, relief_flag) == 1
is_index = startswith(analysis, "index")
is_index && with_relief && error("relief is not available with the index contract (analysis $analysis)")

include(joinpath(@__DIR__, is_index ? "model_index.jl" :
                           with_relief ? "model_with_relief.jl" : "model.jl"))
include(joinpath(@__DIR__, "plotting.jl"))
include(joinpath(@__DIR__, "scenario_setup.jl")) # state_grids, action_grids
include(joinpath(@__DIR__, "../parameters/V2/$params.jl"))
include(joinpath(@__DIR__, "../parameters/V2/insurer_capital_model.jl"))
# interpolation of the value function: `vf_interp` is set by universal_params.jl (:cubic for the
# risk averse analyses, :linear for the no_RA ones, which switch with vf_interp = vf_interp_no_RA)
# and may be overridden by the analysis file (spline_RA.jl, spline_no_RA.jl)
vf_order = vf_interp === :linear ? BSpline(Linear()) :
           vf_interp === :cubic  ? BSpline(Cubic(Line(OnGrid()))) :
           error("vf_interp must be :linear or :cubic, got $vf_interp (analysis $analysis)")
if with_relief
    include(joinpath(@__DIR__, "../parameters/V2/disaster_relief.jl")) # pR
    p = ComponentArray(merge(NamedTuple(p), (pR = pR,)))
    # plotting.jl calls the two argument encode_discrete(Ib, IM); with relief the
    # plots show the slice with no disaster declared (ID = 0).
    encode_discrete(Ib,IM) = encode_discrete(Ib,0,IM)
end
if is_index
    (@isdefined(index_pr) && @isdefined(index_re)) ||
        error("analysis $analysis must set index_pr and index_re (see parameters/V2/analyses/index_RA.jl)")
    # append the joint (mortality, payout) chain p.T_joint; p.T, and so the
    # population dynamics and the calibrated price, are unchanged
    p = set_index_T(p; pr = index_pr, re = index_re)
    print_index_diagnostics(p.T_joint)
end

tag = "$(params)_$(insurance ? "ins" : "noins")_$(with_relief ? "rel" : "norel")"
if !isempty(analysis_args)
    tag *= "_q" * join(analysis_args, "_") # keeps runs with different analysis arguments apart
end
outdir = joinpath(@__DIR__, "..", "results", "V2", analysis, tag)
mkpath(outdir)

# Record the index contract and its premiums next to the solution.
function write_index_contract(path, p, η̄_fun)
    m = index_moments(index_pr, index_re, p.T[2,1], p.T[2,2])
    per_state = Dict(string("M", M) => begin
            El_M = El(M, p); η̄_M = η̄_fun(0.0, 0.0, M)
            Dict("El" => El_M, "premium" => η̄_M, "loading" => η̄_M/El_M,
                 "c_k" => η̄_M/El_M - 1 - p.c_v)
        end for M in 1:2)
    open(path, "w") do io
        TOML.print(io, Dict("design" => Dict(string(k) => v for (k, v) in pairs(m)),
                            "premiums" => per_state))
    end
end

function main(params, Nκ, Nη, Ns_grid, Nb_grid, NΔb_grid, Nquad, maxiter)
    println("analysis $analysis, scenario $tag: insurance = $insurance, relief = $with_relief, ",
            is_index ? "index contract pr = $index_pr, re = $index_re" :
                       "strike_type = $strike_type, ξ = $(p.ξ)",
            ", value function interpolation = $vf_interp")
    ###################################
    ####  Define random variables #####
    ###################################
    # the index model's nodes come from the joint chain, so they resolve the payout
    nq = parse(Int, Nquad)
    X, Xmc = is_index    ? init_ranom_variables(p; Nquad = nq, T = p.T_joint) :
             with_relief ? init_ranom_variables_relief(p; Nquad = nq) :
                           init_ranom_variables(p; Nquad = nq)

    ###################################################
    ####  State and action grids (scenario_setup.jl) ####
    ###################################################
    state_grid = state_grids(params, Ns_grid, Nb_grid, NΔb_grid)
    _, b_grid, Δb_grid = state_grid
    action_grid = action_grids(Nκ, Nη, η_max, insurance)

    ##################################
    ####  Set up dynamic program  ####
    ##################################
    δ = p.δ
    if is_index
        prob, η̄_fun = init(action_grid, state_grid, δ, p, X; vf_order = vf_order)
    else
        strike = make_strike(strike_type) # "fixed" or "variable", set in parameters/V2/universal_params.jl
        index_fn = (s, X) -> exp(s[1]) + X[1]
        prob, η̄_interp = init(action_grid, state_grid, δ, p, X, index_fn, strike; vf_order = vf_order)
    end
    println("solving (maxiter = $maxiter)")
    flush(stdout)
    t0 = time()
    ValueFunctionIterations.solve!(prob, maxiter = parse(Int, maxiter))
    println("solved in $(round(time() - t0, digits = 1)) s")
    save_solution(prob, joinpath(outdir, "sol.jld2"))

    ##################################
    ####  Plot solutions.         ####
    ##################################
    # start solvent, typical mortality (and no disaster declared with relief)
    s0 = with_relief ? [encode_discrete(0,0,0), 0.0, log(0.3), 0.0] :
                       [encode_discrete(0,0),   0.0, log(0.3), 0.0]
    x = is_index ? simulation_index(prob, η̄_fun, Xmc, 250; with_policy = false, s0 = s0) :
                   simulation(prob, X, Xmc, 250; strike = strike, index = index_fn, with_policy = false, s0 = s0)
    savefig(plot_simulation(x, max_USD = 6.0, max_Bt = 1.5, T = 200), joinpath(outdir, "simulation.png"))
    savefig(plot_value_function(prob), joinpath(outdir, "value_function.png"))
    if is_index
        # the premium depends only on the mortality state: record it instead of plotting
        write_index_contract(joinpath(outdir, "index_contract.toml"), prob.p, η̄_fun)
    elseif insurance
        savefig(plot_premiums(prob), joinpath(outdir, "premiums.png"))
        savefig(plot_loading(η̄_interp, b_grid, Δb_grid, X, prob.p, index_fn, strike), joinpath(outdir, "loading.png"))
    end
    println("wrote scenario outputs to $outdir")
end
main(params, Nκ, Nη, Ns_grid, Nb_grid, NΔb_grid, Nquad, maxiter)
