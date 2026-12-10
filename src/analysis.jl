using Pkg, Random
using Plots, DataFrames, CSV
# Load the parametric model only if no model is loaded yet. A caller working with
# another model (model_index.jl, model_with_relief.jl) includes it first; including
# model.jl after it would silently replace its init / init_sim with the parametric
# ones. Every model file defines DISCRETE_FLAGS (state_encoding.jl).
if !@isdefined(DISCRETE_FLAGS)
    include("../src/model.jl")
    include("../src/insurnace_contracts.jl")
end
@isdefined(plot_simulation) || include("../src/plotting.jl")
include("../src/scenario_setup.jl") # state_grids, action_grids
@isdefined(ce_gain) || include("../src/value_diffs_V2.jl") # V2 welfare comparison (run_value_diffs_V2.jl)

"""
    markov_state_mask(nodes, s, T; state)

Mask over the columns of `nodes` whose mortality state NEXT period is `state`,
given the current state vector `s` and the transition matrix `T`.

ValueFunctionIterations changed how a MarkovChain represents its quadrature
nodes, and the two `insurance_claims` closures below were written against the
old representation.  A node is a point in the interval of the unit line that
`sample_markov_chain` maps to a next state; the old version placed it at the
interval's ENDPOINT, the current one at its MIDPOINT.  For the mortality chain
`T = [0.975 0.5; 0.025 0.5]` that is the difference between nodes at
`[0.5, 0.975, 1.0]` and nodes at `[0.25, 0.7375, 0.9875]`.

So the old `nodes[5,:] .== 1.0` picked out the node sitting on the top endpoint,
which is the LAST state of the chain - the high mortality event, state 2 - and
not state 1 as the literal `1.0` suggests.  Under the current nodes it matches
nothing at all, which is why `coverage_levels` threw a BoundsError on an empty
node matrix instead of quietly returning the wrong expectation.

Pass `state` explicitly; the figure 4 panels want `state = 2`, expected claims
conditional on the high mortality event, which is what the published figure
shows.
"""
function markov_state_mask(nodes, s, T; state)
    mt = decode_discrete(s[1])[2] + 1   # lagged mortality state (1 = typical, 2 = high)
    mt in axes(T, 2) ||
        throw(ArgumentError("mortality state must index one of the $(size(T,2)) " *
                            "columns of the transition matrix, got $mt"))
    return [ValueFunctionIterations.sample_markov_chain(mt, T, u) == state
            for u in view(nodes, 5, :)]
end

"""
    stack_over_mortality(prob, f)

The value function has a discrete state `disc = 1 + Ib + 2*IM` (see `encode_discrete` in
model.jl), so solvent states with typical (`IM = 0`) and high (`IM = 1`) mortality live in
separate levels with their own grids. This applies `f` to the 4 x n matrix of states
(disc, s, b, Δb) of each solvent level, reshapes the length-n result onto that level's
grid, and stacks the two levels along a 4th dimension. The result has the
(savings, stock, Δ stock, mortality) layout that the old 5-element state produced.
"""
function stack_over_mortality(prob, f)
    levels = [encode_discrete(0, IM) for IM in 0:1]
    arrays = map(levels) do d
        states = prob.V.states[:, prob.V.states[1,:] .== d]
        reshape(f(states), prob.V.Bslines[d].dims...)
    end
    return cat(arrays...; dims = 4)
end

function coverage_levels(params; smax = log(2.0))
    #params = "no_RA_short"
    Nκ = "20"; Nη = "20"; Ns_grid = "20"; Nb_grid = "20"; NΔb_grid = "3"; Nquad = "10"
    include("../parameters/$params.jl")

    ###################################
    ####  Define random variables #####
    ###################################
    X, Xmc = init_ranom_variables(p; Nquad = parse(Int,Nquad))

    # define state variables and check the grid 
    ######################################
    ####  Define state varible grids #####
    ######################################
    # check paramters to get min and max values
    bmax = 0.0; bmin = -2.5; Nb_grid = parse(Int,Nb_grid)
    Δbmax = 0.5; Δbmin = -0.5; NΔb_grid = parse(Int,NΔb_grid)

    # Stock 
    Random.seed!(1234)
    b_grid = bmin:((bmax-bmin)/(Nb_grid-1)):bmax
    Δb_grid = Δbmin:((Δbmax-Δbmin)/(NΔb_grid-1)):Δbmax


    # Savings 
    smin = -2.5; Ns_grid = parse(Int,Ns_grid)
    s_grid = smin:((smax-smin)/(Ns_grid-1)):smax
    state_grid = [s_grid,b_grid,Δb_grid]

    ###############################
    ####  Define action grid  #####
    ###############################
    κmin = 0.01; κmax = 0.99; Nκ = parse(Int,Nκ)
    κ_grid = κmin:((κmax-κmin)/(Nκ-1)):κmax
    ηmin = 0.0; ηmax=0.2; Nη = parse(Int,Nη)
    η_grid = ηmin:((ηmax-ηmin)/(Nη-1)):ηmax
    action_grid = [κ_grid,η_grid]

    # plot grid
    k=0; u_grid = zeros(2,length(κ_grid)*length(η_grid))
    for (i,j) in Iterators.product(1:length(κ_grid),1:length(η_grid))
        k +=1
        u_grid[:,k] = vcat(κ_grid[i],η_grid[j]) 
    end
    u_grid=u_grid[:,reshape(mapslices(sum,u_grid,dims = 1).<=1,length(κ_grid)*length(η_grid))]


    #######################################
    ####  Strike and index functions  #####
    #######################################
    function strike(s,p)
        return 0.5*(p.b_target +p.b_limit) 
    end

    function index(s,X)
        return exp(s[1])+X[1]
    end 

    ##################################
    ####  Set up dynamic program  ####
    ##################################
    δ = 0.95
    prob, El = init(action_grid,state_grid,δ,p,X,index,strike)
    ##################################
    ####  load in solutions       ####
    ##################################
    load_solution(prob,"results/$params/sol.jld2")

    ##################################
    ####  calcaulte policy        ####
    ##################################
    # each quantity is computed on the solvent states of both mortality levels
    # and stacked into (s, b, Δb, mortality) arrays by stack_over_mortality
    η_s = stack_over_mortality(prob, states ->
        ValueFunctionIterations.policy(states,prob.u,prob.X,prob.R,prob.F,prob.p,prob.δ,prob.V)[2,:])
    η̄_s = stack_over_mortality(prob, states -> vec(mapslices(
        s -> price_per_exposure(El(s[3],s[4],decode_discrete(s[1])[2]+1),prob.p.cf,prob.p.cv),
        states, dims = 1)))
    u = [1e-10,0.0]
    function insurance_claims(s)
        rv = prob.X(s,prob.p)
        # state = 2: the high mortality event.  See markov_state_mask - the old
        # `nodes[5,:] .== 1.0` selected the chain's last state, not its first.
        keep = markov_state_mask(rv.nodes, s, prob.p.T; state = 2)
        weights = rv.weights[keep]
        weights = weights ./ sum(weights)
        nodes = rv.nodes[:,keep]
        # F returns (disc, s, log stock, Δ log stock); the index only uses log stock
        claim = mapslices(x -> index_insurance(index(prob.F(s,u,x,prob.p)[3:4],[0.0]),strike(s,prob.p),1,1), nodes, dims = 1)
        sum(claim' .* weights )
    end
    claims = stack_over_mortality(prob, states -> vec(mapslices(insurance_claims, states, dims = 1)))

    return η_s, η̄_s, claims, state_grid
end




function coverage_levels_variable_strike(params; smax = log(2.0))
    #params = "no_RA_short"
    Nκ = "20"; Nη = "20"; Ns_grid = "20"; Nb_grid = "20"; NΔb_grid = "3"; Nquad = "10"
    include("../parameters/$params.jl")

    ###################################
    ####  Define random variables #####
    ###################################
    X, Xmc = init_ranom_variables(p; Nquad = parse(Int,Nquad))

    # define state variables and check the grid 
    ######################################
    ####  Define state varible grids #####
    ######################################
    # check paramters to get min and max values
    bmax = 0.0; bmin = -2.5; Nb_grid = parse(Int,Nb_grid)
    Δbmax = 0.5; Δbmin = -0.5; NΔb_grid = parse(Int,NΔb_grid)

    # Stock 
    Random.seed!(1234)
    b_grid = bmin:((bmax-bmin)/(Nb_grid-1)):bmax
    Δb_grid = Δbmin:((Δbmax-Δbmin)/(NΔb_grid-1)):Δbmax

    # Savings 
    smin = -2.5; Ns_grid = parse(Int,Ns_grid)
    s_grid = smin:((smax-smin)/(Ns_grid-1)):smax
    state_grid = [s_grid,b_grid,Δb_grid]

    ###############################
    ####  Define action grid  #####
    ###############################
    κmin = 0.01; κmax = 0.99; Nκ = parse(Int,Nκ)
    κ_grid = κmin:((κmax-κmin)/(Nκ-1)):κmax
    ηmin = 0.0; ηmax=0.2; Nη = parse(Int,Nη)
    η_grid = ηmin:((ηmax-ηmin)/(Nη-1)):ηmax
    action_grid = [κ_grid,η_grid]

    # plot grid
    k=0; u_grid = zeros(2,length(κ_grid)*length(η_grid))
    for (i,j) in Iterators.product(1:length(κ_grid),1:length(η_grid))
        k +=1
        u_grid[:,k] = vcat(κ_grid[i],η_grid[j]) 
    end
    u_grid=u_grid[:,reshape(mapslices(sum,u_grid,dims = 1).<=1,length(κ_grid)*length(η_grid))]


    #######################################
    ####  Strike and index functions  #####
    #######################################
    function strike(s,p)
        s,h,f = update_stock(s,[0.0,1.0],p)
        return 1.1*exp(s[1])
    end

    function index(s,X)
        return exp(s[1])+X[1]
    end 

    ##################################
    ####  Set up dynamic program  ####
    ##################################
    δ = 0.95
    prob, El = init(action_grid,state_grid,δ,p,X,index,strike)
    ##################################
    ####  load in solutions       ####
    ##################################
    load_solution(prob,"results/variable_strike_$params/sol.jld2")

    ##################################
    ####  calcaulte policy        ####
    ##################################
    # each quantity is computed on the solvent states of both mortality levels
    # and stacked into (s, b, Δb, mortality) arrays by stack_over_mortality
    η_s = stack_over_mortality(prob, states ->
        ValueFunctionIterations.policy(states,prob.u,prob.X,prob.R,prob.F,prob.p,prob.δ,prob.V)[2,:])
    η̄_s = stack_over_mortality(prob, states -> vec(mapslices(
        s -> price_per_exposure(El(s[3],s[4],decode_discrete(s[1])[2]+1),prob.p.cf,prob.p.cv),
        states, dims = 1)))
    u = [1e-10,0.0]
    function insurance_claims(s)
        rv = prob.X(s,prob.p)
        # state = 2: the high mortality event.  See markov_state_mask - the old
        # `nodes[5,:] .== 1.0` selected the chain's last state, not its first.
        keep = markov_state_mask(rv.nodes, s, prob.p.T; state = 2)
        weights = rv.weights[keep]
        weights = weights ./ sum(weights)
        nodes = rv.nodes[:,keep]
        # the strike depends on the population state (log stock, Δ log stock, mortality state);
        # F returns (disc, s, log stock, Δ log stock) and the index only uses log stock
        pop_state = [s[3], s[4], decode_discrete(s[1])[2] + 1.0]
        claim = mapslices(x -> index_insurance(index(prob.F(s,u,x,prob.p)[3:4],[0.0]),strike(pop_state,prob.p),1,1), nodes, dims = 1)
        sum(claim' .* weights )
    end
    claims = stack_over_mortality(prob, states -> vec(mapslices(insurance_claims, states, dims = 1)))

    return η_s, η̄_s, claims, state_grid
end 


#####################################################################
### V1 ONLY: certianty_equivelent, value_diffs (and coverage_levels
### above) read the V1 solves (results/<params>/, parameters/<params>.jl).
### For the V2 solves use value_diffs_V2.jl / run_value_diffs_V2.jl.
### Kept unchanged so the V1 tables stay reproducible, but note that
### certianty_equivelent does not invert utility() exactly (it omits
### the -1 of ce_consumption), which matters whenever γ != 0.
#####################################################################
function certianty_equivelent(prob,state)
    inverse_utility(prob.V(state)*(1-prob.δ),prob.p.γ)
end

"""
    solvent_state(st, pop_state)

Value function state (disc, log(savings - s̄), log stock, Δ log stock) for a solvent firm
with log savings `st`, given a population state `pop_state = (log stock, Δ log stock,
mortality state)` as returned by `simulate_trajectory`. The mortality state (1 or 2)
is folded into the discrete index `disc` (see `encode_discrete` in model.jl).
"""
solvent_state(st, pop_state) =
    [encode_discrete(0, round(Int, pop_state[3]) - 1), st, pop_state[1], pop_state[2]]

function value_diffs(params)
    #params = "no_RA_short"
    Nκ = "20"; Nη = "2"; Ns_grid = "24"; Nb_grid = "24"; NΔb_grid = "18"; Nquad = "50"
    include("../parameters/$params.jl")

    ###################################
    ####  Define random variables #####
    ###################################
    X, Xmc = init_ranom_variables(p; Nquad = parse(Int,Nquad))

    # define state variables and check the grid 
    ######################################
    ####  Define state varible grids #####
    ######################################
    # check paramters to get min and max values
    bmax = 0.5; bmin = -3.5; Nb_grid = parse(Int,Nb_grid)
    Δbmax = 1.25; Δbmin = -1.0; NΔb_grid = parse(Int,NΔb_grid)
    if occursin("short", params)
        bmax = 1.0; bmin = -3.0
        Δbmax = 2; Δbmin = -1.25
    elseif occursin("long", params)
        bmax = 0.0; bmin = -4.5
        Δbmax = 0.75; Δbmin = -0.75
    end 
    # stock 

    states, m, f, h, y = simulate_trajectory(p,X,5000)
    Plots.scatter(states[1,:], states[2,:])
    b_grid = bmin:((bmax-bmin)/(Nb_grid-1)):bmax
    Δb_grid = Δbmin:((Δbmax-Δbmin)/(NΔb_grid-1)):Δbmax
    plt = Plots.scatter!(b_grid,[0.0])
    Plots.scatter!(zeros(length(Δb_grid)),Δb_grid)


    # savings 
    smax = 2.5; smin = -4.0; Ns_grid = parse(Int,Ns_grid)
    s_grid = smin:((smax-smin)/(Ns_grid-1)):smax
    plt = Plots.scatter(exp.(s_grid),s_grid, label = "Savings", xlabel = "Savings", ylabel = "log savings")

    state_grid = [s_grid,b_grid,Δb_grid]
    ###############################
    ####  Define action grid  #####
    ###############################
    κmin = 0.01; κmax = 0.99; Nκ = parse(Int,Nκ)
    κ_grid = κmin:((κmax-κmin)/(Nκ-1)):κmax
    ηmin = 0.0; ηmax=1e-10; Nη = parse(Int,Nη)
    η_grid = ηmin:((ηmax-ηmin)/(Nη-1)):ηmax
    action_grid = [κ_grid,η_grid]

    # plot grid
    k=0; u_grid = zeros(2,length(κ_grid)*length(η_grid))
    for (i,j) in Iterators.product(1:length(κ_grid),1:length(η_grid))
        k +=1
        u_grid[:,k] = vcat(κ_grid[i],η_grid[j]) 
    end
    u_grid=u_grid[:,reshape(mapslices(sum,u_grid,dims = 1).<=1,length(κ_grid)*length(η_grid))]
    plt = Plots.scatter(u_grid[1,:],u_grid[2,:], xlabel = "Consumption", ylabel= "Premiums", label = "")


    #######################################
    ####  Strike and index functions  #####
    #######################################
    function strike(s,p)
        return 0.5*(p.b_target +p.b_limit) 
    end

    function index(s,X)
        return exp(s[1])+X[1]
    end 

    ##################################
    ####  Set up dynamic program  ####
    ##################################
    δ = 0.95
    prob, El = init(action_grid,state_grid,δ,p,X,index,strike)
    prob_insurance, El = init(action_grid,state_grid,δ,p,X,index,strike)

    ##################################
    ####  load in solutions       ####
    ##################################
    load_solution(prob,"results/no_insurance_$params/sol.jld2")
    load_solution(prob_insurance,"results/$params/sol.jld2")
    Random.seed!(123)
    sim_states, m, f, h, y = simulate_trajectory(p,Xmc,2000)
    s0 = solvent_state(log(-1*p.s̄), sim_states[:,rand(500:2000)])

    function average_diff(s,states)
        st = log(s - p.s̄)
        V = mean(mapslices(s -> certianty_equivelent(prob_insurance,solvent_state(st,s)), states, dims = 1))
        V_no_I = mean(mapslices(s -> certianty_equivelent(prob,solvent_state(st,s)), states, dims = 1))
        return (V - V_no_I)/V_no_I
    end

    st_vals = [0.25, 0.5, 1.0, 2.0, 3.5] .+ p.s̄
    values = broadcast(s -> 100*average_diff(s,sim_states),st_vals )
    diff = DataFrame(savings = st_vals, increase = values)
    CSV.write("results/$params/value_diff.csv", diff)
    
    return nothing
end 




function value_diffs(params1, params2)
    #params = "no_RA_short"
    Nκ = "20"; Nη = "2"; Ns_grid = "24"; Nb_grid = "24"; NΔb_grid = "18"; Nquad = "50"
    include("../parameters/$params1.jl")
    include("../parameters/$params2.jl")

    ###################################
    ####  Define random variables #####
    ###################################
    X, Xmc = init_ranom_variables(p; Nquad = parse(Int,Nquad))

    # define state variables and check the grid 
    ######################################
    ####  Define state varible grids #####
    ######################################
    # check paramters to get min and max values
    bmax = 0.5; bmin = -3.5; Nb_grid = parse(Int,Nb_grid)
    Δbmax = 1.25; Δbmin = -1.0; NΔb_grid = parse(Int,NΔb_grid)
    if occursin("short", params1)
        bmax = 1.0; bmin = -3.0
        Δbmax = 2; Δbmin = -1.25
    elseif occursin("long", params1)
        bmax = 0.0; bmin = -4.5
        Δbmax = 0.75; Δbmin = -0.75
    end 
    # stock 

    states, m, f, h, y = simulate_trajectory(p,X,5000)
    Plots.scatter(states[1,:], states[2,:])
    b_grid = bmin:((bmax-bmin)/(Nb_grid-1)):bmax
    Δb_grid = Δbmin:((Δbmax-Δbmin)/(NΔb_grid-1)):Δbmax
    plt = Plots.scatter!(b_grid,[0.0])
    Plots.scatter!(zeros(length(Δb_grid)),Δb_grid)


    # savings 
    smax = 2.5; smin = -4.0; Ns_grid = parse(Int,Ns_grid)
    s_grid = smin:((smax-smin)/(Ns_grid-1)):smax
    plt = Plots.scatter(exp.(s_grid),s_grid, label = "Savings", xlabel = "Savings", ylabel = "log savings")

    state_grid = [s_grid,b_grid,Δb_grid]
    ###############################
    ####  Define action grid  #####
    ###############################
    κmin = 0.01; κmax = 0.99; Nκ = parse(Int,Nκ)
    κ_grid = κmin:((κmax-κmin)/(Nκ-1)):κmax
    ηmin = 0.0; ηmax=1e-10; Nη = parse(Int,Nη)
    η_grid = ηmin:((ηmax-ηmin)/(Nη-1)):ηmax
    action_grid = [κ_grid,η_grid]

    # plot grid
    k=0; u_grid = zeros(2,length(κ_grid)*length(η_grid))
    for (i,j) in Iterators.product(1:length(κ_grid),1:length(η_grid))
        k +=1
        u_grid[:,k] = vcat(κ_grid[i],η_grid[j]) 
    end
    u_grid=u_grid[:,reshape(mapslices(sum,u_grid,dims = 1).<=1,length(κ_grid)*length(η_grid))]
    plt = Plots.scatter(u_grid[1,:],u_grid[2,:], xlabel = "Consumption", ylabel= "Premiums", label = "")


    #######################################
    ####  Strike and index functions  #####
    #######################################
    function strike(s,p)
        return 0.5*(p.b_target +p.b_limit) 
    end

    function index(s,X)
        return exp(s[1])+X[1]
    end 

    ##################################
    ####  Set up dynamic program  ####
    ##################################
    δ = 0.95
    prob, El = init(action_grid,state_grid,δ,p,X,index,strike)
    prob_insurance, El = init(action_grid,state_grid,δ,p,X,index,strike)

    ##################################
    ####  load in solutions       ####
    ##################################
    load_solution(prob,"results/no_insurance_$params2/sol.jld2")
    load_solution(prob_insurance,"results/$params1/sol.jld2")
    Random.seed!(123)
    sim_states, m, f, h, y = simulate_trajectory(p,Xmc,2000)
    s0 = solvent_state(log(-1*p.s̄), sim_states[:,rand(500:2000)])

    function average_diff(s,states)
        st = log(s - p.s̄)
        V = mean(mapslices(s -> certianty_equivelent(prob_insurance,solvent_state(st,s)), states, dims = 1))
        V_no_I = mean(mapslices(s -> certianty_equivelent(prob,solvent_state(st,s)), states, dims = 1))
        return (V - V_no_I)/V_no_I
    end

    st_vals = [0.25, 0.5, 1.0, 2.0, 3.5] .+ p.s̄
    values = broadcast(s -> 100*average_diff(s,sim_states),st_vals )
    diff = DataFrame(savings = st_vals, increase = values)
    CSV.write("results/$params1/value_diff+$params2.csv", diff)
    
    return nothing
end 



"""
    rebuild_model(params, p, Nκ, Nη, Ns_grid, Nb_grid, NΔb_grid, Nquad;
                  insurance = true, strike_type = "variable", with_relief = false,
                  contract = :parametric)

Rebuild the dynamic program of a run_scenario.jl solve (same grids, from
scenario_setup.jl) so a saved solution can be loaded into it and simulated.

- `contract = :parametric` (model.jl / model_with_relief.jl loaded) returns
  `(prob, F_at, strike, Xmc, index)`, as before.
- `contract = :index` (model_index.jl loaded; `p` must carry `T_joint`, i.e.
  `p = set_index_T(p; pr, re)`) returns `(prob, contract, Xmc)`, where `contract`
  is the object `simulate_`, `sim_step` and `optimal_actions` take (see
  `index_contract`).
"""
function rebuild_model(params,p,Nκ, Nη, Ns_grid, Nb_grid, NΔb_grid, Nquad;insurance=true,strike_type="variable",with_relief=false,contract=:parametric,
                       vf_order=BSpline(Cubic(Line(OnGrid())))) # vf_order: see init in model.jl
    contract in (:parametric, :index) || error("contract must be :parametric or :index, got $contract")
    contract == :index && with_relief && error("relief is not available with the index contract")
    with_relief == has_relief() || error(with_relief ?
        "with_relief = true, but the loaded model has no relief: include src/model_with_relief.jl (in a fresh session) instead of model.jl" :
        "with_relief = false, but model_with_relief.jl is loaded: pass with_relief = true, or restart and include model.jl")
    with_relief && !hasproperty(p, :pR) && error("with relief, p needs pR: include parameters/V2/disaster_relief.jl and " *
        "set p = ComponentArray(merge(NamedTuple(p), (pR = pR,))), as src/run_scenario.jl does")

    ###################################
    ####  Define random variables #####
    ###################################
    # the index model's nodes come from the joint chain, so they resolve the payout
    nq = parse(Int, Nquad)
    X, Xmc = contract == :index ? init_ranom_variables(p; Nquad = nq, T = p.T_joint) :
             with_relief        ? init_ranom_variables_relief(p; Nquad = nq) :
                                  init_ranom_variables(p; Nquad = nq)

    ###############################################
    ####  State and action grids (shared with  ####
    ####  run_scenario.jl, scenario_setup.jl)  ####
    ###############################################
    state_grid = state_grids(params, Ns_grid, Nb_grid, NΔb_grid)
    action_grid = action_grids(Nκ, Nη, p.η_max, insurance)

    if contract == :index
        prob, F_at, η̄_fun = init_sim(action_grid,state_grid,p.δ,p,X; insurer = insurer_pars, Nmc = 20_000, vf_order = vf_order)
        return prob, index_contract(F_at, η̄_fun), Xmc
    end

    #######################################
    ####  Strike and index functions  #####
    #######################################
    strike = make_strike(strike_type) # "fixed" or "variable", set in parameters/V2/universal_params.jl
    index(s, X) = exp(s[1]) + X[1]

    ##################################
    ####  Set up dynamic program  ####
    ##################################
    δ = p.δ
    prob, F_at, strike= init_sim(action_grid,state_grid,δ,p,X,index,strike; insurer = insurer_pars, Nmc = 20_000, vf_order = vf_order)
    return prob, F_at, strike, Xmc, index
end


#####################################################################
### Contracts for the forward simulation.
###
### sim_step, simulate_ and optimal_actions are written once for both
### insurance contracts. What differs between them is collected in a
### NamedTuple with three functions:
###   premium(pop_state, p)          -> η̄, price of coverage ϕ = 1
###   transition(pop_state, η̄, p)    -> the model's state update F at that price
###   realize(pop_state, Xi, ϕ, p)   -> (s_next, ht, ft, wt): next population
###                                     state, harvest, effort and the claim
###                                     paid on coverage ϕ, for random draw Xi
### pop_state = (log stock, Δ log stock, mortality state 1 or 2) before the
### update; Xi = [μZ, μ_P, μ_Ce, recruitment shock, uniform mortality draw].
### `realize` must match the model's F, so the simulation and the solved
### problem agree.
#####################################################################

"""
    parametric_contract(F_at, index, strike, X; Nmc = 50_000, seed = 1234)

Contract object for the parametric model (model.jl). The premium is recomputed
from the insurer capital model at each state (`premium_per_coverage`, integrated
with the problem's quadrature random variables `X`, i.e. `DP.X`), and the claim is
`index_insurance(index(s_next, Xi), strike, ϕ)`.
"""
function parametric_contract(F_at, index, strike, X; Nmc = 50_000, seed = 1234)
    premium(pop_state, p) = premium_per_coverage(pop_state, X, p, index, strike; Nmc = Nmc, seed = seed)[1]
    transition(pop_state, η̄, p) = F_at(η̄, strike(pop_state, p))
    function realize(pop_state, Xi, ϕ, p)
        s_next, ht, ft = update_stock(pop_state, Xi[4:5], p)
        wt = index_insurance(index(s_next, Xi), strike(pop_state, p), ϕ)
        return s_next, ht, ft, wt
    end
    return (premium = premium, transition = transition, realize = realize)
end

"""
    index_contract(F_at, η̄_fun)

Contract object for the index model (model_index.jl), from its `init_sim`'s `F_at`
and premium function `η̄_fun(log stock, Δ log stock, mortality state)`. The
premium depends only on the mortality state. One joint (mortality, payout) draw
from `p.T_joint` gives both the next mortality state and the payout, as in the
model's F, so `p` must carry `T_joint`.
"""
function index_contract(F_at, η̄_fun)
    premium(pop_state, p) = η̄_fun(pop_state[1], pop_state[2], pop_state[3])
    transition(pop_state, η̄, p) = F_at(η̄)
    function realize(pop_state, Xi, ϕ, p)
        j = draw_joint(pop_state[3], p, Xi[5])
        s_next, ht, ft = update_stock(pop_state, Xi[4:5], p, joint_mortality(j) - 1)
        wt = joint_payout(j) ? ϕ : 0.0
        return s_next, ht, ft, wt
    end
    return (premium = premium, transition = transition, realize = realize)
end


# One step of a forward simulation under the optimal policy.
#
# s uses the same convention as the dynamic program:
#   s = [disc, log(savings - s̄), log stock, Δ log stock]
# so an initial state with savings - s̄ = 0.1 is [encode_state(0,0,0), log(0.1), ...]
# (encode_state(Ib, ID, IM) works with or without relief; ID must be 0 without).
#
# `contract` comes from parametric_contract or index_contract (rebuild_model with
# contract = :index returns one). The parametric call
# sim_step(s,p,DP,F_at,index,strike,rng) still works: it builds the parametric
# contract from F_at, index and strike (from rebuild_model).
#
# With disaster relief (model_with_relief.jl loaded) the discrete state also carries
# the declaration flag ID, and relief is paid exactly as in the model's F: `relief`
# (disaster_relief.jl) pays p.Relief from a standing declaration with probability
# p.pR and declares a disaster after a high mortality year, and the payment is added
# to savings before update_savings. Without relief none of this runs: ID is always
# 0 and no relief is paid.
#
# Always returns the same 10-tuple:
#   (s_next, ϕ, w, y, κ, η, IM_next, ξ, Rel, ID_next)
# Rel is the relief paid this period and ID_next the declaration status after it
# (both 0 without relief). Callers that destructure the first 8 still work.
# Once bankrupt, the stock keeps evolving, and the economic outputs are NaN (ϕ, w and
# Rel are 0; a declaration standing at bankruptcy is dropped, as in the model, where
# all bankrupt states are one state).
function sim_step(s,p,DP,contract::NamedTuple,rng)

    # Unpack states with the same helper the model uses, so the conventions match;
    # the budget (including positive y0) is the one u(s,p) and F use
    Ib, budget_constraint, st, pop_state = unpack_state(s,p) # st = savings level
    ID = disaster_flag(s[1]) # 0 without relief

    # draw the random variables up front so the RNG stream does not depend on
    # bankruptcy, or on the model: the relief draw Xi[6] is taken (and ignored)
    # without relief too, so a seed gives the same stock path with and without it
    Xi = [p.μZ, p.μ_P, p.μ_Ce, p.σ_R*randn(rng), rand(rng), rand(rng)]
    _,pt,c_et,_,_,u_relief = Xi

    # Already bankrupt: no decisions, only the stock evolves (no coverage, so no claim)
    if Ib == 1
        s_next,_,_,_ = contract.realize(pop_state, Xi, 0.0, p)
        IM_next = round(Int,s_next[3]) - 1
        st_1 = [encode_state(1,0,IM_next), s[2], s_next[1], s_next[2]]
        return st_1, 0.0, 0.0, NaN, NaN, NaN, IM_next, NaN, 0.0, 0
    end

    if budget_constraint <= 0.0
        error("sim_step: non-positive budget ($budget_constraint) in a non-bankrupt state s = $s")
    end

    # premium per unit of coverage, and the state update at that premium, once
    η̄ = contract.premium(pop_state, p)
    Ft = contract.transition(pop_state, η̄, p)

    # calculate optimal action
    _,u = ValueFunctionIterations.ENPV(s, DP.u(s,DP.p), DP.X, DP.R, Ft, DP.p, DP.δ, DP.V)

    # unpack the actions and check them against the budget
    κt,ηt = u
    ξ = savings(st,κt,ηt) # savings left after consumption and premiums
    if (κt <= 0) | (ηt < 0)
        error("sim_step: consumption must be positive and premiums non-negative (κ = $κt, η = $ηt, s = $s)")
    elseif (κt+ηt) > budget_constraint*(1 + 1e-8) # tolerance: u() and F() round the budget differently
        error("sim_step: κ+η = $(κt+ηt) exceeds the budget $budget_constraint by $(κt+ηt-budget_constraint) (s = $s)")
    end

    # coverage
    ϕ = coverage(η̄,ηt)

    # update population and pay the claim
    s_next,ht,ft,wt = contract.realize(pop_state, Xi, ϕ, p)
    yt = income(ht, ft, pt, c_et)
    IM_next = round(Int,s_next[3]) - 1

    # disaster relief, as in model_with_relief.jl's F: paid from the current
    # declaration, then a new declaration after a high mortality year; the payment
    # is added to savings before they are updated. Skipped without relief.
    ID_next, Rel = has_relief() ? relief(ID, IM_next, u_relief, p) : (0, 0.0)

    # update savings
    st1 = update_savings(st + Rel,κt, ηt, yt, wt, p.y0, p.ks, p.kb)
    if st1 < p.s̄
        print(st1, " ")
        print(st, " ", κt, " ", ηt, " ",yt, " ", p.y0)
    end


    # if the budget constraint is violated, go bankrupt
    # (the mortality state is kept so the stock can keep evolving in the simulation)
    if bankrupt(st1,p.s̄,Ib+1.0)
        st_1 = [encode_state(1,0,IM_next), -6.0, s_next[1], s_next[2]]
        return st_1, ϕ, wt, yt, κt, ηt, IM_next, ξ, Rel, 0
    end
    st_1 = [encode_state(0,ID_next,IM_next), log(st1-p.s̄), s_next[1], s_next[2]]

    return st_1, ϕ, wt, yt, κt, ηt, IM_next, ξ, Rel, ID_next
end

# parametric call, as before
sim_step(s,p,DP,F_at,index,strike,rng) =
    sim_step(s,p,DP,parametric_contract(F_at,index,strike,DP.X),rng)



function simulate_(s0,p,DP,contract::NamedTuple;N=100,seed = 123)

    # initialize the simulation
    rng = Random.Xoshiro(seed)
    st = s0

    # accumulators (entry t holds the outcome of the step from period t-1 to t)
    s_ = zeros(N); b_ = zeros(N); ϕ_ = zeros(N); 
    w_ = zeros(N); y_ = zeros(N); κ_ = zeros(N)
    η_ = zeros(N); M_ = zeros(N); ξ_ = zeros(N)
    R_ = zeros(N); D_ = zeros(N) # relief paid, disaster declared after the step

    for t in 1:N
        st, ϕ, wt, yt, κt, ηt, Mt, ξt, Rt, Dt = sim_step(st,p,DP,contract,rng)
        s_[t]=exp(st[2])+p.s̄ ; b_[t]=exp(st[3])
        ϕ_[t]=ϕ; w_[t]=wt; y_[t]=yt;
        κ_[t]=κt; η_[t]=ηt; M_[t]=Mt; ξ_[t] = ξt
        R_[t]=Rt; D_[t]=Dt
    end

    # R_ and D_ are last so the 9-name destructuring used before relief still works
    return s_, b_, ϕ_, w_, y_, κ_, η_, M_, ξ_, R_, D_
end

# parametric call, as before
simulate_(s0,p,DP,F_at,index,strike;N=100,seed = 123) =
    simulate_(s0,p,DP,parametric_contract(F_at,index,strike,DP.X);N=N,seed=seed)



# Optimal actions in state s, and the claim they would pay with average
# recruitment and a high mortality draw (uniform draw 1 lands in the last state of
# the chain: high mortality, and for the index contract also a payout).
function optimal_actions(s,p,DP,contract::NamedTuple)

    # Unpack states with the same helper the model uses, so the conventions match
    _, _, _, pop_state = unpack_state(s,p) # st = savings level

    # average recruitment, high mortality draw
    Xi = [p.μZ, p.μ_P, p.μ_Ce, 0, 1]

    # premium per unit of coverage, and the state update at that premium, once
    η̄ = contract.premium(pop_state, p)
    Ft = contract.transition(pop_state, η̄, p)

    # calculate optimal action
    _,u = ValueFunctionIterations.ENPV(s, DP.u(s,DP.p), DP.X, DP.R, Ft, DP.p, DP.δ, DP.V)

    κt, ηt = u
        # coverage
    ϕt = coverage(η̄,ηt)

    # insurance payout with average recruitment and high mortality
    _,_,_,wt = contract.realize(pop_state, Xi, ϕt, p)

    return κt, ηt, ϕt, wt
end

# parametric call, as before
optimal_actions(s,p,DP,F_at,index,strike) =
    optimal_actions(s,p,DP,parametric_contract(F_at,index,strike,DP.X))



"""
    actions_on_grid(p, prob, contract; Ns = 15, Nb = 15, smin = 0.025, smax = 7.0,
                    bmin = 0.025, bmax = 1.0, Δb = 0.0, IM = 0, ID = 0)

Optimal actions over a grid of savings - s̄ (`Ns` points from `smin` to `smax`) x
biomass (`Nb` points from `bmin` to `bmax`), for a solvent fisher with Δ log stock
`Δb` and mortality state `IM` (0 typical, 1 high). With relief loaded, `ID = 1`
gives the policy while a disaster is declared (relief pending); without relief ID
must be 0. Works with either contract
(`parametric_contract`, or `index_contract` from `rebuild_model(...; contract = :index)`).
With the index contract the premium depends only on the mortality state, so `IM`
also sets the price of coverage.

Returns `(s_grid, b_grid, κ, η, ϕ, w)`; each action matrix is indexed
[savings, biomass]. `w` is the claim paid on the chosen coverage with average
recruitment and a high mortality draw (see `optimal_actions`).
"""
function actions_on_grid(p, prob, contract::NamedTuple; Ns = 15, Nb = 15,
                         smin = 0.025, smax = 7.0, bmin = 0.025, bmax = 1.0,
                         Δb = 0.0, IM = 0, ID = 0)
    disc = encode_state(0, ID, IM)
    s_grid = range(smin, smax, length = Ns)
    b_grid = range(bmin, bmax, length = Nb)
    κ = zeros(Ns, Nb); η = zeros(Ns, Nb); ϕ = zeros(Ns, Nb); w = zeros(Ns, Nb)
    for (i, s) in enumerate(s_grid), (j, b) in enumerate(b_grid)
        κ[i,j], η[i,j], ϕ[i,j], w[i,j] = optimal_actions([disc, log(s), log(b), Δb], p, prob, contract)
    end
    return s_grid, b_grid, κ, η, ϕ, w
end