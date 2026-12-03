using Pkg, Random
using Plots, DataFrames, CSV
include("../src/model.jl"); include("../src/plotting.jl")
include("../src/insurnace_contracts.jl")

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



function rebuild_model(params,p,Nκ, Nη, Ns_grid, Nb_grid, NΔb_grid, Nquad;insurance=true,strike_type="variable",with_relief=false)

    #println("analysis $analysis, scenario $tag: insurance = $insurance, relief = $with_relief, strike_type = $strike_type, ξ = $(p.ξ)")
    ###################################
    ####  Define random variables #####
    ###################################
    nq = parse(Int, Nquad)
    X, Xmc = with_relief ? init_ranom_variables_relief(p; Nquad = nq) :
                           init_ranom_variables(p; Nquad = nq)

    ######################################
    ####  Define state varible grids #####
    ######################################
    bmax = 0.5; bmin = -3.5; Nb_grid = parse(Int, Nb_grid)
    Δbmax = 1.25; Δbmin = -1.0; NΔb_grid = parse(Int, NΔb_grid)
    if occursin("short", params)
        bmax = 1.0; bmin = -3.0
        Δbmax = 2; Δbmin = -1.25
    elseif occursin("long", params)
        bmax = 0.0; bmin = -4.5
        Δbmax = 0.75; Δbmin = -0.75
    end
    b_grid = bmin:((bmax-bmin)/(Nb_grid-1)):bmax
    Δb_grid = Δbmin:((Δbmax-Δbmin)/(NΔb_grid-1)):Δbmax
    smax = 2.5; smin = -4.0; Ns_grid = parse(Int, Ns_grid)
    s_grid = smin:((smax-smin)/(Ns_grid-1)):smax
    state_grid = [s_grid, b_grid, Δb_grid]

    ###############################
    ####  Define action grid  #####
    ###############################
    κmin = 0.01; κmax = 0.99; Nκ = parse(Int, Nκ)
    κ_grid = κmin:((κmax-κmin)/(Nκ-1)):κmax
    ηmin = 0.0; ηmax = p.η_max; Nη = parse(Int, Nη)
    η_grid = insurance ? collect(ηmin:((ηmax-ηmin)/(Nη-1)):ηmax) : [0.0]
    action_grid = [κ_grid, η_grid]

    #######################################
    ####  Strike and index functions  #####
    #######################################
    strike = make_strike(strike_type) # "fixed" or "variable", set in parameters/V2/universal_params.jl
    index(s, X) = exp(s[1]) + X[1]

    ##################################
    ####  Set up dynamic program  ####
    ##################################
    δ = p.δ
    prob, F_at, strike= init_sim(action_grid,state_grid,δ,p,X,index,strike; insurer = insurer_pars, Nmc = 20_000)
    return prob, F_at, strike, Xmc, index
end


# One step of a forward simulation under the optimal policy.
#
# s uses the same convention as the dynamic program:
#   s = [disc, log(savings - s̄), log stock, Δ log stock]
# so an initial state with savings - s̄ = 0.1 is [encode_discrete(0,0), log(0.1), ...].
#
# F_at, index and strike are passed in explicitly (F_at and strike from rebuild_model,
# index from rebuild_model's fifth return value) instead of being read from globals.
#
# Always returns the same 8-tuple:
#   (s_next, ϕ, w, y, κ, η, IM_next, ξ)
# Once bankrupt, the stock keeps evolving, and the economic outputs are NaN (ϕ and w are 0).
function sim_step(s,p,DP,F_at,index,strike,rng)

    # Unpack states with the same helper the model uses, so the conventions match
    Ib, budget_constraint, st, pop_state = unpack_state(s,p) # st = savings level
    if p.y0 > 0.0 # mirror u(s,p) in init_sim
        budget_constraint += p.y0
    end

    # draw the random variables up front so the RNG stream does not depend on bankruptcy
    Xi = [p.μZ, p.μ_P, p.μ_Ce, p.σ_R*randn(rng), rand(rng)]
    _,pt,c_et,Rt,mrng = Xi

    # Already bankrupt: no decisions, only the stock evolves
    if Ib == 1
        s_next,_,_ = update_stock(pop_state,[Rt,mrng],p)
        IM_next = round(Int,s_next[3]) - 1
        st_1 = [encode_discrete(1,IM_next), s[2], s_next[1], s_next[2]]
        return st_1, 0.0, 0.0, NaN, NaN, NaN, IM_next, NaN
    end

    if budget_constraint <= 0.0
        error("sim_step: non-positive budget ($budget_constraint) in a non-bankrupt state s = $s")
    end

    # Calculate strike and premium costs once
    η̄, El = premium_per_coverage(pop_state,DP.X,p,index,strike; Nmc = 50_000, seed = 1234)
    zc = strike(pop_state,p)
    Ft = F_at(η̄,zc)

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

    # update population
    s_next,ht,ft = update_stock(pop_state,[Rt,mrng],p)
    yt = income(ht, ft, pt, c_et)
    IM_next = round(Int,s_next[3]) - 1

    # insurance payout
    wt = index_insurance(index(s_next,Xi),zc,ϕ)

    # update savings
    st1 = update_savings(st,κt, ηt, yt, wt, p.y0, p.ks, p.kb)
    if st1 < p.s̄
        print(st1, " ")
        print(st, " ", κt, " ", ηt, " ",yt, " ", p.y0)
    end
    

    # if the budget constraint is violated, go bankrupt
    # (the mortality state is kept so the stock can keep evolving in the simulation)
    if bankrupt(st1,p.s̄,Ib+1.0)
        st_1 = [encode_discrete(1,IM_next), -6.0, s_next[1], s_next[2]]
        return st_1, ϕ, wt, yt, κt, ηt, IM_next, ξ
    end
    st_1 = [encode_discrete(0,IM_next), log(st1-p.s̄), s_next[1], s_next[2]]
    
    return st_1, ϕ, wt, yt, κt, ηt, IM_next, ξ
end



function simulate_(s0,p,DP,F_at,index,strike;N=100,seed = 123)

    # initialize the simulation
    rng = Random.Xoshiro(seed)
    st = s0

    # accumulators (entry t holds the outcome of the step from period t-1 to t)
    s_ = zeros(N); b_ = zeros(N); ϕ_ = zeros(N); 
    w_ = zeros(N); y_ = zeros(N); κ_ = zeros(N)
    η_ = zeros(N); M_ = zeros(N); ξ_ = zeros(N)

    for t in 1:N
        st, ϕ, wt, yt, κt, ηt, Mt, ξt = sim_step(st,p,DP,F_at,index,strike,rng)
        s_[t]=exp(st[2])+p.s̄ ; b_[t]=exp(st[3])
        ϕ_[t]=ϕ; w_[t]=wt; y_[t]=yt;
        κ_[t]=κt; η_[t]=ηt; M_[t]=Mt; ξ_[t] = ξt
    end 

    return s_, b_, ϕ_, w_, y_, κ_, η_, M_, ξ_
end 



function optimal_actions(s,p,DP,F_at,index,strike)

    # Unpack states with the same helper the model uses, so the conventions match
    _, _, _, pop_state = unpack_state(s,p) # st = savings level

    # draw the random variables up front so the RNG stream does not depend on bankruptcy
    Xi = [p.μZ, p.μ_P, p.μ_Ce, 0, 1]
    _,pt,c_et,Rt,mrng = Xi

    # Calculate strike and premium costs once
    η̄, El = premium_per_coverage(pop_state,DP.X,p,index,strike; Nmc = 50_000, seed = 1234)
    zc = strike(pop_state,p)
    Ft = F_at(η̄,zc)

    # calculate optimal action
    _,u = ValueFunctionIterations.ENPV(s, DP.u(s,DP.p), DP.X, DP.R, Ft, DP.p, DP.δ, DP.V)

    κt, ηt = u
        # coverage
    ϕt = coverage(η̄,ηt)

    # update population
    s_next,ht,ft = update_stock(pop_state,[Rt,mrng],p) # average recruitments and high mortaltiy 

    # insurance payout
    wt = index_insurance(index(s_next,Xi),zc,ϕt)

    return κt, ηt, ϕt, wt
end 