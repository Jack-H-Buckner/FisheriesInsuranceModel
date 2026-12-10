#####################################################################
#####################################################################
### This file combines the population model, income model, and 
### insurance contracts to define the fisheries insurance demand model.
### and uses the ValueFunctionIterations.jl package to solve the model.
###
### The full model is defined in model.jl. I have chosen to split the 
### code in this way to keep individual files from being too long.  
### Jack H. Buckner, Oregon State University, 2025
#####################################################################
#####################################################################

using ValueFunctionIterations, Interpolations, StatsBase, Distributions

include("population_model.jl")
include("income_model.jl")
include("random_variables.jl")
include("insurer_capital_model.jl")
include("index_contracts.jl")

# discrete state = (bankrupt, mortality); encode_discrete, decode_discrete and
# unpack_state are defined in state_encoding.jl
const DISCRETE_FLAGS = (:Ib, :IM)
include("state_encoding.jl")

# simulate_trajectory (stock-only simulations) is in simulate_trajectory.jl,
# loaded by population_model.jl



# Index-contract version of init in model.jl.
# `p` must carry the joint (mortality, payout) chain p.T_joint (set_index_T) next to
# the 2x2 mortality chain p.T, and `X` must be built from p.T_joint
# (init_ranom_variables(p; T = p.T_joint)) so its nodes resolve the payout states.
# `insurer` holds the insurer capital-model parameters (K, n, Q_base, CV, α, τ, c_v),
# see parameters/V2/insurer_capital_model.jl. They are appended to `p`, so `prob.p`
# carries them.
# The premium depends only on the carried mortality state, so the two premiums are
# computed once here (index_premiums) and looked up in F. Returns the problem and
# the premium function η̄(log stock, Δ log stock, mortality state): the price of
# coverage ϕ = 1 (the stock arguments are ignored).
# Unlike the parametric init there is no `index` or `strike` argument: the payout is
# the joint draw, not a function of the stock.
function init(action_grid,state_grid,δ,p,X; insurer = insurer_pars, Nmc = 20_000,
              vf_order = BSpline(Cubic(Line(OnGrid())))) # vf_order: see init in model.jl
    check_index_chain(p) # p.T_joint must sum out to p.T, see index_contracts.jl
    p = add_insurer_parameters(p, insurer)

    # unpack grid and set grid for mortlatity and bankruptcy
    κ_grid,η_grid = action_grid
    s_grid,b_grid,Δb_grid = state_grid

    # premiums per unit of coverage, one per mortality state
    η̄_interp, _ = index_premiums(p; Nmc = Nmc, seed = 1)

    # set up the action grid 
    k=0; action_grid = zeros(2,length(κ_grid)*length(η_grid))
    for (i,j) in Iterators.product(1:length(κ_grid),1:length(η_grid))
        k +=1
        action_grid[:,k] = vcat(κ_grid[i],η_grid[j]) 
    end
    action_grid=action_grid[:,reshape(mapslices(sum,action_grid,dims = 1).<=1,length(κ_grid)*length(η_grid))]

    # Scale action grid so actions dd up to th budget constraint
    # and if bankrupts don't both searching over actions 
    function u(s,p) 

        bankruptcy,budget_constraint,_,_ = unpack_state(s,p) # budget includes positive y0
        if (bankruptcy == 1) | (budget_constraint <= 0.0)
            return [0.0; 0.0;;]
        end
        return budget_constraint .* action_grid
    end

    # Define the full state update.
    # State: s = (disc, log(savings - s̄), log stock, Δ log stock), where `disc` encodes
    # (Ib, IM) as described above; the lagged mortality state is IM + 1.
    function F(s,u,X,p)

        bankruptcy,budget_constraint,st,pop_state=unpack_state(s,p)
        bankrupt_state = encode_discrete(1,0) # all bankrupt states are equivalent

        if bankruptcy == 1 # If bankrupt stay bankrupt skip remaining computations
            return [bankrupt_state, 0.0, 0.0, 0.0]
        end

        κt,ηt=u
        if (κt <=0) | (ηt < 0) # Check consumption is positive
            throw("consmption and premiums must be positive")
        elseif (κt+ηt) > budget_constraint*(1 + 1e-10) # tolerance: u() and F() round the budget differently
            throw("κt+ηt must be less than st")
        end 

        # unpack population states and ramdm variable
        _,pt,c_et,_,M_rng =  X
        Xt,ΔXt,Mt_1 = pop_state

        # calcualte premius and coverage
        η̄ = η̄_interp(Xt,ΔXt,Mt_1)
        ϕ = coverage(η̄,ηt)

        # one joint (mortality, payout) draw from p.T_joint drives both the stock and
        # the payout, so they are always consistent (the basis risk is in T_joint)
        j = draw_joint(Mt_1, p, M_rng)
        IM_next = joint_mortality(j) - 1

        # update population with the drawn mortality state (known-mortality method
        # of update_stock, population_model.jl)
        s_next,ht,ft = update_stock(pop_state,X[4:5],p,IM_next)
        yt = income(ht, ft, pt, c_et)

        # calcualte insurance: pays ϕ (1 per unit of coverage) in a payout state
        wt = joint_payout(j) ? ϕ : 0.0

        # update savings
        st1 = update_savings(st,κt, ηt, yt, wt, p.y0, p.ks, p.kb)

        # if budget constaint is violated go bankrupt 
        if bankrupt(st1,p.s̄,bankruptcy+1.0)
            return [bankrupt_state, -6.0, s_next[1], s_next[2]]
        end
        return [encode_discrete(0,IM_next), log(st1-p.s̄), s_next[1], s_next[2]]
    end

    function R(s,u,X,p)
        bankruptcy,_,_,_=unpack_state(s,p)
        κt=u[1] # get consumption
        utility(κt,bankruptcy+1.0,p.κ_bankrupt,p.γ)
    end 

    # one continuous grid set per discrete state; bankrupt states have dummy grids
    grids = [decode_discrete(d)[1] == 1 ? [0:1,0:1,0:1] : [s_grid, b_grid, Δb_grid] for d in 1:N_DISCRETE_STATES]
    V = ValueFunction(N_DISCRETE_STATES, grids; order = vf_order)
    prob = DynamicProgram(V, R, F, p, u,  X, δ; solve = false)

    return prob, η̄_interp

end 




# Index-contract version of init_sim in model.jl (used by the analysis code): the
# same problem as init, plus F_at(η̄), the state update at a given premium η̄.
# Requirements on p and X as for init. Returns (prob, F_at, η̄_interp), where
# η̄_interp(log stock, Δ log stock, mortality state) is the premium function from init.
function init_sim(action_grid,state_grid,δ,p,X; insurer = insurer_pars, Nmc = 20_000,
                  vf_order = BSpline(Cubic(Line(OnGrid()))))
    check_index_chain(p) # p.T_joint must sum out to p.T, see index_contracts.jl
    p = add_insurer_parameters(p, insurer)

    # unpack grid and set grid for mortlatity and bankruptcy
    κ_grid,η_grid = action_grid
    s_grid,b_grid,Δb_grid = state_grid

    # premiums per unit of coverage, one per mortality state
    η̄_interp, _ = index_premiums(p; Nmc = Nmc, seed = 1)


    # set up the action grid 
    k=0; action_grid = zeros(2,length(κ_grid)*length(η_grid))
    for (i,j) in Iterators.product(1:length(κ_grid),1:length(η_grid))
        k +=1
        action_grid[:,k] = vcat(κ_grid[i],η_grid[j]) 
    end
    action_grid=action_grid[:,reshape(mapslices(sum,action_grid,dims = 1).<=1,length(κ_grid)*length(η_grid))]

    # Scale action grid so actions dd up to th budget constraint
    # and if bankrupts don't both searching over actions 
    function u(s,p) 

        bankruptcy,budget_constraint,_,_ = unpack_state(s,p) # budget includes positive y0, as in init
        if (bankruptcy == 1) | (budget_constraint <= 0.0)
            return [0.0; 0.0;;]
        end
        return budget_constraint .* action_grid
    end

    # Define the full state update.
    # State: s = (disc, log(savings - s̄), log stock, Δ log stock), where `disc` encodes
    # (Ib, IM) as described above; the lagged mortality state is IM + 1.
    function F_core(s,u,Xi,p,η̄)


        bankruptcy,budget_constraint,st,pop_state=unpack_state(s,p)
        bankrupt_state = encode_discrete(1,0) # all bankrupt states are equivalent

        if bankruptcy == 1 # If bankrupt stay bankrupt skip remaining computations
            return [bankrupt_state, 0.0, 0.0, 0.0]
        end

        κt,ηt=u
        if (κt <=0) | (ηt < 0) # Check consumption is positive
            throw("consmption and premiums must be positive")
        elseif (κt+ηt) > budget_constraint*(1 + 1e-10) # tolerance: u() and F() round the budget differently
            throw("κt+ηt must be less than st")
        end 

        # unpack pop state and random variable
        _,pt,c_et,_,M_rng =  Xi
        Mt_1 = pop_state[3]

        ϕ = coverage(η̄,ηt)

        # one joint (mortality, payout) draw from p.T_joint drives both the stock and
        # the payout, as in init's F
        j = draw_joint(Mt_1, p, M_rng)
        IM_next = joint_mortality(j) - 1

        # update population with the drawn mortality state
        s_next,ht,ft = update_stock(pop_state,Xi[4:5],p,IM_next)
        yt = income(ht, ft, pt, c_et)

        # calcualte insurance: pays ϕ (1 per unit of coverage) in a payout state
        wt = joint_payout(j) ? ϕ : 0.0

        # update savings
        st1 = update_savings(st,κt, ηt, yt, wt, p.y0, p.ks, p.kb)

        # if budget constaint is violated go bankrupt 
        if bankrupt(st1,p.s̄,bankruptcy+1.0)
            return [bankrupt_state, -6.0, s_next[1], s_next[2]]
        end
        return [encode_discrete(0,IM_next), log(st1-p.s̄), s_next[1], s_next[2]]
    end

    F_at(η̄) = (s,u,Xi,p) -> F_core(s,u,Xi,p,η̄)

    function F(s,u,Xi,p)
        _,_,_,pop_state=unpack_state(s,p)
        Xt,ΔXt,Mt_1 = pop_state
        η̄ = η̄_interp(Xt,ΔXt,Mt_1)
        F_core(s,u,Xi,p,η̄)
    end

    function R(s,u,X,p)
        bankruptcy,_,_,_=unpack_state(s,p)
        κt=u[1] # get consumption
        utility(κt,bankruptcy+1.0,p.κ_bankrupt,p.γ)
    end 

    
    # one continuous grid set per discrete state; bankrupt states have dummy grids
    grids = [decode_discrete(d)[1] == 1 ? [0:1,0:1,0:1] : [s_grid, b_grid, Δb_grid] for d in 1:N_DISCRETE_STATES]
    V = ValueFunction(N_DISCRETE_STATES, grids; order = vf_order)
    prob = DynamicProgram(V, R, F, p, u,  X, δ; solve = false)

    return prob, F_at, η̄_interp

end 
