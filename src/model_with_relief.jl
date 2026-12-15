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
include("insurnace_contracts.jl")
include("disaster_relief.jl")

# discrete state = (bankrupt, disaster declared, mortality); encode_discrete,
# decode_discrete and unpack_state are defined in state_encoding.jl
const DISCRETE_FLAGS = (:Ib, :ID, :IM)
include("state_encoding.jl")

# simulate_trajectory (stock-only simulations) is in simulate_trajectory.jl,
# loaded by population_model.jl



# `insurer` holds the insurer capital-model parameters (K, n, Q_base, CV, α, τ, c_v),
# see parameters/insurer_capital_model.jl. They are appended to `p`, so `prob.p`
# carries them.
# Premiums come from the capital-cost equilibrium, which is expensive, so they are
# computed once on the same (log stock, Δ log stock, mortality) grid that the Bellman
# equation is solved on. The solver only evaluates `F` at those grid points (the next
# state is only passed to the interpolated value function), so the premiums it uses
# are exact. The interpolation (linear, flat extrapolation) is only used off the grid,
# e.g. when simulating. Returns the problem and the premium interpolation
# η̄(log stock, Δ log stock, mortality state): the price of coverage ϕ = 1.
function init(action_grid,state_grid,δ,p,X,index,strike; insurer = insurer_pars, Nmc = 20_000,
              vf_order = BSpline(Cubic(Line(OnGrid())))) # vf_order: see init in model.jl
              
    p = add_insurer_parameters(p, insurer)

    # unpack grid and set grid for mortlatity and bankruptcy 
    κ_grid,η_grid = action_grid
    s_grid,b_grid,Δb_grid = state_grid 
    m_grid = 1.0:2.0; Ib_grid = 1.0:2.0

    # calculate premiums on the Bellman grid
    η̄_interp = iterpolate_premiums(b_grid,Δb_grid,m_grid,X,p,index,strike; Nmc = Nmc)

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
        disc,st,bt,Δbt=s
        Ib,ID,IM = decode_discrete(disc)
        
        budget_constraint = exp(st)
        if p.y0 > 0.0
            budget_constraint += p.y0
        end
        if (Ib == 1) | (budget_constraint <= 0.0)
            return [0.0; 0.0;;]
        end
        return budget_constraint .* action_grid
    end

    # Define the full state update.
    # State: s = (disc, log(savings - s̄), log stock, Δ log stock), where `disc` encodes
    # (Ib, ID, IM) as described above; the lagged mortality state is IM + 1.
    function F(s,u,X,p)
        disc,st,Xt,ΔXt = s # Unpack states 
        Ib,ID,IM = decode_discrete(disc)
        st = exp(st)+p.s̄
        bankrupt_state = encode_discrete(1,0,0) # all bankrupt states are equivalent

        if Ib == 1 # If bankrupt stay bankrupt skip remaining computations
            return [bankrupt_state, 0.0, 0.0, 0.0]
        end

        Mt_1 = IM + 1.0 # mortality state used by the population model (1 or 2)

        # Unpack actions
        budget_constraint = st - p.s̄
        if p.y0 > 0.0
            budget_constraint += p.y0
        end
        κt,ηt=u 
        if (κt <=0) | (ηt < 0) # Check consumption is positive
            throw("consmption and premiums must be positive")
        elseif (κt+ηt) > budget_constraint*(1 + 1e-10) # tolerance: u() and F() round the budget differently
            throw("κt+ηt must be less than st")
        end 
        Zeps,pt,c_et,Rt,mrng,IRrng = X # random variables, incl. the relief draw

        # calcualte premius and coverage 
        pop_state = [Xt,ΔXt,Mt_1]
        zc = strike(pop_state,p)
        η̄ = η̄_interp(Xt,ΔXt,Mt_1)
        ϕ = coverage(η̄,ηt)

        # update population
        s_next,ht,ft = update_stock(pop_state,X[4:5],p)
        yt = income(ht, ft, pt, c_et)
        IM_next = round(Int,s_next[3]) - 1

        # calcualte insurance 
        wt = index_insurance(index(s_next,X),zc,ϕ)

        # calculate disaster relief: payout from the current declaration, then
        # a new declaration if a high mortality event occurred
        ID_next, Rel = relief(ID,IM_next,IRrng,p)
        st += Rel

        # update savings
        st1 = update_savings(st,κt, ηt, yt, wt, p.y0, p.ks, p.kb)      

        # if budget constaint is violated go bankrupt 
        if bankrupt(st1,p.s̄,Ib+1.0)
            return vcat([bankrupt_state,-6.0],s_next[1:2])
        end 
        
        # combine into sate for next period 
        return [encode_discrete(0,ID_next,IM_next), log(st1-p.s̄), s_next[1], s_next[2]]
    end 

    function R(s,u,X,p)
        Ib,ID,IM = decode_discrete(s[1]) # get bankruptcy
        κt=u[1] # get consumption
        utility(κt,Ib+1.0,p.κ_bankrupt,p.γ)
    end 

    # one continuous grid set per discrete state; bankrupt states have dummy grids
    grids = [decode_discrete(d)[1] == 1 ? [0:1,0:1,0:1] : [s_grid, b_grid, Δb_grid] for d in 1:N_DISCRETE_STATES]
    V = ValueFunction(N_DISCRETE_STATES, grids; order = vf_order)
    prob = DynamicProgram(V, R, F, p, u,  X, δ; solve = false)

    return prob, η̄_interp

end


# The problem for forward simulations (rebuild_model in analysis.jl), as init_sim in
# model.jl: the same u, R and grids as `init`, and an F that agrees with init's F
# exactly, but built from F_core, which takes the premium η̄ and the strike zc as
# arguments so a simulation can price coverage exactly at each state (F_at).
# `init` is kept as it is because the saved solutions were solved with it.
# Returns (prob, F_at, strike).
function init_sim(action_grid,state_grid,δ,p,X,index,strike; insurer = insurer_pars, Nmc = 20_000,
                  vf_order = BSpline(Cubic(Line(OnGrid()))))
    p = add_insurer_parameters(p, insurer)

    κ_grid,η_grid = action_grid
    s_grid,b_grid,Δb_grid = state_grid
    m_grid = 1.0:2.0

    # premiums on the Bellman grid, as in init
    η̄_interp = iterpolate_premiums(b_grid,Δb_grid,m_grid,X,p,index,strike; Nmc = Nmc)

    k=0; action_grid = zeros(2,length(κ_grid)*length(η_grid))
    for (i,j) in Iterators.product(1:length(κ_grid),1:length(η_grid))
        k +=1
        action_grid[:,k] = vcat(κ_grid[i],η_grid[j])
    end
    action_grid=action_grid[:,reshape(mapslices(sum,action_grid,dims = 1).<=1,length(κ_grid)*length(η_grid))]

    function u(s,p)
        disc,st,bt,Δbt=s
        Ib,ID,IM = decode_discrete(disc)
        budget_constraint = exp(st)
        if p.y0 > 0.0
            budget_constraint += p.y0
        end
        if (Ib == 1) | (budget_constraint <= 0.0)
            return [0.0; 0.0;;]
        end
        return budget_constraint .* action_grid
    end

    # init's F, with the premium η̄ and strike zc passed in.
    # Xi = [basis risk, price, cost of effort, recruitment deviation,
    #       mortality draw, relief draw]
    function F_core(s,u,Xi,p,η̄,zc)
        disc,st,Xt,ΔXt = s
        Ib,ID,IM = decode_discrete(disc)
        st = exp(st)+p.s̄
        bankrupt_state = encode_discrete(1,0,0) # all bankrupt states are equivalent

        if Ib == 1
            return [bankrupt_state, 0.0, 0.0, 0.0]
        end

        Mt_1 = IM + 1.0

        budget_constraint = st - p.s̄
        if p.y0 > 0.0
            budget_constraint += p.y0
        end
        κt,ηt=u
        if (κt <=0) | (ηt < 0)
            throw("consmption and premiums must be positive")
        elseif (κt+ηt) > budget_constraint*(1 + 1e-10)
            throw("κt+ηt must be less than st")
        end
        Zeps,pt,c_et,Rt,mrng,IRrng = Xi

        pop_state = [Xt,ΔXt,Mt_1]
        ϕ = coverage(η̄,ηt)

        s_next,ht,ft = update_stock(pop_state,Xi[4:5],p)
        yt = income(ht, ft, pt, c_et)
        IM_next = round(Int,s_next[3]) - 1

        wt = index_insurance(index(s_next,Xi),zc,ϕ)

        # relief: payout from the current declaration, then a new declaration
        # if a high mortality event occurred
        ID_next, Rel = relief(ID,IM_next,IRrng,p)
        st += Rel

        st1 = update_savings(st,κt, ηt, yt, wt, p.y0, p.ks, p.kb)

        if bankrupt(st1,p.s̄,Ib+1.0)
            return vcat([bankrupt_state,-6.0],s_next[1:2])
        end
        return [encode_discrete(0,ID_next,IM_next), log(st1-p.s̄), s_next[1], s_next[2]]
    end

    F_at(η̄, zc) = (s,u,Xi,p) -> F_core(s,u,Xi,p,η̄,zc)

    function F(s,u,Xi,p)
        disc,st,Xt,ΔXt = s
        Ib,ID,IM = decode_discrete(disc)
        pop_state = [Xt,ΔXt,IM + 1.0]
        F_core(s,u,Xi,p,η̄_interp(Xt,ΔXt,IM + 1.0),strike(pop_state,p))
    end

    function R(s,u,X,p)
        Ib,ID,IM = decode_discrete(s[1])
        κt=u[1]
        utility(κt,Ib+1.0,p.κ_bankrupt,p.γ)
    end

    grids = [decode_discrete(d)[1] == 1 ? [0:1,0:1,0:1] : [s_grid, b_grid, Δb_grid] for d in 1:N_DISCRETE_STATES]
    V = ValueFunction(N_DISCRETE_STATES, grids; order = vf_order)
    prob = DynamicProgram(V, R, F, p, u,  X, δ; solve = false)

    return prob, F_at, strike
end


