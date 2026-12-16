using Pkg, Random, CairoMakie
Pkg.activate("../.")
Pkg.instantiate()
using Plots, DataFrames, CSV
include("../src/model.jl"); include("../src/plotting.jl")


function coverage_levels(params)
    #params = "no_RA_short"
    Nκ = "20"; Nη = "20"; Ns_grid = "20"; Nb_grid = "20"; NΔb_grid = "3"; Nquad = "10"
    include("../src/model.jl"); include("../src/plotting.jl")
    include("../src/insurnace_contracts.jl")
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

    # stock 
    Random.seed!(1234)
    b_grid = bmin:((bmax-bmin)/(Nb_grid-1)):bmax
    Δb_grid = Δbmin:((Δbmax-Δbmin)/(NΔb_grid-1)):Δbmax


    # savings 
    smax = log(2.0); smin = -2.5; Ns_grid = parse(Int,Ns_grid)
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
    states = prob.V.states[:,prob.V.states[1,:].==1]

    dims = prob.V.Bslines[1].dims

    ##################################
    ####  load in solutions       ####
    ##################################
    load_solution(prob,"../results/$params/sol.jld2")

    ##################################
    ####  calcaulte policy        ####
    ##################################

    u_opt = ValueFunctionIterations.policy(states,prob.u,prob.X,prob.R,prob.F,prob.p,prob.δ,prob.V)
    η_s = reshape(u_opt[2,:],dims...)
    η̄_s =  mapslices(s -> price_per_exposure(El(s[3],s[4],s[5]),prob.p.cf,prob.p.cv),states,dims = 1)
    η̄_s = reshape(η̄_s,dims...)
    u = [1e-10,0.0]
    function insurance_claims(s)
        nodes = prob.X(s,prob.p).nodes
        weights = prob.X(s,prob.p).weights
        weights = weights[nodes[5,:].==1.0] 
        weights = weights ./ sum(weights)
        nodes = nodes[:,nodes[5,:].==1.0] 
        claim = mapslices(x -> index_insurance(index(prob.F(s,u,x,prob.p)[3:5],[0.0]),strike(s,prob.p),1,1), nodes, dims = 1)
        sum(claim' .* weights )
    end 
    claims =  mapslices(s -> insurance_claims(s),states,dims = 1)
    claims = reshape(claims,dims...)

    return η_s, η̄_s, claims, state_grid
end 


function main()
    # calcualte policy risk averse
    η_s_short, η̄_s_short, claims_short, state_grid_short = coverage_levels("RA_short")
    η_s_intermediate, η̄_s_intermediate, claims_intermediate, state_grid_intermediate = coverage_levels("RA_intermidiate")
    η_s_long, η̄_s_long, claims_long, state_grid_long = coverage_levels("RA_long")

    # Plot claims 
    coverage_short = η_s_short./η̄_s_short
    coverage_intermediate = η_s_intermediate./η̄_s_intermediate
    coverage_long = η_s_long./η̄_s_long

    f = Figure(size = (800,450))
    ax1 = CairoMakie.Axis(f[1, 1], title = "Fast life history", ylabel = "Savings", 
                xticklabelsize = 0, xticksize = 0, titlesize = 18,ylabelsize = 18,yticklabelsize = 16)
    ax2 = CairoMakie.Axis(f[1, 2], title = "Intermediate life history",
                xticklabelsize = 0, xticksize = 0,yticklabelsize=0,yticksize=0, titlesize = 18)
    ax3 = CairoMakie.Axis(f[1, 3], title = "Slow life history", 
                xticklabelsize = 0, xticksize = 0,yticklabelsize=0,yticksize=0, titlesize = 18)

    centers_x = collect(exp.(state_grid_short[1]))
    centers_y = collect(exp.(state_grid_short[2]))
    ind = 2
    data1 = coverage_short[:,:,ind ,1].*claims_short[:,:,ind ,1].+0.1
    data2 = coverage_intermediate[:,:,ind ,1].*claims_intermediate[:,:,ind ,1].+0.1
    data3 = coverage_long[:,:,ind ,1].*claims_long[:,:,ind ,1].+0.1

    scale = ReversibleScale(x -> log(x), x -> exp(x))
    hm = CairoMakie.heatmap!(ax1, centers_y,  centers_x, data1';colorscale = scale,colorrange = (0.1,7.0))
    hm = CairoMakie.heatmap!(ax2, centers_y,  centers_x, data2';colorscale = scale,colorrange = (0.1,7.0))
    hm = CairoMakie.heatmap!(ax3, centers_y,  centers_x, data3';colorscale = scale,colorrange = (0.1,7.0))
    CairoMakie.Colorbar(f[1, 4], hm,  label = "Claims (log)", ticks = [0.2, 1.0, 4.0], labelsize = 18, ticklabelsize = 16)

    # plot premiums
    ax1 = CairoMakie.Axis(f[2, 1], xlabel = "Stock", ylabel = "Savings",
            ylabelsize = 18,xlabelsize = 18,xticklabelsize = 16,yticklabelsize = 16)
    ax2 = CairoMakie.Axis(f[2, 2],  xlabel = "Stock",
                yticklabelsize=0,yticksize=0,ylabelsize = 18,xlabelsize = 18,xticklabelsize = 16)
    ax3 = CairoMakie.Axis(f[2, 3],  xlabel = "Stock",
                yticklabelsize=0,yticksize=0,ylabelsize = 18,xlabelsize = 18,xticklabelsize = 16)

    centers_x = collect(exp.(state_grid_short[1]))
    centers_y = collect(exp.(state_grid_short[2]))
    ind = 2
    data1 = η_s_short[:,:,2,1].+0.01
    data2 = η_s_intermediate[:,:,2,1].+0.01
    data3 = η_s_long[:,:,2,1].+0.01

    scale = ReversibleScale(x -> log(x), x -> exp(x))
    hm = CairoMakie.heatmap!(ax1, centers_y,  centers_x, data1';colorscale = scale,colorrange = (0.01,0.3))
    hm = CairoMakie.heatmap!(ax2, centers_y,  centers_x, data2';colorscale = scale,colorrange = (0.01,0.3))
    hm = CairoMakie.heatmap!(ax3, centers_y,  centers_x, data3';colorscale = scale,colorrange = (0.01,0.3))
    CairoMakie.Colorbar(f[2, 4], hm,  label = "Premiums (log)", labelsize = 18, ticklabelsize = 16)
    CairoMakie.save("policy_figure_risk_averse.png",f)

    # calcualte policy no risk aversion
    η_s_short, η̄_s_short, claims_short, state_grid_short = coverage_levels("no_RA_short")
    η_s_intermediate, η̄_s_intermediate, claims_intermediate, state_grid_intermediate = coverage_levels("no_RA_intermidiate")
    η_s_long, η̄_s_long, claims_long, state_grid_long = coverage_levels("no_RA_long")

    # Plot claims 
    coverage_short = η_s_short./η̄_s_short
    coverage_intermediate = η_s_intermediate./η̄_s_intermediate
    coverage_long = η_s_long./η̄_s_long

    f = Figure(size = (800,450))
    ax1 = CairoMakie.Axis(f[1, 1], title = "Fast life history", ylabel = "Savings", 
                xticklabelsize = 0, xticksize = 0, titlesize = 18,ylabelsize = 18,yticklabelsize = 16)
    ax2 = CairoMakie.Axis(f[1, 2], title = "Intermediate life history",
                xticklabelsize = 0, xticksize = 0,yticklabelsize=0,yticksize=0, titlesize = 18)
    ax3 = CairoMakie.Axis(f[1, 3], title = "Slow life history", 
                xticklabelsize = 0, xticksize = 0,yticklabelsize=0,yticksize=0, titlesize = 18)

    centers_x = collect(exp.(state_grid_short[1]))
    centers_y = collect(exp.(state_grid_short[2]))
    ind = 2
    data1 = coverage_short[:,:,ind ,1].*claims_short[:,:,ind ,1].+0.1
    data2 = coverage_intermediate[:,:,ind ,1].*claims_intermediate[:,:,ind ,1].+0.1
    data3 = coverage_long[:,:,ind ,1].*claims_long[:,:,ind ,1].+0.1

    scale = ReversibleScale(x -> log(x), x -> exp(x))
    hm = CairoMakie.heatmap!(ax1, centers_y,  centers_x, data1';colorscale = scale,colorrange = (0.1,7.0))
    hm = CairoMakie.heatmap!(ax2, centers_y,  centers_x, data2';colorscale = scale,colorrange = (0.1,7.0))
    hm = CairoMakie.heatmap!(ax3, centers_y,  centers_x, data3';colorscale = scale,colorrange = (0.1,7.0))
    CairoMakie.Colorbar(f[1, 4], hm,  label = "Claims (log)", ticks = [0.2, 1.0, 4.0], labelsize = 18, ticklabelsize = 16)

    # plot premiums
    ax1 = CairoMakie.Axis(f[2, 1], xlabel = "Stock", ylabel = "Savings",
            ylabelsize = 18,xlabelsize = 18,xticklabelsize = 16,yticklabelsize = 16)
    ax2 = CairoMakie.Axis(f[2, 2],  xlabel = "Stock",
                yticklabelsize=0,yticksize=0,ylabelsize = 18,xlabelsize = 18,xticklabelsize = 16)
    ax3 = CairoMakie.Axis(f[2, 3],  xlabel = "Stock",
                yticklabelsize=0,yticksize=0,ylabelsize = 18,xlabelsize = 18,xticklabelsize = 16)

    centers_x = collect(exp.(state_grid_short[1]))
    centers_y = collect(exp.(state_grid_short[2]))
    ind = 2
    data1 = η_s_short[:,:,2,1].+0.01
    data2 = η_s_intermediate[:,:,2,1].+0.01
    data3 = η_s_long[:,:,2,1].+0.01

    scale = ReversibleScale(x -> log(x), x -> exp(x))
    hm = CairoMakie.heatmap!(ax1, centers_y,  centers_x, data1';colorscale = scale,colorrange = (0.01,0.3))
    hm = CairoMakie.heatmap!(ax2, centers_y,  centers_x, data2';colorscale = scale,colorrange = (0.01,0.3))
    hm = CairoMakie.heatmap!(ax3, centers_y,  centers_x, data3';colorscale = scale,colorrange = (0.01,0.3))
    CairoMakie.Colorbar(f[2, 4], hm,  label = "Premiums (log)", labelsize = 18, ticklabelsize = 16)
    CairoMakie.save("policy_figure_risk_averse.png",f)

end 
main()