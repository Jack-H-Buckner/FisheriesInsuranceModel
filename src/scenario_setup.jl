#####################################################################
#####################################################################
### State and action grids shared by every solve: src/run_scenario.jl
### (parametric, relief and index contracts) and rebuild_model in
### src/analysis.jl. Keeping them in one place means every model is
### solved on the same grids, so results are directly comparable, and
### a grid change cannot reach one model but not another.
### Jack H. Buckner, Oregon State University, 2025
#####################################################################
#####################################################################

# Accept grid sizes as integers or as command-line strings.
_gridsize(n::Integer) = Int(n)
_gridsize(n::AbstractString) = parse(Int, n)

"""
    state_grids(params, Ns, Nb, NΔb) -> [s_grid, b_grid, Δb_grid]

Grids for log(savings - s̄), log stock and Δ log stock. The stock bounds depend on
the life history, read from the parameter-file name `params` (`"short"` or
`"long"` in the name; anything else gets the intermediate bounds). Sizes may be
integers or strings.
"""
function state_grids(params, Ns, Nb, NΔb)
    Ns = _gridsize(Ns); Nb = _gridsize(Nb); NΔb = _gridsize(NΔb)
    bmax = 0.5; bmin = -3.5
    Δbmax = 1.25; Δbmin = -1.0
    if occursin("short", params)
        bmax = 1.0; bmin = -3.0
        Δbmax = 2; Δbmin = -1.25
    elseif occursin("long", params)
        bmax = 0.0; bmin = -4.5
        Δbmax = 0.75; Δbmin = -0.75
    end
    b_grid = bmin:((bmax-bmin)/(Nb-1)):bmax
    Δb_grid = Δbmin:((Δbmax-Δbmin)/(NΔb-1)):Δbmax
    smax = 2.5; smin = -4.0
    s_grid = smin:((smax-smin)/(Ns-1)):smax
    return [s_grid, b_grid, Δb_grid]
end

"""
    action_grids(Nκ, Nη, η_max, insurance) -> [κ_grid, η_grid]

Grids for the consumption share κ and the premium share η (both as shares of the
budget). Without insurance the η grid is the single point 0. Sizes may be
integers or strings.
"""
function action_grids(Nκ, Nη, η_max, insurance)
    Nκ = _gridsize(Nκ); Nη = _gridsize(Nη)
    κmin = 0.01; κmax = 0.99
    κ_grid = κmin:((κmax-κmin)/(Nκ-1)):κmax
    ηmin = 0.0; ηmax = η_max
    η_grid = insurance ? collect(ηmin:((ηmax-ηmin)/(Nη-1)):ηmax) : [0.0]
    return [κ_grid, η_grid]
end
