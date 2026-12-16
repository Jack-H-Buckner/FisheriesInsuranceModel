#####################################################################
### Figure: how wrong are expected losses when the insurer assumes the
### fleet fishes at the harvest control rule, compared with the true model
### where the fleet is cost sensitive (profit maximizing effort)?
### Intermediate life history with cost of effort μ_Ce = 24; the price is
### recalibrated so that average income equals 1.
###
### El_ins  : expected losses E[max(0, strike - index)] under the control rule
###           (update_stock_control_rule), as the insurer prices them
### El_true : the same under profit maximizing effort (update_stock)
### The capital loading in the premium is c_k * El_ins (premium =
### (1 + c_v + c_k) * El), with c_k from the insurer capital model.
###
### Outputs: figures/outputs/expected_loss_mispricing_maps.png  (heatmaps)
###          figures/outputs/expected_loss_mispricing_lines.png (flat stock, Δb = 0)
###          figures/outputs/expected_loss_mispricing_premium.png (components vs premium)
#####################################################################

using Pkg, Random
Pkg.activate(joinpath(@__DIR__, ".."))
using Distributions, Statistics, StatsBase, Roots, Plots
include(joinpath(@__DIR__, "../src/model.jl"))
include(joinpath(@__DIR__, "../src/insurer_capital_model.jl"))
include(joinpath(@__DIR__, "../parameters/insurer_capital_model.jl"))  # n, Q_base, CV, α, τ, K, c_v
include(joinpath(@__DIR__, "../parameters/RA_intermidiate.jl"))        # defines `p`

# intermediate life history with an effort cost of 8, price recalibrated
pars = copy(p); pars.μ_Ce = 24.0
pars = calibrate_price(pars; target = y_target)
println("μ_Ce = ", pars.μ_Ce, ", calibrated price μ_P = ", round(pars.μ_P, digits = 2))

X, _ = init_ranom_variables(pars)
mortality = ((1.0, "Baseline mortality"), (2.0, "High mortality event"))

# expected losses of the unscaled contract, same quadrature as iterpolate_premiums
function expected_loss(s, pars, X, update)
    Xt = X(vcat(ones(2), s), pars)
    zt = [index(update(s, Xt.nodes[4:5, l], pars)[1], Xt.nodes[:, l]) for l in 1:length(Xt.weights)]
    return sum(index_insurance.(zt, strike(s, pars), 1) .* Xt.weights)
end

b_grid  = range(0.05, 1.0; length = 25)    # biomass
Δb_grid = range(-0.5, 0.5; length = 5)     # change in log stock
nb, nΔ  = length(b_grid), length(Δb_grid)

El_ins  = Dict(m => zeros(nΔ, nb) for (m, _) in mortality)
El_true = Dict(m => zeros(nΔ, nb) for (m, _) in mortality)
c_k     = Dict(m => zeros(nΔ, nb) for (m, _) in mortality)
@time for (m, _) in mortality, (j, Δb) in enumerate(Δb_grid), (i, b) in enumerate(b_grid)
    s = [log(b), Δb, m]
    El_ins[m][j, i]  = expected_loss(s, pars, X, update_stock_control_rule)
    El_true[m][j, i] = expected_loss(s, pars, X, update_stock)
    # capital cost under the insurer's (control rule) stock model
    c_k[m][j, i] = capital_costs(s, strike(s, pars), pars, K, n, Q_base, CV, α, τ)
end

diff     = Dict(m => El_true[m] .- El_ins[m] for (m, _) in mortality)    # true - insurer
cap_load = Dict(m => c_k[m] .* El_ins[m] for (m, _) in mortality)        # capital loading, premium units
ratio    = Dict(m => [abs(cap_load[m][j, i]) > 1e-4 ? diff[m][j, i] / cap_load[m][j, i] : NaN
                      for j in 1:nΔ, i in 1:nb] for (m, _) in mortality)

# summary
for (m, label) in mortality
    d = diff[m]; kk = argmax(abs.(d))
    println(label, ": max |El_true - El_ins| = ", round(d[kk], digits = 4), " at b = ",
            round(b_grid[kk[2]], digits = 2), ", Δb = ", round(Δb_grid[kk[1]], digits = 2),
            ";  max capital loading = ", round(maximum(cap_load[m]), digits = 4),
            ";  cells with a difference > 1e-6: ", count(abs.(d) .> 1e-6), " of ", length(d))
end

###################### figure 1: heatmaps ######################
rng(D) = extrema(filter(!isnan, vcat([vec(D[m]) for (m, _) in mortality]...)))
dr = maximum(abs.(rng(diff)))
rows = ((diff,     "El_true − El_ins\\nΔ log stock",   (-dr, dr),     :balance, "Difference"),
        (cap_load, "Capital loading c_k·El\\nΔ log stock", (0.0, rng(cap_load)[2]), :viridis, "Loading"),
        (ratio,    "Difference / loading\\nΔ log stock", (-1.0, 1.0), :balance, "Ratio"))
maps = []
for (r, (D, ylab, clim, cmap, cb)) in enumerate(rows), (c, (m, label)) in enumerate(mortality)
    push!(maps, heatmap(collect(b_grid), collect(Δb_grid), D[m]; clims = clim, c = cmap,
        title = r == 1 ? label : "", ylabel = c == 1 ? ylab : "",
        xlabel = r == 3 ? "Stock (biomass)" : "", colorbar_title = cb))
end
plot(maps...; layout = (3, 2), size = (900, 900), margin = 4Plots.mm)
mkpath(joinpath(@__DIR__, "outputs"))
savefig(joinpath(@__DIR__, "outputs", "expected_loss_mispricing_maps.png"))

###################### figure 2: lines at Δb = 0 ######################
j0 = argmin(abs.(Δb_grid))
lines = []
for (m, label) in mortality
    push!(lines, plot(b_grid, El_ins[m][j0, :]; label = "Insurer (control rule)", lw = 2, title = label,
                      ylabel = m == 1.0 ? "Expected losses" : "", legend = m == 1.0 ? :topright : false))
    plot!(lines[end], b_grid, El_true[m][j0, :]; label = "True (cost sensitive)", lw = 2, ls = :dash)
end
for (m, label) in mortality
    push!(lines, plot(b_grid, diff[m][j0, :]; label = "El_true − El_ins", lw = 2,
                      ylabel = m == 1.0 ? "Mispricing vs capital loading" : "", xlabel = "Stock (biomass)",
                      legend = m == 1.0 ? :topright : false))
    plot!(lines[end], b_grid, cap_load[m][j0, :]; label = "Capital loading c_k·El", lw = 2)
    hline!(lines[end], [0.0]; c = :black, lw = 0.5, label = "")
end
plot(lines...; layout = (2, 2), size = (900, 650), margin = 4Plots.mm)
savefig(joinpath(@__DIR__, "outputs", "expected_loss_mispricing_lines.png"))

###################### figure 3: components of the premium vs the premium ######################
# The premium charged is P = (1 + c_v + c_k) * El_ins, so relative to the true fair
# price El_true it decomposes exactly as
#   P = El_true + (El_ins - El_true) + c_v El_ins + c_k El_ins
#         fair      mispricing        variable costs  capital loading
# (mispricing = c_est * El_true with c_est = (El_ins - El_true) / El_true; positive
# means the insurer overcharges because it assumes the fleet fishes at the control rule).
premium = Dict(m => (1 + c_v) .* El_ins[m] .+ cap_load[m] for (m, _) in mortality)
varcost = Dict(m => c_v .* El_ins[m] for (m, _) in mortality)
mispr   = Dict(m => El_ins[m] .- El_true[m] for (m, _) in mortality)

series = (("Mispricing  El_ins − El_true", mispr,    1),
          ("Capital loading  c_k·El_ins",  cap_load, 2),
          ("Variable costs  c_v·El_ins",   varcost,  3))
min_prem = 1e-3      # share of premium is not meaningful for tiny premiums
panels3 = []
for (r, share) in enumerate((false, true)), (m, label) in mortality
    pl = plot(; xlabel = "Premium  (1 + c_v + c_k)·El_ins", xscale = :log10,
              title = r == 1 ? label : "",
              ylabel = m == 1.0 ? (share ? "Share of premium" : "Component of premium") : "",
              legend = (r == 1 && m == 1.0) ? :topleft : false)
    for (name, D, col) in series
        Y = share ? D[m] ./ premium[m] : D[m]
        mask = premium[m] .> min_prem
        # every grid cell (all Δb) as light points, Δb = 0 as a line ordered by premium
        scatter!(pl, premium[m][mask], Y[mask]; c = col, alpha = 0.25, ms = 2.5, label = "")
        o = sortperm(premium[m][j0, :]); keep = premium[m][j0, o] .> min_prem
        plot!(pl, premium[m][j0, o][keep], Y[j0, o][keep]; c = col, lw = 2, label = (r == 1 && m == 1.0) ? name : "")
    end
    hline!(pl, [0.0]; c = :black, lw = 0.5, label = "")
    push!(panels3, pl)
end
plot(panels3...; layout = (2, 2), size = (900, 650), margin = 4Plots.mm)
savefig(joinpath(@__DIR__, "outputs", "expected_loss_mispricing_premium.png"))
