δ = 0.93 # discount rate 
b0 = 1.0 # biomass without fishing
spr = 0.45 # target spawning potential ratio 
by0 = 0.0 # biomass when fishing isn't profitable
y_target = 1.0 # average fishing income that the price is calibrated to (calibrate_price)
c_e = 0.0 # cost per unit of fishing effort (μ_Ce); a parameter file can override it
z = 0.75 # stock recruitment steepness
σ_R = 0.75 # stock recruitment deviation SD
b_target = 0.4 # target biomass
b_limit = 0.2 # target biomass
ξ = 0.75 # strike as a fraction of a reference biomass (0 < ξ < 1); see strike_type
strike_type = "fixed" # "fixed": strike = ξ*b_target (0.75 gives the old 0.5*(b_limit+b_target)); "variable": strike = ξ*(current biomass)
# NOTE: these are base values. Each analysis in parameters/V2/analyses/<name>.jl overrides what it needs
# (included right after this file by the life-history files), and that file is the source of truth for a run.
low_survival = 0.333 # fraction surviving high mortaltiy events 
T = [0.975 0.5; 0.025 0.5]
s̄ = -2.0 # borrowing budget_constraint
ks = 0.025 # inflation adjusted savings rate 
kb = 0.08 # inflation adjusted borowing rate 
y0_RA = -s̄*kb+0.001 # fixed cost / alterantive income 
y0_no_RA = -0.25 # fixed cost / alterantive income 
cf = 1e-6 # fixed insuance costs here to prevent div by zero
# Override of the insurer's fixed participation cost K (parameters/V2/insurer_capital_model.jl).
# nothing -> the baseline there. Reset here on every parameter load, so an analysis that sets it
# (insurer_K_RA.jl, insurer_K_no_RA.jl) cannot leak into a later one in the same session.
K_insurer = nothing
cv = 0.0 # variable insurance costs,
κ_bankrupt_no_RA = 0.01 # consumption when bankrupt
κ_bankrupt_RA = 0.01 # consumption when bankrupt
γ_RA = 1.001 # Risk aversion 
γ_no_RA = 0.0 # Risk aversion
# Interpolation of the value function over the continuous states; src/run_scenario.jl maps it to the
# B-spline (a symbol, so this file loads without Interpolations). The no_RA analyses use linear: the
# cubic spline over/undershoots where the value function drops steeply near the bankruptcy threshold
# (runs/spline_order.sh). The RA solves were made with, and stay on, the cubic spline.
vf_interp_RA = :cubic
vf_interp_no_RA = :linear
# Values the life-history files use (default: the risk averse set). An analysis in parameters/V2/analyses/
# switches to the no risk aversion set (risk aversion only through bankruptcy) with
# y0 = y0_no_RA; κ_bankrupt = κ_bankrupt_no_RA; γ = γ_no_RA; vf_interp = vf_interp_no_RA
y0 = y0_RA
κ_bankrupt = κ_bankrupt_RA
γ = γ_RA
vf_interp = vf_interp_RA
η_max = 0.1 # upper bound of the insurance premium spending (η) grid, as a share of the budget; used by every run script
