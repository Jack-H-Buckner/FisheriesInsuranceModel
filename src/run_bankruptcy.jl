#####################################################################
#####################################################################
### Bankruptcy simulation for ONE arm: a life history x case of a
### solved V2 analysis. One HPC job per arm (runs/bankruptcy_no_RA.sh);
### merge_bankruptcy_V2.jl pairs the arms and computes the rates.
###
### Usage (from anywhere):
###   julia --threads=20 src/run_bankruptcy.jl <LH> <case> [options]
###
###   LH    RA_short | RA_intermidiate | RA_long (parameters/V2/<LH>.jl)
###   case  ins_norel | noins_norel | noins_rel | ins_rel
###         (the solve in results/V2/<analysis>/<LH>_<case>/sol.jld2)
###
### Options:
###   --analysis=variable_strike_no_RA   the analysis the solve was run under
###   --N=5000        trajectories in this job
###   --start=1       first trajectory id; the job runs ids start:start+N-1.
###                   Ids, not jobs, define the pairing, so an arm can be split
###                   into chunks (--start=1 --N=2500, --start=2501 --N=2500)
###   --T=250         periods per trajectory (censoring horizon)
###   --burnin=250    population model years before the simulation starts
###   --seed=123      trajectory i is a function of (seed, i) only
###   --savings=0.0   savings at the start of each trajectory
###   --Nkappa=20 --Neta=15 --Nquad=10
###                   action grid and quadrature of the SOLVE
###                   (runs/variable_strike_no_RA.sh); the state grids are read
###                   from the solution file itself
###   --quick         N=20, T=40, burnin=50, written to parts_quick/: a plumbing
###                   check, not a result
###
### Output: results/V2/bankruptcy/<analysis>/parts[_quick]/<LH>_<case>_<start>.csv
###         one row per trajectory.
### Jack H. Buckner, Oregon State University, 2026
#####################################################################
#####################################################################
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

#####################################################################
### Arguments
#####################################################################
const USAGE = "usage: julia src/run_bankruptcy.jl <LH> <case> [--analysis= --N= --start= --T= --burnin= --seed= --savings= --Nkappa= --Neta= --Nquad= --quick]"

function parse_bankruptcy_args(args)
    pos = String[]
    opts = Dict{Symbol,Any}(:analysis => "variable_strike_no_RA", :N => 5000, :start => 1,
                            :T => 250, :burnin => 250, :seed => 123, :savings => 0.0,
                            :Nkappa => 20, :Neta => 15, :Nquad => 10, :quick => false)
    ints = (:N, :start, :T, :burnin, :seed, :Nkappa, :Neta, :Nquad)
    for a in args
        if !startswith(a, "--")
            push!(pos, a)
        elseif a == "--quick"
            opts[:quick] = true
        else
            m = match(r"^--(\w+)=(.*)$", a)
            m === nothing && error("unknown option $a\n$USAGE")
            k = Symbol(m[1])
            haskey(opts, k) || error("unknown option $a\n$USAGE")
            opts[k] = k in ints ? parse(Int, m[2]) : k == :savings ? parse(Float64, m[2]) : String(m[2])
        end
    end
    length(pos) == 2 || error(USAGE)
    lh, case = pos
    case in ("ins_norel", "noins_norel", "noins_rel", "ins_rel") || error("unknown case $case\n$USAGE")
    if opts[:quick] # explicit sizes still win
        for (k, v) in ((:N, 20), (:T, 40), (:burnin, 50))
            any(startswith(a, "--$k=") for a in args) || (opts[k] = v)
        end
    end
    return lh, case, opts
end

const LH, CASE, OPTS = parse_bankruptcy_args(ARGS)
const INSURANCE = startswith(CASE, "ins_")
const WITH_RELIEF = endswith(CASE, "_rel")
startswith(OPTS[:analysis], "index") && error("index analyses are handled by index_model/analysis/run_bankruptcy.jl")

#####################################################################
### Model and parameters (as in run_scenario.jl)
#####################################################################
include(joinpath(@__DIR__, WITH_RELIEF ? "model_with_relief.jl" : "model.jl"))
include(joinpath(@__DIR__, "scenario_setup.jl")) # state_grids, action_grids
analysis = OPTS[:analysis]  # read by parameters/V2/<LH>.jl
analysis_args = String[]
include(joinpath(@__DIR__, "../parameters/V2/$LH.jl"))
include(joinpath(@__DIR__, "../parameters/V2/insurer_capital_model.jl"))
if WITH_RELIEF
    include(joinpath(@__DIR__, "../parameters/V2/disaster_relief.jl")) # pR
    p = ComponentArray(merge(NamedTuple(p), (pR = pR,)))
end
include(joinpath(@__DIR__, "bankruptcy_V2.jl"))

#####################################################################
### Main
#####################################################################
function main()
    root = normpath(joinpath(@__DIR__, ".."))
    sol = joinpath(root, "results", "V2", OPTS[:analysis], "$(LH)_$(CASE)", "sol.jld2")
    out = joinpath(root, "results", "V2", "bankruptcy", OPTS[:analysis],
                   OPTS[:quick] ? "parts_quick" : "parts", "$(LH)_$(CASE)_$(OPTS[:start]).csv")
    isfile(sol) || error("no solution at $sol")

    println("="^70)
    println("bankruptcy: analysis $(OPTS[:analysis]), $LH, $CASE ",
            "(insurance = $INSURANCE, relief = $WITH_RELIEF)")
    println("trajectories $(OPTS[:start]):$(OPTS[:start]+OPTS[:N]-1), T = $(OPTS[:T]), ",
            "burnin = $(OPTS[:burnin]), seed = $(OPTS[:seed]), savings = $(OPTS[:savings])")
    println("grids Nκ = $(OPTS[:Nkappa]), Nη = $(OPTS[:Neta]), Nquad = $(OPTS[:Nquad]); threads $(Threads.nthreads())")
    println("solution $sol")
    OPTS[:quick] && println("QUICK MODE - a plumbing check, not a result")
    println("="^70); flush(stdout)

    # Rebuild the problem exactly as run_scenario.jl built it, then load the solve.
    # The state grid sizes only shape the premium interpolation here (the value
    # function, grids included, comes from the file); they are those of
    # runs/variable_strike_no_RA.sh, and the check below catches a mismatch.
    X, _ = WITH_RELIEF ? init_ranom_variables_relief(p; Nquad = OPTS[:Nquad]) :
                         init_ranom_variables(p; Nquad = OPTS[:Nquad])
    state_grid  = state_grids(LH, 20, 15, 10)
    action_grid = action_grids(OPTS[:Nkappa], OPTS[:Neta], η_max, INSURANCE)
    strike   = make_strike(strike_type)
    index_fn = (s, X) -> exp(s[1]) + X[1]
    t0 = time()
    prob, _ = init(action_grid, state_grid, p.δ, p, X, index_fn, strike)
    built = size(prob.V.states)
    load_solution(prob, sol)
    size(prob.V.states) == built || error("the solution's state grid $(size(prob.V.states)) is not the " *
        "one rebuilt here $built: the solve used different Ns/Nb/NΔb than runs/variable_strike_no_RA.sh")
    println("problem rebuilt and solution loaded in $(round(time() - t0, digits = 1)) s")

    println("simulating"); flush(stdout)
    t0 = time()
    ids = OPTS[:start]:(OPTS[:start] + OPTS[:N] - 1)
    res = simulate_arm(prob; ids = ids, T = OPTS[:T], burnin = OPTS[:burnin],
                       seed = OPTS[:seed], savings = OPTS[:savings])
    minutes = (time() - t0) / 60

    meta = (analysis = OPTS[:analysis], lh = LH, case = CASE, seed = OPTS[:seed],
            T = OPTS[:T], burnin = OPTS[:burnin], savings = OPTS[:savings],
            Nkappa = OPTS[:Nkappa], Neta = OPTS[:Neta], Nquad = OPTS[:Nquad])
    write_part(out, res, meta)

    n_ev = count(res.event)
    @printf("%d of %d bankrupt within %d periods; exposure %d periods; λ̂ = %.5f; mean η = %.4f; %.1f min\n",
            n_ev, length(ids), OPTS[:T], sum(res.t), n_ev / sum(res.t), sum(res.mean_eta)/length(ids), minutes)
    println("wrote $out")
end

main()
