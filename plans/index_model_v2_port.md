# Plan: bring the index-insurance model into the V2 `src/` / `runs/` / `results/V2` pipeline

## Context

`index_model/` is a separate, self-contained version of the model. In it the contract pays $1 per unit of exposure whenever a joint (mortality, payout) Markov draw lands in a payout state. It was built against the **V1** `src/` code, and it `include`s `src/population_model.jl`, `src/derived_parameters.jl`, `src/random_variables.jl` and `src/income_model.jl`. Those files have since changed for V2, so the index model no longer runs. It also loads V1 parameter files from paths that have moved (`parameters/no_RA_intermidiate.jl` is now under `parameters/V1/`).

The V2 changes the index model has to pick up:
- **Effort.** Effort is now profit-maximising and capped by the HCR (`profit_max_effort`, `stock_step` in [src/population_model.jl](src/population_model.jl)). `beverton_holt` takes `σ_R`, and the price comes from `calibrate_price`.
- **Savings.** There are separate saving and borrowing rates, `update_savings(..., ks, kb)` in [src/income_model.jl](src/income_model.jl).
- **Discrete state.** One index now encodes (bankrupt, mortality), via `encode_discrete`/`decode_discrete`. The state is `s = [disc, log(savings−s̄), log b, Δlog b]` and `ValueFunction(4, grids)`. In V1 it was a 2-state × 4-continuous layout.
- **Random variables.** The layout is `X = [μZ, μP, μCe, r, M_rng]`. The bankrupt short-cut is keyed on an even `disc`.
- **Premiums.** Premiums come from the insurer capital-cost model: `η̄ = (1 + c_v + c_k)·E[payout]`, with `c_k = capital_costs(...)` from [src/insurer_capital_model.jl](src/insurer_capital_model.jl). The parameters are in [parameters/V2/insurer_capital_model.jl](parameters/V2/insurer_capital_model.jl).
- **Runs and results.** Runs go through [src/run_scenario.jl](src/run_scenario.jl), one CLI with an `analysis` override file (`parameters/V2/analyses/<name>.jl`) and extra `analysis_args`. Each analysis has a `runs/<analysis>.sh` script, and results go to `results/V2/<analysis>/<tag>/`.

Decisions made with you:
- Price the index contract with the **capital-cost model**. Drop the cv33/cv50 variants.
- Put the model in a **separate `src/model_index.jl`**, following the `model_with_relief.jl` pattern. `model.jl` is not changed.
- **This plan covers model, parameters, runs and results.** Porting the index analysis tooling (bankruptcy hazards, coverage-by-budget, figures) is a follow-up.
- **Archive** `index_model/` as V1.

---

## Step 1: `src/index_contract.jl` (new) holds the index-specific pieces

Port these from `index_model/population_model.jl`, `index_model/derived_parameters.jl`, `index_model/index_transitions.jl` and `index_model/insurance_contracts.jl`:

- **Transition algebra, ported as-is:** `joint_transition_from_matrix`, `joint_transition(p_low, pr, re, p_stay)`, `index_moments`, `validate_index_parameters`, `validate_joint_transition`, `stationary_distribution`, `index_diagnostics`, `print_index_diagnostics`.
- **Keep the 2×2 `p.T`; add a separate `p.T_joint` (4×4).** `set_index_T(p; pr, re)` appends `T_joint` and leaves `p.T` alone.
  - The joint matrix preserves the mortality marginal: from M=1, P(M'=2) = b0(1−p_index) + pr·p_index = p_low. So `calibrate_price`, `simulate_trajectory(p,T)`, `calibrate_relief` and the capital model's `sample_stock` all keep working unchanged on the 2×2 chain.
  - `validate_joint_transition` already checks this.
- **Joint-draw helpers:** `joint_column`, `joint_mortality`, `joint_payout`, and `draw_joint(Mt_1, p, u) = sample_markov_chain(joint_column(Mt_1), p.T_joint, u)`.
- **`update_stock_index(s, X, p; effort_rule = profit_max_effort)`**: `Mt = joint_mortality(draw_joint(s[3], p, X[2]))`, `mt = environment_mortaltiy(Mt, …)`, then `stock_step(s, X, p, effort_rule, mt, Mt)`.
  - This reuses V2's `stock_step`, so profit-max effort and the new `beverton_holt` come along automatically.
  - It replaces the stale override in `index_model/population_model.jl`.
- **`index_payout(pop_state, X, p)`** `= joint_payout(draw_joint(pop_state[3], p, X[5])) ? 1.0 : 0.0`. It uses the *same* uniform `X[5]` that `update_stock_index` receives as `X[4:5][2]`, so the payout and mortality stay coupled. That coupling is the basis risk.
- **`El_index(Mt_1, p)`** `= sum(p.T_joint[[2,4], joint_column(Mt_1)])`, the expected payout per unit of exposure.
- **Capital-cost premium for a binary payout:**
  - `insurer_samples_index(Mt_1, pars, n, Q_base, CV; Nmc, seed)` builds `L0` with `sample_L0`. It draws `u = rand(rng, Nmc)` and sets `x_raw = joint_payout.(draw_joint.(Mt_1, Ref(pars), u))`, then normalises `x = x_raw ./ mean(x_raw)`, using the same CRN seeding as `insurer_samples`.
  - `premium_index(Mt_1, pars) = (1 + c_v + c_k) * El_index(Mt_1, pars)`.
  - This gives 2 premiums, one per mortality state. Under `joint_transition` they are equal, because `T_x` has identical columns. The code still computes both, so a state-dependent contract would be priced correctly.

**Small refactor in [src/insurer_capital_model.jl](src/insurer_capital_model.jl):**
- Split `capital_costs` into `capital_costs_from_samples(L0, x, K, α, τ)`. Keep the existing `capital_costs(s0, strike_, …)` as a wrapper that calls it, and have the index version call it with `insurer_samples_index`.
- Also log a warning when the `try/catch` falls back to `c_k = 0`. A rare binary payout (p_index ≈ 0.025–0.075) has a heavy tail, so the equilibrium search is more likely to fail. Without a warning that failure would silently give a zero loading.

## Step 2: shared state encoding and random variables

- Move `unpack_state`, `encode_discrete(Ib, IM)` and `decode_discrete` out of [src/model.jl](src/model.jl) into a new `src/state_encoding.jl`. `model.jl` and `model_index.jl` both include it, so the two cannot drift. Nothing else in `model.jl` changes.
- In [src/random_variables.jl](src/random_variables.jl), add a keyword `T = p.T` to `init_ranom_variables`. The index model passes `T = p.T_joint`, so `MarkovChain` gets the joint chain. Rows 1–5 and the bankrupt short-cut stay the same.

## Step 3: `src/model_index.jl` (new)

Same includes as `model.jl`, plus `state_encoding.jl` and `index_contract.jl`, and minus nothing. It mirrors the structure of `model.jl`:

- `simulate_trajectory(p, X, T)` methods, using `update_stock_index`.
- `init(action_grid, state_grid, δ, p, X; insurer = insurer_pars, Nmc = 20_000)`:
  - `p = add_insurer_parameters(p, insurer)` (from [src/insurnace_contracts.jl](src/insurnace_contracts.jl)).
  - `η̄_M = [premium_index(1, p), premium_index(2, p)]`, computed once.
  - The action grid, `u` and `R` are identical to `model.jl`.
  - `F` follows `model.jl`'s `F` with these changes:
    - `η̄ = η̄_M[Mt_1]` and `ϕ = coverage(η̄, ηt)`.
    - `s_next, ht, ft = update_stock_index(pop_state, X[4:5], p)`.
    - `wt = ϕ * index_payout(pop_state, X, p)`.
    - `update_savings(st, κt, ηt, yt, wt, p.y0, p.ks, p.kb)`, with the same bankruptcy and encoding returns.
  - Returns `(prob, η̄_M)`.
- `init_sim(...)` with the `F_core`/`F_at` closure split, mirroring `model.jl`. The analysis follow-up needs it, and it is cheap to write alongside `init`.
- `simulation_index(prob, Xmc, T; s0)`: port the V2 [src/plotting.jl](src/plotting.jl) `simulation` (decode `disc`, profit-max `ft`, `ks`/`kb`). Recompute `wt` from the pre-state and `randos[5]` with `index_payout`, instead of `premium_per_coverage`/strike. It returns the same NamedTuple, so `plot_simulation` and `plot_value_function` work unchanged.

## Step 4: parameters, under `parameters/V2/analyses/`

- **`index_RA.jl`** sets `contract = "index"` and `index_pr, index_re = parse.(Float64, analysis_args[1:2])`. It keeps the universal RA defaults: variable-strike settings are irrelevant, and `T` stays the universal `[0.975 0.5; 0.025 0.5]`.
- **`index_no_RA.jl`** is the same, plus the no-RA overrides copied from `mortality_prob_no_RA.jl`: `y0 = y0_no_RA`, `κ_bankrupt = κ_bankrupt_no_RA`, `γ = γ_no_RA`.
- **`set_index_T` cannot run inside the analysis file.** The analysis file is included before `p` is built (see `RA_intermidiate.jl`). So `run_scenario.jl` applies `p = set_index_T(p; pr = index_pr, re = index_re)` right after including the life-history file. Calibration has already run on the 2×2 chain by then.
- **Universal default:** add `contract = "parametric"` to [parameters/V2/universal_params.jl](parameters/V2/universal_params.jl).

## Step 5: wire into [src/run_scenario.jl](src/run_scenario.jl)

- Pick the model before including it: `is_index = startswith(analysis, "index")`. Then include `model_index.jl`, `model_with_relief.jl` or `model.jl`. If `is_index && with_relief`, call `error(...)`, because relief plus index is out of scope.
- After the params include, when `is_index`: run `set_index_T`, `print_index_diagnostics(p.T_joint)`, and `X, Xmc = init_ranom_variables(p; Nquad, T = p.T_joint)`. Skip `make_strike`/`index`, and call `init(action_grid, state_grid, δ, p, X)`.
- Outputs:
  - `sol.jld2`, `simulation.png` (via `simulation_index`) and `value_function.png`.
  - Instead of `premiums.png`/`loading.png`, write a small `index_contract.toml` with `pr, re, p_index, b0, fpr, El[M], c_k[M], η̄[M]`. It is the record for the later analysis.
- The tag comes for free: `results/V2/index_<RA|no_RA>/RA_intermidiate_<ins|noins>_norel_q<pr>_<re>/`.

## Step 6: `runs/index.sh` (new)

Copy the header and grid block from [runs/mortality_prob.sh](runs/mortality_prob.sh) (NKAPPA=20 … MAXITER=100, LH=RA_intermidiate, REL=0).
- `for ANALYSIS in index_RA index_no_RA`
- **Insured runs (`ins=1`):** each `(pr, re)` in the two arms over `PR_LADDER = 1.00 0.75 0.60 0.50 0.42 0.333`, with iso_premium `re = pr` and full_coverage `re = 1`. The perfect index is solved once, which gives 11 designs.
- **Uninsured runs:** one per analysis, `ins=0` at `1.0 1.0`. Without insurance the payout is irrelevant and the mortality marginal is identical, so every uninsured index run is the same problem.
- **Total:** 2 × 11 + 2 = **24 jobs**. Use the same `hqsub` pattern and log names `scenario-$ANALYSIS-pr$pr-re$re-ins$ins-StdOut`.

## Step 7: archive the old model

- `git mv index_model index_model_V1_tmp && mkdir index_model && git mv index_model_V1_tmp index_model/V1`. Analysis code, generated parameters, notebooks and tests all go with it, frozen. The code already doesn't run against the current `src/`, so add a short `index_model/V1/README.md` that says so and points to `src/model_index.jl`.
- Leave `results_index/V1/` untouched (it is gitignored).
- **Makefile:** remove the `index_model` targets (`setup_index`, `run_index*`, `sync_index*`, `index_*`, `test_index`, the bankruptcy analysis targets) and their help lines. They point at code that no longer runs; git history keeps them.
- Port the pure-algebra tests in `index_model/test/test_transitions.jl` to `test/test_index_contract.jl`, with includes pointed at `src/index_contract.jl`. Add a check that the mortality marginal of `T_joint` equals `p.T`.
- Update the stale `index_model/` notes in `docs/revisions_refactor_plan.md` and `plans/index_model_pipeline.md` with one line saying they are superseded.

## Follow-up (not in this plan)

- Make `src/analysis.jl` (`rebuild_model`, `simulate_`, `coverage_levels`, `value_diffs`) and `src/calculate_bankruptcy_rate.jl` contract-aware, or add `_index` variants using `init_sim` from Step 3.
- Then decide which pieces of `index_model/V1/analysis/` (bankruptcy hazard, coverage-by-budget, composite figure) to port into `analysis/`.

---

## Verification

1. **Unit tests:** `julia --project=. test/test_index_contract.jl`. This covers validity over both arms and that the marginal equals the 2×2 `T`. Add `pr = re = 1` ⇒ payout iff high mortality, and El = p_index for both M.
2. **Local smoke solve on tiny grids:**
   `julia --threads=4 src/run_scenario.jl RA_intermidiate 1 0 5 4 6 5 4 3 5 index_no_RA 0.5 1.0`.
   Check that `results/V2/index_no_RA/RA_intermidiate_ins_norel_q0.5_1.0/` contains `sol.jld2`, the plots and `index_contract.toml`. Also check `c_k > 0`, with no fallback warning, and `η̄ ≈ (1 + 0.05 + c_k)·p_index`.
3. **Consistency check against the parametric model:** solve `index_no_RA` with `ins=0` and `mortality_prob_no_RA 0.025` with `ins=0` on the same tiny grid. Both are the same uninsured problem, with the joint chain marginalising to the 2×2 chain, so their value functions should agree to within quadrature and round-off. This is the main test that the port of `F`, the state encoding and the RNG layout is correct.
4. **Simulation sanity:** in `simulation.png` for `pr = re = 1`, payouts should line up exactly with high-mortality years. At `pr = 0.5`, some payouts should land in typical years.
5. **Parametric model unaffected:** re-run one existing V2 smoke scenario, e.g. `variable_strike` `RA_intermidiate 1 0` on tiny grids, after the `state_encoding.jl`/`capital_costs` refactor, and confirm the premiums and value function match before and after.
6. On the cluster: `bash runs/index.sh`, then check that all 24 output folders exist.
