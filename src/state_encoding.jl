#####################################################################
#####################################################################
### Discrete-state encoding shared by model.jl, model_index.jl and
### model_with_relief.jl.
###
### The discrete part of the state is a single index `disc` that packs
### several binary indicators (flags) in base 2:
###
###     disc = 1 + Σ_i flag_i * 2^(i-1)
###
### The including model file must define, BEFORE including this file,
###
###     const DISCRETE_FLAGS = (:Ib, :IM)          # model.jl, model_index.jl
###     const DISCRETE_FLAGS = (:Ib, :ID, :IM)     # model_with_relief.jl
###
### which fixes the order of the flags:
###   Ib: 0 = not bankrupt,         1 = bankrupt          (always first)
###   ID: 0 = no disaster declared, 1 = disaster declared (relief only)
###   IM: 0 = typical mortality,    1 = high mortality    (always last;
###       the lagged mortality state used by the population model is IM + 1)
###
### With (:Ib, :IM):      1 = (0,0), 2 = (1,0), 3 = (0,1), 4 = (1,1)
### With (:Ib, :ID, :IM): 1 = (0,0,0), 2 = (1,0,0), 3 = (0,1,0), ..., 8 = (1,1,1)
### Bankrupt states have an even index in both layouts (random_variables.jl
### relies on this).
###
### These are the layouts the solutions in results/V2 were saved with:
### do not reorder the flags, or saved value functions will be misread.
### Only one layout can be loaded per Julia session (the const would clash).
#####################################################################
#####################################################################

@isdefined(DISCRETE_FLAGS) ||
    error("define `const DISCRETE_FLAGS` (e.g. (:Ib, :IM)) before including state_encoding.jl")
first(DISCRETE_FLAGS) === :Ib && last(DISCRETE_FLAGS) === :IM ||
    error("DISCRETE_FLAGS must start with :Ib and end with :IM, got $DISCRETE_FLAGS")

const N_DISCRETE_FLAGS  = length(DISCRETE_FLAGS)
const N_DISCRETE_STATES = 2^N_DISCRETE_FLAGS

# Pack the flags, given in DISCRETE_FLAGS order, into the discrete index.
# Accepts integers, Bools or whole-number floats (e.g. a mortality grid value - 1).
function encode_discrete(flags...)
    length(flags) == N_DISCRETE_FLAGS || throw(ArgumentError(
        "encode_discrete takes $N_DISCRETE_FLAGS flags $DISCRETE_FLAGS, got $(length(flags))"))
    disc = 1
    for (i, f) in enumerate(flags)
        fi = Int(f)
        (fi == 0 || fi == 1) || throw(ArgumentError("flag $(DISCRETE_FLAGS[i]) must be 0 or 1, got $f"))
        disc += fi << (i - 1)
    end
    return disc
end

# Unpack the discrete index into its flags, in DISCRETE_FLAGS order:
# (Ib, IM) or (Ib, ID, IM).
function decode_discrete(disc)
    d = round(Int, disc) - 1
    0 <= d < N_DISCRETE_STATES || throw(ArgumentError(
        "discrete state must be in 1:$N_DISCRETE_STATES, got $disc"))
    return ntuple(i -> (d >> (i - 1)) & 1, Val(N_DISCRETE_FLAGS))
end

# Layout-agnostic helpers, for code that runs with either layout (the forward
# simulation in analysis.jl): the disaster flag ID exists only with relief.
has_relief() = N_DISCRETE_FLAGS == 3

# Encode (Ib, ID, IM) in the loaded layout. Without relief ID is dropped, and must
# be 0: a declared disaster cannot exist in a model without relief.
function encode_state(Ib, ID, IM)
    has_relief() && return encode_discrete(Ib, ID, IM)
    Int(ID) == 0 || throw(ArgumentError("ID = $ID, but the loaded model has no disaster relief (DISCRETE_FLAGS = $DISCRETE_FLAGS)"))
    return encode_discrete(Ib, IM)
end

# The disaster declaration flag of a discrete state; always 0 without relief.
disaster_flag(disc) = has_relief() ? decode_discrete(disc)[2] : 0

# Split a full state s = (disc, log(savings - s̄), log stock, Δ log stock) into
#   bankruptcy        : Ib (0 or 1)
#   budget_constraint : what can be spent on consumption + premiums this period:
#                       savings - s̄ (the room above the borrowing floor) plus the
#                       outside income y0 when it is positive. This is the single
#                       definition of the budget: the action grid u(s,p), the checks
#                       in F and the simulations (sim_step) all take it from here,
#                       so the solve and the simulations cannot disagree.
#   savings           : savings level (y0 itself is added at the end of the period
#                       by update_savings, not here)
#   pop_state         : (log stock, Δ log stock, lagged mortality state IM + 1),
#                       the state the population model expects
# Any other flags (e.g. ID with relief) are not returned; use decode_discrete(s[1]).
function unpack_state(s,p)
    disc,st,Xt,ΔXt=s
    flags = decode_discrete(disc)
    bankruptcy, IM = first(flags), last(flags)
    headroom = exp(st) # savings above the borrowing floor
    savings = headroom + p.s̄
    budget_constraint = headroom + max(p.y0, 0.0) # adding 0.0 is exact: same floats as `if y0 > 0 ... += y0`
    pop_state = [Xt,ΔXt,IM+1]
    return bankruptcy,budget_constraint,savings,pop_state
end
