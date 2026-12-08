# SPDX-License-Identifier: GPL-3.0-or-later
#
# The configurations of the ablation harness (scripts/homotopy_ablation.jl): each one switches off, or changes, exactly one choice of
# the runs behind the homotopy records, which are made with the contractible model, the product route, the bottom-perturbation bypass
# on, 8 threads and Teocalli's default memo tables. None of these choices may change a group: every degree an ablated run computes must
# equal the group in the record.
#
# `apply!` runs in the child (scripts/homotopy_run.jl) after `using Teocalli` and before the computation; `threads` is the child's -t.

const ABLATION_CONFIGS = [
    (name = "route_summand", threads = 8, model = :contractible, route = :summand, apply! = () -> nothing,
     what = "Kenzo's route, one stage per cyclic summand, instead of one stage per degree with the product fibre"),
    (name = "model_reduce", threads = 8, model = :reduce, route = :product, apply! = () -> nothing,
     what = "the reduce model (a spanning tree collapsed) instead of the quotient by a greedy contractible subcomplex"),
    (name = "no_bypass", threads = 8, model = :contractible, route = :product, apply! = () -> (Main.Teocalli.BYPASS[] = false),
     what = "the bottom perturbation computed on every generator (Teocalli.BYPASS[] = false)"),
    (name = "serial", threads = 1, model = :contractible, route = :product, apply! = () -> nothing,
     what = "one thread: no parallel regions, no locks on the shared tables"),
    (name = "memo_tight", threads = 8, model = :contractible, route = :product,
     apply! = () -> (T = Main.Teocalli; T.MEMO_PROVE[] = 64; T.MEMO_PAYBACK[] = 64; T.MEMO_SHED_MIN[] = 0),
     what = "memo tables that stop storing after 64 results unless hit once per 64, and shed at any size (results recomputed instead of reused)"),
]

function ablation_config(name::AbstractString)
    i = findfirst(c -> c.name == name, ABLATION_CONFIGS)
    i === nothing && error("unknown ablation configuration $name; known: $(join(getfield.(ABLATION_CONFIGS, :name), ", "))")
    return ABLATION_CONFIGS[i]
end
