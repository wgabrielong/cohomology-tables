# SPDX-License-Identifier: GPL-3.0-or-later
#
# The resident-size cap for heavy runs (after Teocalli.jl's memory rule; see docs/HOMOTOPY.md, Runs): a child's process tree is killed when its resident
# size passes the cap (18 GiB for a 12 GiB budget), and the run counts as over_budget/memory. A backstop behind Teocalli's cooperative
# budget, which limits the live Julia heap, not the resident size.

"The resident size (KiB) of `pid` and all its descendants, and their pids, from one `ps` listing."
function process_tree(pid::Integer)
    rss = Dict{Int,Int}(); kids = Dict{Int,Vector{Int}}()
    for l in eachline(`ps -axo pid=,ppid=,rss=`)
        f = split(l)
        length(f) == 3 || continue
        p = parse(Int, f[1]); q = parse(Int, f[2]); r = parse(Int, f[3])
        rss[p] = r; push!(get!(kids, q, Int[]), p)
    end
    pids = Int[]; queue = Int[Int(pid)]; kib = 0
    while !isempty(queue)
        p = popfirst!(queue)
        haskey(rss, p) || continue
        push!(pids, p); kib += rss[p]
        append!(queue, get(kids, p, Int[]))
    end
    return kib, pids
end

"SIGKILL to the whole process tree of `proc`, then wait for it."
function kill_tree!(proc::Base.Process)
    process_running(proc) && foreach(p -> ccall(:kill, Cint, (Cint, Cint), p, 9), process_tree(getpid(proc))[2])
    wait(proc)
end

"""
    wait_capped!(proc; seconds, cap_gib, pollint = 0.5) -> (verdict, gib)

Wait for `proc`: `(:done, 0.0)` when it ends by itself, `(:time, 0.0)` after `seconds` (tree killed), `(:memory, gib)` when the tree's resident
size passes `cap_gib` (tree killed; `gib` is the size seen).
"""
function wait_capped!(proc::Base.Process; seconds::Real, cap_gib::Real, pollint::Real = 0.5)
    t0 = time()
    while process_running(proc)
        time() - t0 > seconds && (kill_tree!(proc); return (:time, 0.0))
        kib, _ = process_tree(getpid(proc))
        kib > cap_gib * 2^20 && (kill_tree!(proc); return (:memory, kib / 2^20))
        sleep(pollint)
    end
    return (:done, 0.0)
end
