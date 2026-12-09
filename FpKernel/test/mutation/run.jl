# SPDX-License-Identifier: GPL-3.0-or-later
#
# Mutation testing of FpKernel's record checks (src/checks.jl) with Gremlins.jl: each mutant changes one operator, literal or
# statement of checks.jl, and test/test_checks.jl must fail on it. A surviving mutant is a change to a check that its tests do not
# notice. Local runs only (hours); CI does not run it. See README.md in this folder.
#
#   sandbox-exec -D HOME="$HOME" -f FpKernel/test/mutation/sandbox.sb \
#     homotopy/julia.sh --heap-size-hint=6G --project=FpKernel/test/mutation FpKernel/test/mutation/run.jl \
#     [--max N] [--only FILE] [--catalogue] [--out DIR]
#
# (sandbox.sb, optional and macOS only, denies writes under ~/.julia and the network.)
#
# By default the tests run without the catalogue (FPKERNEL_CACHE points at a folder that does not exist): test_checks.jl promises
# that a check that drops one side, sign or disjunct fails a built case without the cache. With --catalogue they read
# cache/canonical/, so the sweep over the 990 catalogue pairs runs too (default out: cache/mutation-catalogue/). --only FILE runs
# only the mutants whose ids (16 hex digits, a field of each line: results.tsv and survivors.tsv both work) FILE lists. Cold runs
# use a copy of FpKernel in a temporary folder, where the tests' repository root (two levels above test/) is that folder's parent;
# this script makes the parent cache/mutation/tmp/ and links scripts/ and records/ into it, so warm and cold runs read the same
# repository files.
#
# The loop is Gremlins' warm loop (`run_mutations_warm`, version 0.4.0 as pinned in Manifest.toml), rebuilt from its parts for two
# reasons: Gremlins does not respawn a worker that died on a timeout, so every later mutant ran cold (about 40 s each instead of
# 12); and a run of hours should survive an interruption. Every mutant is run: Gremlins' line coverage is recorded, not used to
# skip one, as Julia credits a multi-line expression to its first line only, so a mutant on a continuation line (the second line
# of a `live = ... &&` condition, say) is reported uncovered although the tests execute it. Each mutant runs in the warm worker
# when Gremlins deems it eligible, else (or when the warm run errs) cold in the copy, where a run that fails before any test (the
# mutant does not load) is `load_error`, kept out of the score; the worker is respawned whenever it is gone and recycled every 25
# mutants. Each result is appended to <out>/results.tsv as it comes, and a rerun skips the mutants already there if checks.jl is
# unchanged (its SHA-256 is in the first line), except those an earlier version of this script recorded `no_coverage` without
# running them. Ten warm results are rerun cold at the end, as Gremlins' I4 check, and must agree.
#
# Writes <out>/results.tsv, <out>/survivors.tsv and <out>/summary.json (default out: cache/mutation/). Exit 0 when no mutant
# survives and warm and cold agree, 1 otherwise.

import Gremlins
using JSON3, SHA
const G = Gremlins

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const PKG = joinpath(REPO, "FpKernel")
const TARGET = "src/checks.jl"
const TEST_FILE = "test_checks.jl"
const RECYCLE = 25

field(s) = replace(s, '\\' => "\\\\", '\t' => "\\t", '\n' => "\\n")

"""Run the tests on the mutant in the copy `shadow`, restoring the source after. Unlike Gremlins' cold run, the output is read: a
run that fails without reaching a test (the mutated package or the test file does not load) is `load_error`, not `killed`."""
function cold_run(site, shadow, shadow_test, timeout)
  path = joinpath(shadow, TARGET)
  original = read(path, String)
  t = time()
  try
    write(path, G.apply(site, original))
    code, output = G._run_with_timeout(Cmd([G._julia_exe(), "--project=$shadow", shadow_test]), timeout)
    outcome = code == :timeout ? "timeout" : code == 0 ? "survived" :
              any(m -> occursin(m, output), ("Test Summary:", "tests did not pass", "Test Failed", "Error During Test")) ? "killed" :
              "load_error"
    return outcome, time() - t
  finally
    write(path, original)
  end
end

function main(args)
  max_mutants = nothing
  only = nothing
  catalogue = false
  out = nothing
  i = 1
  while i <= length(args)
    a = args[i]
    if a == "--max"
      max_mutants = parse(Int, args[i+1]); i += 2
    elseif a == "--out"
      out = abspath(args[i+1]); i += 2
    elseif a == "--only"
      only = Set{String}()
      for l in readlines(args[i+1])
        f = findfirst(x -> occursin(r"^[0-9a-f]{16}$", x), split(l, '\t'))
        f === nothing || push!(only, split(l, '\t')[f])
      end
      i += 2
    elseif a == "--catalogue"
      catalogue = true; i += 1
    else
      error("unknown argument $a")
    end
  end
  out === nothing && (out = joinpath(REPO, "cache", catalogue ? "mutation-catalogue" : "mutation"))
  tmp = joinpath(REPO, "cache", "mutation", "tmp")
  mkpath(tmp); mkpath(out)
  for d in ("scripts", "records")
    link = joinpath(tmp, d)
    islink(link) || symlink(joinpath(REPO, d), link)
    realpath(link) == realpath(joinpath(REPO, d)) || error("$link does not point at $(joinpath(REPO, d))")
  end
  ENV["TMPDIR"] = tmp                                   # mktempdir() reads it at each call; child processes inherit it
  if catalogue
    ENV["FPKERNEL_CACHE"] = joinpath(REPO, "cache", "canonical")
    isdir(ENV["FPKERNEL_CACHE"]) || error("--catalogue: $(ENV["FPKERNEL_CACHE"]) does not exist")
  else
    ENV["FPKERNEL_CACHE"] = joinpath(REPO, "cache", "mutation", "no-catalogue")
    isdir(ENV["FPKERNEL_CACHE"]) && error("$(ENV["FPKERNEL_CACHE"]) must not exist")
  end

  src_sha = bytes2hex(sha256(read(joinpath(PKG, TARGET))))
  sites = sort(filter(s -> s.relpath == TARGET, G.discover(joinpath(PKG, "src"); root = PKG)); by = s -> s.id)
  max_mutants === nothing || (sites = sites[round.(Int, range(1, length(sites); length = min(max_mutants, length(sites))))])
  if only !== nothing
    unknown = setdiff(only, Set(s.id for s in sites))
    isempty(unknown) || error("--only: no mutant with id $(first(unknown)) in $TARGET as it is now")
    sites = filter(s -> s.id in only, sites)
  end
  println("$(length(sites)) mutants of $TARGET (sha256 $src_sha)")

  # resume
  results_path = joinpath(out, "results.tsv")
  done = Dict{String,Vector{String}}()
  if isfile(results_path)
    lines = readlines(results_path)
    if !isempty(lines) && lines[1] == "# $TARGET sha256 $src_sha"
      for l in lines[3:end]
        f = split(l, '\t')
        f[6] == "no_coverage" || (done[f[1]] = String.(f))
      end
      println("resuming: $(length(done)) results already in $results_path")
    else
      println("$results_path is for another checks.jl: starting again")
      rm(results_path)
    end
  end
  if !isfile(results_path)
    open(results_path, "w") do io
      println(io, "# $TARGET sha256 $src_sha")
      println(io, join(["id", "line", "op_id", "original", "replacement", "outcome", "path", "seconds", "line_coverage"], '\t'))
    end
  end

  println("baseline (with coverage)...")
  baseline, cmap = G.baseline_run(PKG; test_dir = "test", test_file = TEST_FILE, timeout = 3600.0)
  timeout = max(G.COLD_START_TIMEOUT_FLOOR, baseline / 2.5 * 3.0)
  println("baseline $(round(baseline; digits = 1)) s; mutant timeout $(round(timeout; digits = 1)) s")

  shadow = G._make_shadow(PKG)
  G._augment_shadow_with_test_deps(PKG, shadow)
  shadow_test = joinpath(shadow, "test", TEST_FILE)
  warm_test = joinpath(PKG, "test", TEST_FILE)
  abs_path = joinpath(PKG, TARGET)
  src = read(abs_path, String)
  worker = nothing
  warm_ran = Tuple{G.MutationSite,String}[]
  respawns = 0
  t0 = time()
  try
    for (k, site) in enumerate(sites)
      haskey(done, site.id) && continue
      covered = G.is_covered(cmap, site)
      outcome, path, secs = if !G.classify_warm_eligibility(site, PKG).eligible
        o, s = cold_run(site, shadow, shadow_test, timeout)
        o, "cold", s
      else
        if worker !== nothing && worker.alive && worker.mutants_served >= RECYCLE
          G._send_request(worker, "{\"cmd\":\"exit\"}", 5.0)
          G._kill_worker!(worker)
          worker = nothing
        end
        if worker === nothing || !worker.alive
          worker === nothing || G._kill_worker!(worker)
          worker = G._spawn_worker(PKG, "FpKernel")
          respawns += 1
        end
        o, s, _, fb = worker === nothing ? (G.error, 0.0, "", G.fallback_evalerr) :
                      G._run_mutant_via_worker(worker, abs_path, G.apply(site, src), src, site, warm_test, timeout)
        if fb == G.fallback_evalerr || o == G.error
          worker === nothing || G._kill_worker!(worker)
          worker = nothing
          o, s = cold_run(site, shadow, shadow_test, timeout)
          o, "cold_after_warm_error", s
        else
          push!(warm_ran, (site, string(o)))
          string(o), "warm", s
        end
      end
      row = [site.id, string(site.line), string(site.op_id), field(site.original), field(site.replacement), string(outcome), path,
             string(round(secs; digits = 2)), covered ? "covered" : "line_not_covered"]
      open(io -> println(io, join(row, '\t')), results_path, "a")
      done[site.id] = row
      println("[$k/$(length(sites))] line $(site.line) $(site.op_id): $outcome ($path, $(round(secs; digits = 1)) s)")
      flush(stdout)
    end
  finally
    worker === nothing || G._kill_worker!(worker)
  end

  # I4: ten warm results of this run, rerun cold, must agree
  mismatches = String[]
  for (site, o) in warm_ran[round.(Int, range(1, length(warm_ran); length = min(10, length(warm_ran))))]
    c, _ = cold_run(site, shadow, shadow_test, timeout)
    c == o || push!(mismatches, "$(site.id) line $(site.line) $(site.op_id): warm $o, cold $c")
  end
  rm(shadow; recursive = true, force = true)

  rows = [done[s.id] for s in sites]
  count_of(o) = count(r -> r[6] == o, rows)
  survivors = filter(r -> r[6] == "survived", rows)
  open(joinpath(out, "survivors.tsv"), "w") do io
    println(io, join(["line", "op_id", "original", "replacement", "id"], '\t'))
    for r in sort(survivors; by = r -> (parse(Int, r[2]), r[3]))
      println(io, join([r[2], r[3], r[4], r[5], r[1]], '\t'))
    end
  end
  killed, survived, timed_out, err, noload = count_of.(("killed", "survived", "timeout", "error", "load_error"))
  uncovered = count(r -> length(r) >= 9 && r[9] == "line_not_covered", rows)
  summary = Dict(
    "schema" => "cohomology-tables/mutation-run/1", "target" => TARGET, "target_sha256" => src_sha, "tests" => "FpKernel/test/$TEST_FILE",
    "gremlins_version" => string(pkgversion(Gremlins)), "julia_version" => string(VERSION), "catalogue" => catalogue ? "present (cache/canonical)" : "absent (FPKERNEL_CACHE set to a missing folder)",
    "only" => only === nothing ? nothing : length(sites),
    "mutants" => length(rows), "killed" => killed, "timeout" => timed_out, "survived" => survived, "line_not_covered" => uncovered, "load_error" => noload, "error" => err,
    "detected_fraction" => (killed + timed_out) / max(1, killed + timed_out + survived),
    "i4_sampled" => min(10, length(warm_ran)), "i4_mismatches" => mismatches, "worker_spawns" => respawns,
    "baseline_seconds" => round(baseline; digits = 1), "wall_seconds_this_run" => round(time() - t0; digits = 1))
  open(io -> JSON3.pretty(io, summary), joinpath(out, "summary.json"), "w")
  println("killed $killed, timeout $timed_out, survived $survived, load error $noload, error $err ($uncovered on lines Gremlins " *
          "reports uncovered); I4 mismatches $(length(mismatches))")
  println("survivors in $(joinpath(out, "survivors.tsv"))")
  return isempty(survivors) && isempty(mismatches) && err == 0 ? 0 : 1
end

exit(main(ARGS))
