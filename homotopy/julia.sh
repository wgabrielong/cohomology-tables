#!/bin/sh
# Run Julia for the homotopy records with every write kept inside this repository:
# depot writes go to .julia-depot/, ~/.julia is only read, no startup file, no default environment,
# no network, temporary files under cache/tmp, and git never takes optional locks (Teocalli's
# provenance runs `git status` in its own checkout).
#
#   JULIA=/path/to/julia homotopy/julia.sh [julia options] script.jl args...
#
# JULIA defaults to `julia` on PATH; set it to the binary itself rather than a juliaup launcher.
set -eu
REPO=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$REPO/.julia-depot" "$REPO/cache/tmp"
export JULIA_DEPOT_PATH="$REPO/.julia-depot:$HOME/.julia:"
export JULIA_LOAD_PATH="@:@stdlib"
export JULIA_PKG_OFFLINE=true
export TMPDIR="$REPO/cache/tmp"
export GIT_OPTIONAL_LOCKS=0
exec "${JULIA:-julia}" --startup-file=no --history-file=no --project="$REPO/homotopy" "$@"
