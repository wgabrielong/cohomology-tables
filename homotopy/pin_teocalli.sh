#!/bin/sh
# Pin the Teocalli.jl that the homotopy environment runs: a clone of a Teocalli.jl checkout, at one fixed revision, in cache/teocalli
# (git-ignored; homotopy/Project.toml points there). The checkout is only read, and later commits in it cannot change a run. The
# records cite the revision checked out here.
#
#   homotopy/pin_teocalli.sh <revision> <Teocalli.jl checkout>
set -eu
REPO=$(cd "$(dirname "$0")/.." && pwd)
if [ $# -ne 2 ]; then
  echo "usage: homotopy/pin_teocalli.sh <revision> <Teocalli.jl checkout>" >&2
  exit 2
fi
REV=$1
SRC=$2
DST="$REPO/cache/teocalli"
export GIT_OPTIONAL_LOCKS=0
if [ ! -d "$DST/.git" ]; then
  git clone --quiet --no-hardlinks --no-checkout "$SRC" "$DST"
fi
git -C "$DST" fetch --quiet --tags "$SRC" '+refs/heads/*:refs/remotes/origin/*'
git -C "$DST" -c advice.detachedHead=false checkout --quiet --detach "$REV"
echo "Teocalli.jl pinned at $(git -C "$DST" rev-parse HEAD) in cache/teocalli"
