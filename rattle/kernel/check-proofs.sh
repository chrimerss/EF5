#!/bin/bash
# Checks the proof of the water balance with AnTT alone, without the Rattle compiler.
#
#   check-proofs.sh RATTLE [ANTT]
#
# RATTLE is the folder of Rattle's own Bazel module, and ANTT is an `antt` that was built from the same
# commit (by default the one that its bootstrap leaves in build/cargo/release).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
rattle=$(cd "${1:?usage: check-proofs.sh RATTLE [ANTT]}" && pwd)
antt=$(realpath "${2:-$rattle/build/cargo/release/antt}")
work=$(mktemp -d); trap 'rm -rf "$work"' EXIT
proofs=(Budget Steps Stages Surface Flow Balance)

mkdir -p "$work/src/kernel/crate/proofs"
sed "s#@RATTLE@#$rattle#g" "$here/antt-project.json.in" > "$work/antt-project.json"
echo 'pub mod kernel' > "$work/src/Lib.antt"
printf 'pub mod specs\npub mod crate\n' > "$work/src/kernel.antt"
echo 'pub mod proofs' > "$work/src/kernel/crate.antt"
printf 'pub mod %s\n' "${proofs[@]}" > "$work/src/kernel/crate/proofs.antt"
cp "$here/specs/Lib.antt" "$work/src/kernel/specs.antt"
for proof in "${proofs[@]}"; do cp "$here/proofs/$proof.antt" "$work/src/kernel/crate/proofs/"; done
cd "$work" && "$antt" check --no-cache src
