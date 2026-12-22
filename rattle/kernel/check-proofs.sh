#!/bin/bash
# Checks the proof that the model in specs/Model.antt conserves water, with AnTT alone. That the code computes
# what the model does is proved in the other files of proofs/, which only Rattle can check (`bazel build //kernel`).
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
proofs=(Budget Code Steps Stages Surface Flow Balance Example)

mkdir -p "$work/src/kernel/crate/proofs" "$work/src/kernel/specs"
sed "s#@RATTLE@#$rattle#g" "$here/antt-project.json.in" > "$work/antt-project.json"
echo 'pub mod kernel' > "$work/src/Lib.antt"
printf 'pub mod specs\npub mod crate\n' > "$work/src/kernel.antt"
echo 'pub mod proofs' > "$work/src/kernel/crate.antt"
printf 'pub mod %s\n' "${proofs[@]}" > "$work/src/kernel/crate/proofs.antt"
cp "$here/specs/Lib.antt" "$work/src/kernel/specs.antt"
cp "$here/specs/Model.antt" "$work/src/kernel/specs/"
for proof in "${proofs[@]}"; do cp "$here/proofs/$proof.antt" "$work/src/kernel/crate/proofs/"; done
cd "$work" && "$antt" check --no-cache src
