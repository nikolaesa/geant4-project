#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
events="${PVSPACE_EVENTS:-100000}"
threads="${PVSPACE_THREADS:-8}"
export MAMBA_ROOT_PREFIX="$repo_root/.mamba"
export G4PARTICLEHPDATA="${G4PARTICLEHPDATA:-$repo_root/.mamba/env/share/Geant4/data/G4TENDL1.4}"
python_bin="$repo_root/.mamba/env/bin/python"
runner="$repo_root/.tools/bin/micromamba"
for coverglass in 0 50 150 300; do
  output="$repo_root/results/van-allen-cg${coverglass}um"
  "$runner" run -p "$repo_root/.mamba/env" "$python_bin" -m pvspace matrix \
    --campaign "$repo_root/config/campaigns/material_screening.json" \
    --output "$output" --coverglass-um "$coverglass" \
    --events "$events" --threads "$threads"
  "$runner" run -p "$repo_root/.mamba/env" "$python_bin" -m pvspace fluence \
    --response "$output" --output "$output/fluence_response.csv"
  "$runner" run -p "$repo_root/.mamba/env" "$python_bin" -m pvspace report \
    --results "$output" --language ru --output "$repo_root/reports/van-allen-cg${coverglass}um.html"
done
