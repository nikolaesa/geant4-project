#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
if [[ ! -x "$repo_root/.tools/bin/micromamba" ]]; then
  mkdir -p "$repo_root/.tools"
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest \
    | busybox bzip2 -d | tar -x -C "$repo_root/.tools"
fi
MAMBA_ROOT_PREFIX="$repo_root/.mamba" "$repo_root/.tools/bin/micromamba" \
  create -y -f "$repo_root/environment.yml" -p "$repo_root/.mamba/env"

# QGSP_BIC_AllHP uses the optional charged-particle ParticleHP tables.
# Keep the large data set outside Git, but install it reproducibly from the
# official Geant4 data endpoint when it is not already present.
data_root="$repo_root/.mamba/env/share/Geant4/data"
tendl_dir="$data_root/G4TENDL1.4"
if [[ ! -d "$tendl_dir" ]]; then
  mkdir -p "$data_root"
  archive="$(mktemp -t g4tendl.XXXXXX.tar.gz)"
  trap 'rm -f "$archive"' EXIT
  curl -L --fail --retry 3 https://cern.ch/geant4-data/datasets/G4TENDL.1.4.tar.gz -o "$archive"
  tar -xzf "$archive" -C "$data_root"
fi
echo "Environment ready at $repo_root/.mamba/env"
echo "Export G4PARTICLEHPDATA=$tendl_dir for QGSP_BIC_AllHP runs"
"$repo_root/.mamba/env/bin/python" -m pip install -e "$repo_root"
