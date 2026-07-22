#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export MAMBA_ROOT_PREFIX="$repo_root/.mamba"
export G4PARTICLEHPDATA="${G4PARTICLEHPDATA:-$repo_root/.mamba/env/share/Geant4/data/G4TENDL1.4}"
export G4PROTONHPDATA="${G4PROTONHPDATA:-$repo_root/.mamba/env/share/Geant4/data/G4TENDL1.4/Proton}"
export G4NEUTRONHPDATA="${G4NEUTRONHPDATA:-$repo_root/.mamba/env/share/Geant4/data/NDL4.7.1}"
export G4LEDATA="${G4LEDATA:-$repo_root/.mamba/env/share/Geant4/data/EMLOW8.8}"
export G4LEVELGAMMADATA="${G4LEVELGAMMADATA:-$repo_root/.mamba/env/share/Geant4/data/PhotonEvaporation6.1.2}"
export G4RADIOACTIVEDATA="${G4RADIOACTIVEDATA:-$repo_root/.mamba/env/share/Geant4/data/RadioactiveDecay6.1.2}"
export G4ENSDFSTATEDATA="${G4ENSDFSTATEDATA:-$repo_root/.mamba/env/share/Geant4/data/ENSDFSTATE3.0}"
export G4PARTICLEXSDATA="${G4PARTICLEXSDATA:-$repo_root/.mamba/env/share/Geant4/data/PARTICLEXS4.2}"
exec "$repo_root/.tools/bin/micromamba" run -p "$repo_root/.mamba/env" \
  "$repo_root/build/perovskite-sim" \
  --config "$repo_root/config/runs/smoke.json" \
  --output "$repo_root/results/smoke" --threads 1 --seed 42
