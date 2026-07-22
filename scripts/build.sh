#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export PATH="$repo_root/.mamba/env/bin:$PATH"
export CC="${CC:-x86_64-conda-linux-gnu-cc}"
export CXX="${CXX:-x86_64-conda-linux-gnu-c++}"
"$repo_root/.mamba/env/bin/cmake" -S "$repo_root" -B "$repo_root/build" -G Ninja \
  -DWITH_GEANT4_UIVIS=OFF -DCMAKE_BUILD_TYPE=Release
"$repo_root/.mamba/env/bin/cmake" --build "$repo_root/build" -j8
