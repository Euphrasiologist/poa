#!/usr/bin/env bash
# Optional: builds this project's own Rust tools from source with cargo
# instead of bioconda, at the versions environment.yml pins. Needs a Rust
# toolchain (rustup, or `conda install --override-channels -c conda-forge rust`).
#
#   ./install.sh
set -euo pipefail

if ! command -v cargo >/dev/null 2>&1; then
  echo "[err] cargo not found on PATH - install Rust (https://rustup.rs, or conda install --override-channels -c conda-forge rust)." >&2
  exit 1
fi

# into the active conda environment if there is one (on its PATH whenever it
# is active), else cargo's own bin directory (~/.cargo/bin)
root=()
if [ -n "${CONDA_PREFIX:-}" ]; then root=(--root "$CONDA_PREFIX"); fi
echo "[info] installing gfatk, orfedit, transsplice via cargo${CONDA_PREFIX:+ into $CONDA_PREFIX}..."
cargo install --locked ${root[@]+"${root[@]}"} gfatk@0.7.0
cargo install --locked ${root[@]+"${root[@]}"} orfedit@0.2.2
cargo install --locked ${root[@]+"${root[@]}"} transsplice@0.3.5

echo "[info] done. 'poa check' (after 'pip install .') confirms every tool is found."
