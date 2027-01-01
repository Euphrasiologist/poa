#!/bin/bash
set -euo pipefail

# the crate is in rust/; its build script reads the references from ../data/pipeline/
cd rust
cargo-bundle-licenses --format yaml --output ../THIRDPARTY.yml
cargo install --no-track --locked --verbose --root "${PREFIX}" --path .
