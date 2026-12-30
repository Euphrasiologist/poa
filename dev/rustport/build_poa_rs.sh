#!/usr/bin/env bash
# build_poa_rs.sh : build and test the Rust port (rust/) into build/rustport/target, and freeze the binary as
# build/rustport/tools/poa-rs-<md5 prefix> for the golden runs (printed last). Run it as a job.
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
export CARGO_TARGET_DIR=$P/target TMPDIR=/tmp
cd $R/rust
cargo build --release --offline 2>&1 | grep -E '^(warning|error)|^\s+-->|Finished' | head -80
cargo test --release --offline 2>&1 | grep -E '^test |test result|panicked|^error' | head -40
h=$(md5sum $P/target/release/poa | cut -c1-8)
cp $P/target/release/poa $P/tools/poa-rs-$h
echo "frozen: $P/tools/poa-rs-$h"
