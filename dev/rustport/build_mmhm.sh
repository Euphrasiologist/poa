#!/usr/bin/env bash
# build_mmhm.sh REV : mmhm and mmhm-trnascan (its Rust port of tRNAscan-SE) at commit REV of /software/team301/mmhm,
# from git archive (the repo's working tree is left alone), into build/rustport/tools/mmhm-REV/, with cmsearch and
# cmscan links to mmhm and a tRNAscan-SE configuration that runs its searches through them. Run it as a job.
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport; M=/software/team301/mmhm
rev=$(git -C $M rev-parse --short "${1:?commit}"); D=$P/tools/mmhm-$rev
w=$(mktemp -d /tmp/mmhm_src.XXXXXX); trap 'rm -rf "$w"' EXIT
git -C $M archive $rev | tar -x -C $w
(cd $w && CARGO_TARGET_DIR=$P/target cargo build --release --locked -p mmhm -p mmhm-trnascan 2>&1 | grep -E '^error|Finished' | tail -3)
mkdir -p $D/infernal
cp $P/target/release/mmhm $P/target/release/mmhm-trnascan $D/
ln -sfn ../mmhm $D/infernal/cmsearch; ln -sfn ../mmhm $D/infernal/cmscan
sed "s#^infernal_dir:.*#infernal_dir: $D/infernal#" /software/team301/tRNAscan-SE/tRNAscan-SE.conf > $D/tRNAscan-SE.mmhm.conf
echo $rev > $D/commit
echo "built mmhm $rev: $($D/mmhm --version)"
