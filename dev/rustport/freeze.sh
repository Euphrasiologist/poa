#!/usr/bin/env bash
# freeze.sh : the frozen baseline for the Rust port, once: poa's source at 695503d (git archive) in
# build/rustport/src_golden, the release builds of orfedit 0.2.2, transsplice 0.3.5 and gfatk 0.7.0 in
# build/rustport/tools, and mmhm (the user's repo at its current HEAD, recorded) built there too, with a
# tRNAscan-SE configuration whose Infernal is mmhm (links named cmsearch and cmscan). Build as a job.
set -euo pipefail
R=/lustre/scratch122/tol/teams/blaxter/users/mb39/plant_organelle_annotator; P=$R/build/rustport
mkdir -p $P/tools $P/src_golden
git -C $R archive 695503d src | tar -x -C $P/src_golden
cp $R/build/check035/tools/orfedit $R/build/check035/tools/transsplice $P/tools/
cp -L $R/build/check034/tools/gfatk $P/tools/gfatk
M=/software/team301/mmhm; rev=$(git -C $M rev-parse --short HEAD)
rm -rf $P/mmhm_src && mkdir -p $P/mmhm_src && git -C $M archive HEAD | tar -x -C $P/mmhm_src
(cd $P/mmhm_src && CARGO_TARGET_DIR=$P/target TMPDIR=/tmp cargo build --release --locked 2>&1 | grep -E '^(error|warning: unused)|Finished' | tail -3)
cp $P/target/release/mmhm $P/tools/mmhm; echo "$rev" > $P/tools/mmhm.commit
rm -rf $P/mmhm_src
mkdir -p $P/tools/mmhm_infernal && ln -sfn ../mmhm $P/tools/mmhm_infernal/cmsearch && ln -sfn ../mmhm $P/tools/mmhm_infernal/cmscan
sed "s#^infernal_dir:.*#infernal_dir: $P/tools/mmhm_infernal#" /software/team301/tRNAscan-SE/tRNAscan-SE.conf > $P/tools/tRNAscan-SE.mmhm.conf
for t in orfedit transsplice gfatk mmhm; do echo "$t: $($P/tools/$t --version 2>&1 | head -1)"; done
echo "mmhm commit $rev; src_golden from 695503d: $(ls $P/src_golden/src/poa | wc -l) entries"
