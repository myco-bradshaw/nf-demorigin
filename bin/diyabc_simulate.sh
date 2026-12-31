#!/usr/bin/env bash
# Simulate one DIYABC run: diyabc_simulate.sh <simulator> <run folder> <number of simulations>
# CPUs come from $DEMORIGIN_CPUS (default 1). Writes reftableRF.bin and statobsRF.txt into the run folder.
set -euo pipefail
sim=$(realpath "$1") run=$2 total=$3 cpus=${DEMORIGIN_CPUS:-1}
cd "$run"
say() { echo "$(date '+%F %T')  $*"; }
fail() { tail -n 20 "$1" >&2; echo "ERROR: DIYABC's simulator stopped (last lines of $1 above)" >&2; exit 1; }
"$sim" -p ./ -n "t:$cpus" > init.log 2>&1 || fail init.log
say "$run: simulating $total data sets on $cpus CPUs"
"$sim" -p ./ -R ALL -m -t "$cpus" -g 100 -r "$total" > sim.log 2>&1 || fail sim.log
[ -s reftableRF.bin ] && [ -s statobsRF.txt ] || fail sim.log      # it exits 0 on some errors
say "$run: done"
