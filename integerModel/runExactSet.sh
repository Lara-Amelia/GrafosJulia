#!/usr/bin/env bash
# Runs model.jl on ONE exact-method set, in the foreground (meant for a tmux window).
# Each set writes its own CSV (resultsExact/results_RANDi.csv), one row per finished
# instance, so several windows can run at the same time without conflicts.
# Re-running the same set continues where it stopped.
#
# Usage:
#   ./runExactSet.sh RAND1                  Gurobi threads = cores / 4
#   ./runExactSet.sh RAND1 6                6 Gurobi threads
#   ./runExactSet.sh RAND1 6 --only-optimal any extra option of runExactInstances.jl
#
# Output also goes to resultsExact/log_RANDi.txt.
# When all windows are done, merge the CSVs with:
#   julia runExactInstances.jl --merge      (-> resultsExact/results_all.csv)

set -e
cd "$(dirname "$0")"

SET=${1:?"usage: ./runExactSet.sh RAND1 [threads] [extra options]"}
THREADS=${2:-$(( $(nproc) / 4 > 0 ? $(nproc) / 4 : 1 ))}
shift; [ $# -gt 0 ] && shift
mkdir -p resultsExact

echo "Set $SET | $THREADS Gurobi threads | log: resultsExact/log_$SET.txt"
julia runExactInstances.jl "$SET" --threads="$THREADS" "$@" 2>&1 | tee -a "resultsExact/log_$SET.txt"
