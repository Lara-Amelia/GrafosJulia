#!/usr/bin/env bash
# Runs model.jl on the 4 exact-method sets (RAND1..RAND4) in parallel: one Julia process
# per set, each writing its own CSV (resultsExact/results_RANDi.csv), so they never write
# to the same file. Each process appends one row as soon as an instance finishes.
#
# Usage:
#   ./runExactParallel.sh                  all 4 sets, cores split evenly among them
#   ./runExactParallel.sh RAND1 RAND2      only these sets
#   THREADS=2 ./runExactParallel.sh        force Gurobi threads per process
#   EXTRA="--only-optimal" ./runExactParallel.sh
#
# Logs: resultsExact/log_RANDi.txt   (follow with: tail -f resultsExact/log_RAND1.txt)
# When all finish, results are merged into resultsExact/results_all.csv.
# It keeps running if you close the terminal (nohup).

cd "$(dirname "$0")"
SETS=("$@")
[ ${#SETS[@]} -eq 0 ] && SETS=(RAND1 RAND2 RAND3 RAND4)

CORES=$(nproc)
THREADS=${THREADS:-$(( CORES / ${#SETS[@]} > 0 ? CORES / ${#SETS[@]} : 1 ))}
mkdir -p resultsExact

echo "Sets: ${SETS[*]} | $CORES cores | $THREADS Gurobi threads per process"
pids=()
for s in "${SETS[@]}"; do
  nohup julia runExactInstances.jl "$s" --threads="$THREADS" $EXTRA > "resultsExact/log_$s.txt" 2>&1 &
  pids+=($!)
  echo "  $s -> PID $! (log: resultsExact/log_$s.txt)"
done

# merge when all are done (in the background too, so this script can be closed)
nohup bash -c "for p in ${pids[*]}; do while kill -0 \$p 2>/dev/null; do sleep 30; done; done; julia runExactInstances.jl --merge" \
  > resultsExact/log_merge.txt 2>&1 &
echo "Merging into resultsExact/results_all.csv when all finish."
