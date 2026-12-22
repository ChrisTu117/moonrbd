#!/bin/sh
# Run every example on every backend, the four backends at the same time.
# Each example checks its own result, aborts if it is wrong and prints "ok"
# as its last line.
#
#   tools/run_examples.sh            all four backends
#   tools/run_examples.sh native     one of them
cd "$(dirname "$0")/.." || exit 1
examples="double_pendulum computed_torque inverse_kinematics impedance_control free_flight"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

run() {
  for e in $examples; do
    log="$work/$1-$e.txt"
    if moon run --release --target "$1" --target-dir "_build/examples-$1" \
      "src/examples/$e" > "$log" 2>&1 && [ "$(tail -n 1 "$log")" = ok ]; then
      echo "$1 $e: ok"
    else
      echo "$1 $e: FAILED"
      tail -n 15 "$log"
      touch "$work/failed"
    fi
  done
}

for t in ${*:-wasm wasm-gc js native}; do
  run "$t" &
done
wait
[ ! -e "$work/failed" ]
