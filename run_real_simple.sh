#!/usr/bin/env bash
# Edit real_simple.json first. Run from this folder: ./run_real_simple.sh
set -euo pipefail
cd -- "$(dirname -- "$0")"
mkdir -p runs
if ! mkdir runs/simple_real; then
  echo 'runs/simple_real already exists. Rename it before starting another run.' >&2
  exit 1
fi
export OMP_NUM_THREADS=4
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=4
# Registration and requested maps share the same 15-minute deadline.
timeout --signal=TERM --kill-after=10s 900s \
  ./build-v21-gpu/bin/mplus register --config real_simple.json \
  --save-config runs/simple_real/resolved_config.json \
  2>&1 | tee runs/simple_real/registration.log
