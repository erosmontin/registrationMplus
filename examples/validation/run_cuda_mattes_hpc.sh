#!/usr/bin/env bash
#SBATCH --job-name=mplus-mi-nmi
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:10:00
set -euo pipefail
# Owner-run only. Submit one GPU/job; configure site partition/account externally.
# Usage: sbatch run_cuda_mattes_hpc.sh /abs/cuda-build /abs/new-output /abs/python
if [[ $# != 3 ]]; then
  echo "usage: $0 CUDA_BUILD NEW_OUTPUT PYTHON" >&2
  exit 2
fi
build_dir=$(realpath "$1")
output_dir=$(realpath -m "$2")
python_bin=$(realpath "$3")
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
if [[ -e "$output_dir" ]]; then echo "refusing existing output: $output_dir" >&2; exit 2; fi
export PYTHONPATH="$build_dir/python${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1
export ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1
# Same one small phantom, at most three repetitions. No patient inputs, scaling
# matrix, tuning or stress test. Larger workloads require a separate owner plan.
"$python_bin" "$script_dir/cuda_mattes_benchmark.py" --output "$output_dir" --repetitions 3
nvidia-smi -q > "$output_dir/hardware.txt"
printf '%s\n' "CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}" > "$output_dir/scheduler.txt"
