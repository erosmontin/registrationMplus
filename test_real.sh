#!/usr/bin/env bash
# Fixed and moving images plus their corresponding ROI label maps, in physical space.
set -euo pipefail
if [[ $# -lt 4 || $# -gt 5 ]]; then
  printf 'Usage: %s FIXED MOVING FIXED_ROI MOVING_ROI [NEW_OUTPUT_DIRECTORY]\n' "$0" >&2
  exit 2
fi
root_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
config_file="${MPLUS_CONFIG:-$root_dir/real_roi_gpu.json}"
mplus_bin="${MPLUS_BIN:-$root_dir/build-v21-gpu/bin/mplus}"
python_bin="${MPLUS_PYTHON:-python3}"
for file in "$1" "$2" "$3" "$4" "$config_file"; do
  if [[ ! -f "$file" ]]; then printf 'Missing file: %s\n' "$file" >&2; exit 2; fi
done
if [[ ! -x "$mplus_bin" ]]; then printf 'Missing executable: %s (set MPLUS_BIN)\n' "$mplus_bin" >&2; exit 2; fi
if ! command -v nvidia-smi >/dev/null || ! nvidia-smi -L; then
  printf 'NVIDIA GPU/driver is unavailable. Restore the driver before running this GPU request.\n' >&2
  exit 2
fi
if [[ $# -eq 5 ]]; then
  if ! mkdir -- "$5"; then printf 'Output directory must be new: %s\n' "$5" >&2; exit 2; fi
  out_dir=$(cd -- "$5" && pwd)
else
  mkdir -p -- "$root_dir/runs"
  out_dir=$(mktemp -d "$root_dir/runs/real-roi-gpu-XXXXXXXX")
fi
"$python_bin" - "$config_file" "$out_dir" "${MPLUS_GPU_DEVICE:-0}" "${MPLUS_GPU_MEMORY_MB:-256}" <<'PY'
import json, pathlib, sys
config=json.loads(pathlib.Path(sys.argv[1]).read_text())
root=pathlib.Path(sys.argv[2]); config['gpu']['device']=int(sys.argv[3]); config['gpu']['memory_limit_mb']=float(sys.argv[4])
config.setdefault('outputs',{})['jacobian']=str(root/'jacobian.nii.gz')
(root/'requested_config.json').write_text(json.dumps(config,indent=2)+'\n')
PY
printf 'Output: %s\nGPU: device %s, per-context cap %s MiB\n' "$out_dir" "${MPLUS_GPU_DEVICE:-0}" "${MPLUS_GPU_MEMORY_MB:-256}"
printf 'The 900-second limit covers registration and output writing; an interrupted run may not produce a transform.\n'
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS="${ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS:-4}"
set +e
timeout --signal=TERM --kill-after=10s 900s "$mplus_bin" register "$1" "$2" \
  --fixed-labels "$3" --moving-labels "$4" --config "$out_dir/requested_config.json" \
  --save-config "$out_dir/resolved_config.json" --output "$out_dir/warped.nii.gz" \
  --transform "$out_dir/transform.h5" --warped-labels "$out_dir/warped_labels.nii.gz" \
  > >(tee "$out_dir/registration.log") 2>&1
status=$?
set -e
printf '%s\n' "$status" > "$out_dir/exit_code.txt"
if [[ $status -eq 124 || $status -eq 137 ]]; then
  printf 'Time limit reached; inspect %s/registration.log. A complete final transform is not guaranteed.\n' "$out_dir" >&2
  exit "$status"
fi
if [[ $status -ne 0 ]]; then printf 'Registration failed (exit %s); inspect %s/registration.log\n' "$status" "$out_dir" >&2; exit "$status"; fi
printf '\nFinished. Review component execution placement, quality and fallback messages in %s/registration.log.\n' "$out_dir"
printf 'Outputs: warped.nii.gz, warped_labels.nii.gz, transform.h5, jacobian.nii.gz, resolved_config.json\n'
