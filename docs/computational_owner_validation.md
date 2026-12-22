# Affected computational validation handoff

The two existing frozen protocols remain unchanged and ready for independent owner
execution: `v21-corrective-rc-02` and `v21-metric-optimizer-01`. Neither was rebuilt,
run or polled during this work.

A separate affected-only synthetic protocol is provided by the existing resumable
framework runner. Preparation copies the current native module, CLI, renderer,
libraries, common 16-cubed phantom and immutable resolved configurations. It performs
no registration. Example after building the affected targets:

```sh
export PYTHONPATH="$PWD/build-v21-gpu/python"
/data/softwares/installations/miniconda/envs/able/bin/python \
  examples/validation/v21_framework_handoff.py prepare --computational \
  --output /data/PROJECTS/mplus-regression/runs/handoffs/v21-compute-history-01 \
  --package "$PWD/build-v21-gpu/python/mplus" \
  --cli "$PWD/build-v21-gpu/bin/mplus" \
  --debug-renderer "$PWD/build-v21-gpu/bin/mplus-debug" --cuda --job-seconds 120
```

Use paths reported by your build if its runtime directory differs. Run the prepared
`run.sh` independently; invoke it again to resume. Successful jobs are retained.
Do not execute the two older protocols through the new runner or alter their files.

Profiles compare the new common reference against report-only monitoring, motion
stopping, frozen anatomical sampling, optional hybrid sampling, and native offline
history/BMP/GIF production. Each configuration runs once, without a tuning matrix.
All maps use the same independent known-flow evaluation cube. Outputs include final
warps, native maps, per-stage actual placement/termination, mapping errors, Jacobians,
full-domain folding, anatomy, timing, RSS and sampled VRAM with scope limitations.
`summary.json`, CSV and Markdown separate process completion, convergence and quality.
Offline renderer failures are reported without discarding or repeating registration.

Equivalent monitoring/history maps must match the reference. Changed sampling and
stopping require independent recovery/anatomical acceptance; a faster bad deformation
fails. Existing CPU/CUDA NGF trajectory limitations are unaffected. No completed
Dixon/Oxford job or previous numerical audit belongs to this protocol.
