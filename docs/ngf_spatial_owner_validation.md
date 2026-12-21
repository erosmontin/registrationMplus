# Changed-component owner validation

Status **WAITING_FOR_OWNER_RUN**. This is a new immutable batch; it does not alter
or rerun the completed robustness batch. No registrations in this batch have been
launched by the agent. Frozen candidate/source record b0f18cf; native/ELF files,
inputs, cached upstream and CPU references have been copied and verified.

```bash
bash /data/PROJECTS/mplus-regression/runs/handoffs/v21-ngf-spatial-01/run.sh
```

Three sequential jobs, one attempt each,1200s/job limit; same command resumes
missing work and skips recorded successes/failures. No rebuild, tuning or agent
polling. Default parameters and original CPU result files remain unchanged.

1. Dynamic NGF with corrected dot-product accumulation, unchanged original NGF
   configuration; compare against cached CPU NGF. No MI/MSE registrations.
2. CPU MI + CUDA spatial priors, matched approximate control; compare against
   completed CPU approximate control from the previous robustness batch.
3. CPU MI + CUDA spatial bone rigidity, matched counterpart; compare against
   completed CPU bone-prior result from that same batch.

The anatomical configurations retain identical initial similarity, approximate
absorption, MI sampling/weights,24mm grid, optimizer, bending/rigidity strengths
and fixed-space labels. Only backend placement changes in each CPU/GPU comparison.
The rigidity comparison itself still changes only global strength0→.1. Device0
and256MiB/context limit are unchanged. CPU references are snapshotted, not rerun.
No Oxford, symmetric, SVF, precomputed NGF or additional parameter settings.

Per-job logs/configs/fit reports/optimizer reports retain actual per-component
placement and both image-metric `cuda` and `regularization_cuda` counters. The
runner writes Dice/surfaces, full cropped voxel-center Jacobians, per-bone Jacobians
and physical strain, runtime/RSS and owned device memory. Whole-process peak VRAM
is not sampled by this owner runner. Memory caps are per-context. Report setup
failure or CPU fallback honestly; a fallback does not validate CUDA acceleration.

`comparison.json` tests512 common physical mapping probes against each cached CPU
reference, with1e-5mm mapping tolerance, and reports Dice/fold/time/RSS differences
and CUDA evaluation counts. It also reports sampled-domain topology separately.
All original transforms remain immutable. No mapping ground truth or landmark
accuracy is available. A mapping-parity PASS does not excuse anatomical folding.

Both cached anatomical results have about3% domain folds and substantial bone
compression. The comparison preserves their configuration for parity/performance;
it is not a quality-tuning experiment. Unchanged invalid trajectories remain
unacceptable for anatomical acceptance. The opt-in quality gate is disabled in
this matched comparison, as in its CPU references; it would reject those folds.
No claim that CUDA priors cure the deformation or that positive samples guarantee
global topology. Both bone labels are priors, so Dice is not independent validation.

Successful processes leave `quality_gate:WAITING_FOR_OWNER_REVIEW`. NGF remains
experimental and excluded from auto until end-to-end evidence is reviewed. Do
not infer its old7.35mm discrepancy is resolved solely from fixed-state agreement.
Spatial CUDA has targeted parity and one small synthetic paired result; single
cached-reference comparisons do not justify a broad speed or hardware claim.
The next implementation work remains CPU symmetric/SVF correctness/resources
before their acceleration, then adaptive debug images and quality-constrained
calibration. These are not implemented claims or reasons to alter frozen v2.0.

Lightweight verification (no registration):

```bash
/data/softwares/installations/miniconda/envs/able/bin/python \
 /data/PROJECTS/mplus-regression/runs/handoffs/v21-ngf-spatial-01/runner.py \
 verify --out /data/PROJECTS/mplus-regression/runs/handoffs/v21-ngf-spatial-01
```
