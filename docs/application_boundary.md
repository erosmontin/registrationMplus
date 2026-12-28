# Registration engine and downstream application boundary

Audit: 2026-12-28, working from `v2.1-dev` at `f700321`. The owner requested that
cohort applications live outside the reusable Mplus registration repository.
The audit inspected Git-tracked paths/content, recent feature commits, imports,
documentation links, test registration and historical sample assets. Ignored
frozen runs and Git history were not rewritten or removed.

| Component | Decision | Reason |
| --- | --- | --- |
| C/P signed-distance shape PCA/classification, pretreatment/session selection, radiomics region selection and native ROI export | Already moved to `cartilage_hip/cp_bone_shape` | Downstream cohort research application; no tracked implementation remains here |
| `run_atlas_cohort.py`, its Python tests, four method documents, two validation JSONs | Moved to `cartilage_hip/atlas_registration` | Dataset folder discovery, atlas label mappings, per-cohort reports and cached-case/retry orchestration are application policy |
| Native transforms, ROI surface alignment, metrics, optimizer integration, deformation QC and safeguards | Retained | Reusable registration implementation shared by CLI/Python |
| `mplus_configurator.html`, debug viewer, animation tools, Python APIs | Retained | Generic registration interfaces/tools |
| `run_all_metric_tests.py`, metric comparison/benchmark/matrix scripts, `make_metric_roi_report.py`, CPU/CUDA comparison tools | Retained | Direct Mplus registration accuracy/performance/interface validation; not shape/radiomics modelling |
| C-5/C-6 configs and Oxford/Dixon engine smoke/release-validation handoffs | Retained | Concrete datasets used to validate the registration engine; preserving them retains the evidence and reproduction path |
| `examples/config/atlas_coarse_to_fine.json` | Retained | Reusable stage JSON, independent of cohort folder naming or application code |
| Existing ignored `runs/cp_*`, `runs/atlas_*`, and frozen `build-v21-validation/*` | Preserved unchanged | Manifest absolute paths, artifact hashes and existing owner jobs must remain valid |
| Four files under `data/P04-1`, `data/P04-2` (50,964,843 bytes) | Left untouched and flagged | Older tracked registration sample assets from commit `ec482c3`, not added by the shape/radiomics application; no current tracked text references were found |
| Third-party bibliography/licenses and historical Git commits | Retained | A word match is not an application implementation; no vendor edits or history purge was requested |

The atlas wrapper's sampling retries remain external CLI orchestration. Moving
them does not implement, remove or change native retry policies, the Nanobind API,
or HTML configuration keys. Generic safeguard docs refer to this boundary note for that limited external
implementation; their links remain valid in a standalone Mplus checkout.

Some retained registration benchmarks/configurations contain machine-specific
Dixon paths and anatomical label descriptions. Those are portability limitations
of the existing validation fixtures, not remaining C/P statistical modelling or
radiomics code. They were recorded rather than silently rewriting successful
validation inputs, thresholds or results during an application-boundary audit.

The live application code, tests and documentation now belong to the cartilage_hip
repository. New atlas preparations default to application-local output directories
and accept an external Mplus executable through `--mplus`. No engine rebuild,
patient job, benchmark campaign or registration rerun is needed for this move.

Detailed moved-file hashes, retained-file classifications, frozen manifest hashes
and focused relocation checks are recorded in the external application at
`cartilage_hip/atlas_registration/docs/validation/repository_audit.json`.
