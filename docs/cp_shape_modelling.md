# Control/patient statistical bone shape modelling

For the new owner-requested bone-only native radiomics masks, see
[shared shape-contrast ROI export](cp_shape_radiomics_rois.md). The completed owner
shape results now exist; that document records QC yields and the exploratory
localization limits without repeating fitting or registration.

`run_cp_shape_model.py` prepares a frozen research study of the original C/P bone
ROIs. The owner selected **femur and acetabulum separately** and confirmed that
IDs such as `P08-1` and `P08-2` are repeated scans of one person. The first study
uses **only patient `-1` scans**, confirmed by the owner as **before treatment**,
with separate left/right models. A patient without a `-1` scan is excluded; later
sessions are never substituted, including through a metadata CSV. Repeated visits
and paired hips are not treated as independent cases in one model.

The prepared study is `runs/cp_bone_shape_pretreatment_v2`: 54 selected participants, 10 C and
44 P; 11 additional patient sessions are not selected. All 44 patients have a `-1`
scan. The earlier `runs/cp_bone_shape_v1` study remains frozen and unchanged; its
selected patient scans also happened to be all `-1`. Use the new v2 handoff, which
explicitly enforces and records the pretreatment policy. Preparation reads the
directory inventory and fingerprints the selected ROI files as bytes, reference atlas and code. It does not
extract patient shapes, fit a classifier or establish a group difference.

Run the owner-controlled extraction and analysis:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/cp_bone_shape_pretreatment_v2/run.py --execute
```

Open `runs/cp_bone_shape_pretreatment_v2/report.html` afterwards. During execution,
`status.json` records reference preparation, each participant extraction and the
modelling phase. Per-participant logs and `analysis.log` hold errors. Execution
uses sequential workers with process-tree deadlines; ITK and BLAS threads are
limited. Completed stages resume only after source/input/output checks. Partial
or failed artifacts are retained and require a new study directory. Exit 2 means
QC exclusions or unavailable models require review; it does not mean all work
failed. No earlier registration, cached map or Oxford analysis file is modified.

## What kind of shape model is this?

This is an **implicit signed-distance-field statistical shape model**, using PCA
after proper rigid pose alignment. Correspondence is a fixed physical grid,
rather than matching triangle vertex indices. This follows the signed-distance
PCA representation described in the [ITK shape-function documentation](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1PCAShapeSignedDistanceFunction.html).
The existing packages provide distance maps (SimpleITK), rigid ICP (VTK), nearest
neighbors (SciPy), PCA and classification (scikit-learn). No packages are installed.

Per side, the fixed pre-existing atlas supplies bone boundaries and a joint
reference estimated from nearest paired femur/acetabulum boundary points. The
model uses a 25 mm near-joint sphere, a 2 mm analysis grid and a 6 mm clipped
distance band by default. The atlas region is restricted to valid field-of-view
coverage. Each patient's own bone surface is aligned rigidly to the corresponding
atlas patch using [VTK ICP](https://vtk.org/doc/nightly/html/classvtkIterativeClosestPointTransform.html).
The original ROI's signed distance is then sampled in that frame. No nonrigid
normalization removes the morphology being studied. Scale is retained, so this
first model contains both shape and size variation. The two bones are aligned
independently, so relative joint arrangement is not part of this model.

The atlas is not learned from the C/P cohort by this workflow. Its original
independence must still be checked: an atlas estimated from held-out participants
would require separate validation or training-only reference construction.
The old untracked Oxford shape script in `cartilage_hip` concerns a different
FT-labelled cohort and is deliberately untouched.

These are **near-joint bone patches**, not complete femur/pelvis reconstructions.
Different scan coverage and truncated bones make full-bone comparison unsafe
without additional grooming/correspondence work. Changing radius, band, resolution
or QC rules changes the scientific feature definition; prepare a new study and
report the choice, rather than choosing whichever yields the best separation.

## Inputs, identity and QC

Current source contracts:

| Input | Labels / geometry |
| --- | --- |
| `/data/MYDATA/fulldixon-images/<session>/data/roi.nii.gz` | Integer 0 background, 1 acetabulum, 2 femur; original subject annotations |
| Atlas `combinedL.nii.gz`, `combinedR.nii.gz` | 4 acetabulum, 2 femur; cartilage labels do not enter these bone models |
| Side extraction | Same LPS x-midpoint bilateral split as the cohort runner; requires correct laterality and bilateral coverage |

`participants.csv` records all discovered sessions, C/P group, person ID and
selection. `--identity-confirmed` records the owner's P-prefix confirmation.
To correct selection or identity, copy/edit the table outside the frozen study
and pass it as `--metadata`; do not edit the sealed copy. Required columns are
`subject,person_id,group,selected`, where group is `C`/`P` and selection is
`true`/`false`. Only one selected session per person is accepted, and selected
patient sessions must match `P<id>-1`. Age, sex and
scanner columns are preserved for review but **not used for adjustment**.
Identical original ROI file hashes assigned to different people reject analysis.

Rigid fits must have proper rotation without scale/reflection, symmetric surface
RMS <=5 mm, HD95 <=10 mm and rotation <=45 degrees by default. The native image
must cover the whole predetermined analysis region plus its distance-band margin;
missing samples are excluded without imputation. Empty labels, inadequate support,
ambiguous/poor ICP fits and insufficient group counts produce explicit exclusions
or unavailable models. QC counts are shown by C/P group. A threshold pass is not
independent proof of anatomical correspondence, and differential exclusions can
bias the study.

## Statistics and interpretation

- Up to five PCA components, followed by PC-score standardization and fixed
  L2-regularized logistic regression (`C=1`, balanced classes). PCA is pooled over
  the training participants, not learned separately to maximize group separation.
- Five-fold stratified validation, reduced when the minority class is smaller.
  Each person appears once per bone/side. PCA, scaling and classification are fit
  **inside each training fold**; descriptive full-cohort PCA is never the held-out
  classifier input. See [scikit-learn's leakage guidance](https://scikit-learn.org/stable/common_pitfalls.html).
- Held-out ROC AUC, balanced accuracy, sensitivity, specificity and confusion
  matrix, with a joint-region volume-only baseline using identical participant
  folds. The volume is a signed-field voxel-grid approximation within the fixed
  region, not total native bone volume.
- 199 person-label permutations repeat training-fold fitting. The second test
  compares the RMS of group-mean clipped distance-field differences. All planned
  bone/side AUC and mean-shape tests share Holm familywise correction; an
  unavailable test enters that family as p=1. With 199 permutations the smallest
  unadjusted p is 0.005. Zero permutations means no p-value.
- 1000 stratified participant bootstrap draws give intervals **conditional on
  the held-out scores**. They do not include full refitting/model-selection
  uncertainty or establish external validation. Zero draws omits intervals.

There is no hyperparameter search. Choosing components or QC rules using the
reported held-out results would require nested validation or an independent test
set. Scores from balanced case/control fitting are **not calibrated disease
risks**. C/P association can reflect size, age, sex, acquisition, segmentation or
other confounding. Ten available controls limit precision. No statistical
separation, diagnosis, causal effect or clinical utility is assumed in advance.

## Report and reusable outputs

Each `models/<L|R>_<bone>/` contains:

| File | Meaning |
| --- | --- |
| `analysis.json` | Held-out metrics/intervals, raw and corrected tests, fold person IDs and limitations |
| `scores_and_predictions.csv` | Person/group, held-out P-class scores and descriptive pooled PCA scores |
| `model.npz` | Numeric PCA/scaling/classifier parameters; no executable pickle |
| `mean_control.*`, `mean_patient.*`, `mean_all.*` | Descriptive mean fields (`nii.gz`) and zero-isosurface patches (`ply`) |
| `mode*_minus2sd.*`, `mode*_plus2sd.*` | Descriptive shape-mode fields and patches, up to three modes |
| `patient_minus_control_sdf_mm.nii.gz` | Clipped-field group contrast, not a vertex displacement or significance map |
| `shape_surfaces.png`, `comparison.png` | Mean/mode surface overlays, descriptive PCA, held-out ROC and field contrast |

PLY coordinates are **LPS millimeters**; select the appropriate coordinate
convention in a mesh viewer. The NIfTI fields encode image geometry. Meshes are
open, cropped display patches with no shared vertex indexing across exports.
Do not subtract their vertex arrays for pointwise statistics. Linear PCA field
combinations need not remain exact signed-distance functions or preserve topology.
For the field contrast, negative values mean lower P-group signed distance at
that aligned location; they are not a physical displacement estimate.

`subjects/<session>/features.npz` and `qc.json` retain extraction vectors, fixed
feature count, rigid matrices, coverage, mismatch and exclusions. Root
`manifest.json` records sources, settings, atlas hashes, participant mapping,
Python packages and machine; `completed.json` files fingerprint model/summary
artifacts and support verified reuse.

The HTML command builder is [cp_shape_configurator.html](../cp_shape_configurator.html),
also linked from the registration configurator. Discrete bone/side/fold/identity
choices use selects, defaults are actual script values, and help describes units
and tradeoffs. Linux commands and PowerShell commands through WSL are quoted.
Both preparation and execution use the Linux/WSL environment and matching absolute
paths; native Windows execution is not supported by this supervisor.

Python users can call `make_references`, `extract_shape`, `evaluate_cp` and
`predict_cp` in `cp_shape_model.py`. Keep the frozen reference masks and extraction
settings when applying a saved model. Matching vector length alone cannot verify
anatomy/reference compatibility. `predict_cp` uses the full-cohort fit; its scores
are not held-out estimates of generalization.

## Validation status

Four targeted synthetic checks pass, including affected supervisor/provenance
rechecks: anisotropic/rotated
physical geometry, rigid pose invariance while retaining thickness variation,
training-fold isolation, identity guards, permutations/Holm, numeric model replay,
PLY/NIfTI/PNG export, frozen preparation without fitting, synthetic native-ROI
workers, process supervision and verified resume,
insufficient-sample reporting and summary-corruption rejection. The browser check
covers selects, defaults and Linux/PowerShell quoting. No native engine rebuild,
real C/P extraction or cohort fitting was launched by the agent. Completed owner QC/yield results were reviewed for the ROI-export handoff; see
`docs/cp_shape_radiomics_rois.md` for the saved counts and scope.

Pretreatment selection evidence: `docs/validation/v21_cp_shape_pretreatment.json`.
Original implementation evidence remains in `docs/validation/v21_cp_shape_modelling.json`.
