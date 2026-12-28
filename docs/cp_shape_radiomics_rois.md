# Shared shape-contrast ROIs for bone radiomics

The owner requested the same largest connected C/P-differentiating region mapped
back to each participant, **inside bone only**. `export_shape_radiomics_rois.py`
uses the completed shape study and its saved rigid matrices. It does not rerun
registration, change the original annotations, or compute radiomics features.
Patients remain restricted to pretreatment `-1` scans; controls are included too.

The prepared owner handoff is `runs/cp_shape_radiomics_roi_v2`. Shared reference
ROIs and their previews already exist. **Native participant masks have not been
created by the agent.** Run the bounded sequential export:

```sh
/data/softwares/installations/miniconda/envs/able/bin/python /data/PROJECTS/registrationSuite/runs/cp_shape_radiomics_roi_v2/run.py --execute
```

Then open `runs/cp_shape_radiomics_roi_v2/report.html` and review exclusions before
using `radiomics_input.csv`. `status.json` records progress. Exit 2 means some
bone/side targets are excluded, not that every mask failed. Completed participant
exports resume only after verified input/output hashes. Incomplete worker files
are retained and require a new output directory; logs are never overwritten.
The earlier ROI preparation `cp_shape_radiomics_roi_v1` is preserved; use v2,
which includes the explicit radiomics-image field-of-view guard.

## What the shared region means

This is an **exploratory high mean-shape-contrast region**, not a significant
local cluster or a proven radiomics biomarker. The existing shape study reports:

| Bone/side | QC-passing C/P | Held-out shape AUC | Global mean-shape p, Holm |
| --- | --- | --- | --- |
| L femur | 6 / 26 | 0.519 | 1.000 |
| L acetabulum | 6 / 25 | 0.827 | 0.040 |
| R femur | 10 / 22 | 0.523 | 1.000 |
| R acetabulum | 10 / 17 | 0.694 | 0.105 |

The left acetabulum's global mean-shape test does not localize a significant
region. These source values are reported without new fitting or threshold tuning.
There are 94 excluded bone/side alignments; 122 accepted alignments across 38
people can supply candidate native masks. Sixteen people have no accepted side/
bone alignment. New mapping/clipping QC can exclude additional masks. No rejected
transform is reused and no identity transform is silently substituted.

Per chosen bone/side, selection is performed **once** in the fixed physical shape
reference frame and reused across all targets:

1. Use saved native signed-distance features from QC-passing discovery people.
   Compute the P mean minus C mean at each fixed feature position.
2. Restrict to the original feature/analysis mask **inside the reference bone**.
   This is the existing 6 mm surface band within the 25 mm joint region, not a
   whole-bone ROI or a voxel correspondence proven by nonrigid registration.
3. Keep absolute contrasts at or above the 90th percentile in that support by
   default (top 10%, including ties), plus an optional physical minimum effect.
   Zero contrast never enters. No local p-values are calculated.
4. Label positive and negative contrasts separately using 6-neighbor connectivity.
   Keep the largest component by **voxel volume**, not a 2D surface area. Ties use
   mean contrast magnitude, then the first voxel. Minimum shared size is 8 voxels.

At the existing 2 mm grid, the default selections are:

| Bone/side | Shared voxels | Volume mm³ | Absolute contrast threshold mm |
| --- | --- | --- | --- |
| L femur | 86 | 688 | 0.6868 |
| L acetabulum | 206 | 1648 | 1.9110 |
| R femur | 106 | 848 | 0.6727 |
| R acetabulum | 267 | 2136 | 1.8958 |

All four selected components have positive P-minus-C signed-distance contrast.
This describes the clipped implicit field; it is not a measured tissue motion,
texture effect, or significance map. Larger positive values do not mean a
larger patient bone. The threshold and component size are configurable scientific
choices; changing them requires a new frozen preparation.

## Native mapping and safeguards

The output grid is the original session's `data/wo.nii` by default, configurable
with `--image-relative`. Image headers determine the grid; image intensities are
not read, resampled or normalized. The original bone annotation may have a
different grid; it is sampled in physical coordinates for the intersection.

For a native output point, the saved **patient-to-atlas** rigid matrix gives the
input point in the shared ROI image. This is directly the output-to-input map
required by [SimpleITK resampling](https://simpleitk.org/doxygen/v2_5/html/classitk_1_1simple_1_1ResampleImageFilter.html).
Using its inverse in this call would reverse the mapping. The inverse is used
only to determine the physical native bounding crop. Nearest-neighbor sampling
preserves binary labels. No new rigid fit, B-spline or intensity warp is run.

The mapped region is intersected with that person's original bone label and the
same original LPS midpoint side split used by the shape study. Only the largest
6-connected native component is retained. This clipping makes the final mask
anatomically valid within bone, while its exact boundary/volume varies by person.
Clipping and disconnected voxels removed are recorded; the region is never
redesigned from the individual's C/P label. Exclude rather than expand when:

- the source alignment failed QC or the radiomics image is unavailable;
- the radiomics field of view does not cover the whole shared ROI bounding support;
- bone intersection is empty, fewer than 8 native voxels remain, or less than 50%
  of the mapped voxels survive bone clipping and largest-component filtering.

Voxel-count minima do not establish suitability for every radiomics feature.
Review native volume, boundary location, clipping and the label-overlay PNGs.
The previews show **bone annotation and ROI**, not an MRI intensity overlay.
Radiomics images, annotations and source shape-study artifacts are preserved.

## Outputs and configuration

| Output | Meaning |
| --- | --- |
| `templates/<side>_<bone>_roi.nii.gz` | Shared binary reference ROI; actual names are e.g. `L_femur_roi.nii.gz` |
| `templates/*_mean_difference_mm.nii.gz` | Descriptive P-minus-C mean signed-distance field |
| `subjects/<session>/<side>_<bone>_roi.nii.gz` | Included native binary mask, label 1; same grid as its radiomics image |
| `subjects/<session>/qc.json`, `*.png` | Native mask size, clipping, geometry and orthogonal label previews |
| `radiomics_input.csv` | Included `Image,Mask,Label` pairs, IDs, group, bone/side and discovery membership |
| `roi_qc.csv` | Included and excluded targets with reasons |
| `roi_manifest.json` | Frozen sources, templates, parameters, discovery IDs and image header/stat records |
| `export/completed.json` | Fingerprints of final report, status and CSVs |

The CSV naming follows the [PyRadiomics batch interface](https://pyradiomics.readthedocs.io/en/latest/usage.html).
Feature extraction, intensity preprocessing/discretization and parameter choice
remain the user's radiomics workflow; no package is installed here. A participant
may have several mask rows. Treat them as repeated measurements or combine their
features by person; do not split the same person across training and test rows.

The [HTML configurator](../cp_shape_configurator.html) has a dedicated ROI section
with actual defaults, a discrete model selector, parameter explanations and
Linux/WSL plus PowerShell-through-WSL commands. Python users can call
`connected_region` and `project_to_bone` with the same physical-frame contract.

## Avoid circular radiomics validation

Full-cohort discovery is the default for descriptive inspection. If these masks
are used to evaluate C/P radiomics on the same people, region selection already
used their labels. Downstream classifier cross-validation alone does not remove
that leakage. See [scikit-learn's feature-selection leakage example](https://scikit-learn.org/stable/common_pitfalls.html#data-leakage).

For a validation study, prepare the region using an independent discovery set,
or prepare a separate region inside each outer training fold. Pass
`--discovery-csv people.csv` containing one `person_id` column. Only those people
contribute to region selection; accepted held-out participants are targets only.
At least two QC-passing people per class are required per bone/side. No fallback
to full-cohort discovery occurs. Changing discovery people produces a new export;
the workflow does not itself implement nested radiomics evaluation or remove
age/sex/scanner/size/segmentation confounding. Atlas independence and the original
alignment QC limitations also remain relevant.

## Validation scope

Small synthetic checks cover same-sign connectivity, missing signal, transformed
anisotropic/rotated physical geometry, correct transform direction, different
annotation/radiomics grids, full-FOV rejection, bone intersection, native component
filtering/retention rejection, frozen preparation, isolated discovery selection,
native worker/CSV production, verified resume and artifact tampering. Browser
checks cover discrete choices, defaults and Linux/PowerShell quoting. The four
real **reference** selections were prepared and inspected; real native mask yield,
anatomical accuracy and radiomics utility remain owner review. No patient
registration or shape fitting was repeated. Structured evidence is recorded in
`docs/validation/v21_cp_shape_radiomics_rois.json`.
