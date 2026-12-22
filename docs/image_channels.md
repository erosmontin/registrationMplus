# Multi-image and multimodal registration

One physical fixed-to-moving transformation is shared by the primary image pair
and additional named channels. Each channel keeps its own voxel grid, spacing,
origin and direction. Images must describe corresponding physical domains; the
engine does not infer an inter-channel calibration transform or require array
shape equality. This framework supports multimodal metrics; cross-modality patient
accuracy remains unvalidated.

```json
{"channels":[{"name":"T2","fixed":"fixed_t2.nii.gz","moving":"moving_t2.nii.gz",
 "weight":0.5,"fixed_mask":"fixed_roi.nii.gz","moving_mask":"moving_roi.nii.gz",
 "metric":{"mi":{"weight":0},"huber":{"weight":1,"delta":0.1}}}]}
```

Channel costs and gradients are multiplied by the same scalar `weight`, then added
to the primary objective. The primary term remains active unless explicitly disabled.
Per-channel `metric` accepts the existing metrics, additional physical metrics and
corresponding label inputs. Each channel is normalized by its own metric's sample
mass; channels are not implicitly normalized to sum to1. Choose intensity scales and
weights explicitly; independent derivative weights remain experimental options.

Optional `spatial_weights` is a scalar image in that channel's fixed physical space.
It weights sample **energies and their actual derivatives**, never the displacement
field or an already-combined optimizer gradient. Currently supported for Huber,
Charbonnier, LNCC, MIND and landmark terms. Weighted legacy MI/NMI/NGF/MSE/label costs
are explicitly rejected: their estimator-specific spatial weighting has not been
implemented. Masks and scalar channel weights work with existing supported metrics.
For symmetric/backward registration, supply separate moving-space `backward_weights`;
forward-space weights are never silently reused. Fixed/moving images, masks, labels
and landmark correspondences are swapped for automatically constructed reverse plans.

Use the same JSON via `mplus register ... --config ...`. In C++, populate
`PairSettings::channels` with `ImageChannel` image pointers or paths. Python/Nanobind
also accept arrays directly without temporary image files:

```python
result = mplus.register(fixed, moving, config, channels=[{
    "name": "T2", "fixed": fixed_t2, "moving": moving_t2,
    "weight": .5, "metric": {"mi": {"weight": 1}}
}])
# Pyable passes the same channel dictionaries:
warped, transform, result = moving.registerTo(
    fixed, backend="mplus", config=config, channels=channels, return_result=True)
```

Python images may be mplus.Image, SimpleITK images or NumPy arrays with explicit
mplus.Image geometry. Array-channel provenance includes shape, physical geometry
and SHA256 in `pair_report['channel_provenance']`. Configuration paths remain paths;
resolved JSON does not embed pixel arrays. `channel <name>` execution descriptions
report actual component CPU/CUDA placement. A GPU request does not imply every
channel is accelerated. CPU-only builds retain the same scientific path.

Pyramid filtering is performed independently in each channel's geometry. Residual
B-spline stages retain historical prewarping for legacy metrics. New physical image
metrics evaluate the original level source through the total composed map, including
the upstream spatial chain rule; MIND descriptors are built in the original native
source. SVF likewise evaluates the integrated total map. Moving masks use the same
source space as their metric. Empty upstream composites do not resample channels.

The primary image defines the B-spline/SVF transformation domain; channels do not
automatically expand it. B-splines continue as identity outside local support. SVF
requires its finite integration domain/padding to cover all evaluated channel points.
Independent channel geometry does not imply unlimited transformation coverage. Channels reuse maintained
ITK metrics, interpolation, masks and the common sparse physical metric adapter.
No dense parameter-Jacobian images are stored. Multiple channel metric contexts may
retain separate image copies/GPU buffers; per-context GPU limits are not a global
registration memory budget. Registration instances should own their metric state.

Short tests cover an oblique secondary grid, masks, spatial weights and combined
physical parameter derivatives. No patient or multimodal clinical validation is
claimed. Owner benchmarking should verify overlap, physical calibration, quality,
termination and aggregate RAM/VRAM on the intended channel set.
