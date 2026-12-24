# Soft Dice guidance and folding penalty

Both are off by default and CPU-only. See `examples/config/roi_soft_dice.json`.

## `metric.dice`

Overlap of paired label maps (`inputs.fixed_labels`, `inputs.moving_labels`), for linear,
B-spline, symmetric and SVF stages:

```
weight * sum_l w_l (1 - D_l) / sum_l w_l
D_l = 2 sum A_l(x) B_l(T(x)) / (sum A_l(x)^2 + sum B_l(T(x))^2)
```

A and B are Gaussian-smoothed label indicators. The gradient is that of the evaluated
trilinear objective. Points mapped outside the moving label count as no overlap, so moving a
label out of view is never rewarded. A label cut by the scan border fades to zero over one voxel.

| Key | Default | Meaning |
|---|---|---|
| `weight` | 0 | The term lies in [0, weight]; try 1-3 next to MI weight 1 |
| `sampling` | 0.2 | Fraction of the voxels around the labels, not of the image |
| `smoothing_mm` | 2 | Edge blur; larger captures larger misalignment. At least one level voxel |
| `margin_mm` | 15 | Sampled border around the labels at the start of each level |
| `label_weights` | all 1 | For example `{"1": 1, "2": 0.5}`; 0 excludes a label |

It needs `derivative_mode: weighted_sum`. Metric balancing leaves its weight unchanged.

**Dice cannot validate a registration that it guided.** Exclude a label with weight 0, or use
landmarks, to measure accuracy.

## `regularization.folding`

```
folding * mean(max(0, (folding_jacobian - J) / folding_jacobian)^2)
```

J is the stage's Jacobian determinant at the `sample_spacing_mm` quadrature points. The penalty
is zero where J >= `folding_jacobian` (default 0.3), so it does not restrain normal deformation,
and it stays finite for a folded map. It ignores tissue weights and gives no guarantee between
samples: keep the quality gate. It complements `bending`; it does not replace it. Try 10-100.
SVF stages reject it.
