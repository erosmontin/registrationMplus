#!/usr/bin/env python3
"""Dice and Jacobian statistics for saved CPU/CUDA registrations (no re-registration).

Usage: compare_cpu_cuda_quality.py RESULT_DIR
"""
import sys
import numpy as np
import SimpleITK as sitk

FIXED = "/data/MYDATA/fulldixon-images/C-5/data"
MOVING = "/data/MYDATA/fulldixon-images/C-6/data"
LABELS = {1: "acetabulum", 2: "femur"}


def dice(a, b):
    s = a.sum() + b.sum()
    return 2.0 * np.logical_and(a, b).sum() / s if s else float("nan")


def jacobian(transform_file, reference):
    tx = sitk.ReadTransform(transform_file)
    disp = sitk.TransformToDisplacementField(
        tx, sitk.sitkVectorFloat64, reference.GetSize(), reference.GetOrigin(),
        reference.GetSpacing(), reference.GetDirection())
    return sitk.GetArrayFromImage(sitk.DisplacementFieldJacobianDeterminant(disp))


def main(d):
    fixed_img = sitk.ReadImage(f"{FIXED}/wo.nii")
    fixed_lab = sitk.GetArrayFromImage(sitk.ReadImage(f"{FIXED}/roi.nii.gz"))
    moving_lab = sitk.GetArrayFromImage(sitk.ReadImage(f"{MOVING}/roi.nii.gz"))
    print("label  pre-registration Dice (identity on fixed grid, if same grid):")
    if fixed_lab.shape == moving_lab.shape:
        for k, n in LABELS.items():
            print(f"  {n}: {dice(fixed_lab == k, moving_lab == k):.4f}")
    for b in ("cpu", "cuda"):
        warped = sitk.GetArrayFromImage(sitk.ReadImage(f"{d}/{b}_warped_labels.nii.gz"))
        print(f"\n[{b}]")
        for k, n in LABELS.items():
            print(f"  Dice {n}: {dice(fixed_lab == k, warped == k):.4f}")
        try:
            j = jacobian(f"{d}/{b}_registration.h5", fixed_img)
        except Exception as e:  # noqa: BLE001
            print(f"  Jacobian unavailable: {e}")
            continue
        roi = fixed_lab > 0
        for name, m in (("whole image", np.ones_like(roi)), ("ROI", roi)):
            v = j[m]
            print(f"  Jacobian {name}: min {v.min():.4f} max {v.max():.4f} "
                  f"mean {v.mean():.4f} folded(<=0) {100*(v <= 0).mean():.4f}%")


if __name__ == "__main__":
    main(sys.argv[1])
