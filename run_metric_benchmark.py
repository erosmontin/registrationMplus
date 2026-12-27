#!/usr/bin/env python3
"""Per-metric CPU vs CUDA benchmark on Dixon C-5 (fixed) / C-6 (moving).

For each metric a config is derived from the default similarity+bspline preset with
only that metric active (weight = derivative = 1) and a reduced sampling fraction.
Hybrid jobs explicitly place CUDA-supported metrics on CUDA and run CPU-only terms
on CPU. Each (metric, backend) job is resumable.

Usage: run_metric_benchmark.py [--sampling 0.03] [--metrics mi,nmi,mse] [--backends cpu,cuda]
                               [--timeout 1800] [--out DIR] [--mplus PATH]
"""
import argparse
import json
import subprocess
import time
from pathlib import Path

import numpy as np
import SimpleITK as sitk

FIXED = "/data/MYDATA/fulldixon-images/C-5/data"
MOVING = "/data/MYDATA/fulldixon-images/C-6/data"
LABELS = {1: "acetabulum", 2: "femur"}
PHYSICAL = ["huber", "charbonnier", "lncc", "mind"]  # CPU-only terms
CPU_ONLY = set(PHYSICAL + ["dice"])
ALL_METRICS = ["mi", "nmi", "mse", "ngf", "nc", "gd", "label", "dice"] + PHYSICAL


def make_config(mplus, metric, sampling, backend="cpu"):
    base = json.loads(subprocess.check_output([mplus, "config", "--preset", "similarity+bspline"]))
    for stage in base["stages"]:
        m = stage["metric"]
        for name, block in m.items():
            if isinstance(block, dict) and "weight" in block:
                value = 1.0 if name == metric else 0.0
                block["weight"] = value
                if "derivative" in block:
                    block["derivative"] = value
                block["sampling"] = sampling
        if metric in PHYSICAL:
            m[metric] = {"weight": 1.0, "sampling": sampling}
        if backend == "hybrid" and metric not in CPU_ONLY:
            m["backends"] = {metric: "cuda"}
    return base


def run_job(mplus, cfg_path, d, tag, backend, timeout):
    transform = d / f"{tag}.h5"
    if transform.exists() and transform.stat().st_size > 0:
        print(f"  skip {tag} (exists)")
        saved = d / f"{tag}.status.json"
        if saved.exists():
            r = json.loads(saved.read_text())
            return r["status"], r["seconds"]
        return None, None
    cmd = [mplus, "register", f"{FIXED}/wo.nii", f"{MOVING}/wo.nii",
           "-c", str(cfg_path), "-o", str(d / f"{tag}_warped.nii.gz"), "-t", str(transform),
           "--fixed-labels", f"{FIXED}/roi.nii.gz", "--moving-labels", f"{MOVING}/roi.nii.gz",
           "--warped-labels", str(d / f"{tag}_labels.nii.gz"), "--backend", backend]
    t0 = time.time()
    with open(d / f"{tag}.log", "w") as log:
        try:
            status = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, timeout=timeout).returncode
        except subprocess.TimeoutExpired:
            status = "timeout"
    secs = time.time() - t0
    (d / f"{tag}.status.json").write_text(json.dumps({"status": status, "seconds": secs}))
    return status, secs


def dice(a, b):
    s = a.sum() + b.sum()
    return 2.0 * np.logical_and(a, b).sum() / s if s else float("nan")


def quality(d, tag, fixed_img, fixed_lab):
    out = {}
    warped = sitk.GetArrayFromImage(sitk.ReadImage(str(d / f"{tag}_labels.nii.gz")))
    for k, n in LABELS.items():
        out[f"dice_{n}"] = dice(fixed_lab == k, warped == k)
    tx = sitk.ReadTransform(str(d / f"{tag}.h5"))
    disp = sitk.TransformToDisplacementField(
        tx, sitk.sitkVectorFloat64, fixed_img.GetSize(), fixed_img.GetOrigin(),
        fixed_img.GetSpacing(), fixed_img.GetDirection())
    j = sitk.GetArrayFromImage(sitk.DisplacementFieldJacobianDeterminant(disp))
    roi = fixed_lab > 0
    out["jac_min_roi"] = float(j[roi].min())
    out["fold_roi_pct"] = 100.0 * float((j[roi] <= 0).mean())
    out["fold_all_pct"] = 100.0 * float((j <= 0).mean())
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--sampling", type=float, default=0.03)
    p.add_argument("--metrics", default=",".join(ALL_METRICS))
    p.add_argument("--backends", default="cpu,cuda")
    p.add_argument("--timeout", type=int, default=1800)
    p.add_argument("--out", default="metric_benchmark")
    p.add_argument("--mplus", default="build-cuda/bin/mplus")
    a = p.parse_args()

    metrics = [m.strip() for m in a.metrics.split(",") if m.strip()]
    backends = [b.strip() for b in a.backends.split(",") if b.strip()]
    unknown = sorted(set(metrics) - set(ALL_METRICS))
    if unknown:
        p.error("Unsupported metrics: " + ", ".join(unknown) + ". SSIM is not implemented; landmarks require corresponding points.")
    if not metrics or not backends or set(backends) - {"cpu", "cuda", "hybrid"}:
        p.error("Select at least one metric and valid backends: cpu,cuda,hybrid")
    if not 0 < a.sampling <= 1 or a.timeout <= 0:
        p.error("Sampling must be in (0, 1] and timeout must be positive")
    d = Path(a.out)
    d.mkdir(parents=True, exist_ok=True)
    fixed_img = sitk.ReadImage(f"{FIXED}/wo.nii")
    fixed_lab = sitk.GetArrayFromImage(sitk.ReadImage(f"{FIXED}/roi.nii.gz"))
    rows = []
    summary_path = d / f"summary_s{a.sampling}_{'_'.join(backends)}.json"
    for metric in metrics:
        cfg_path = d / f"{metric}_s{a.sampling}.json"
        cfg_path.write_text(json.dumps(make_config(a.mplus, metric, a.sampling, "hybrid" if "hybrid" in backends else "cpu"), indent=2))
        for backend in backends:
            tag = f"{metric}_{backend}_s{a.sampling}"
            if metric in CPU_ONLY and backend == "cuda":
                row = {"metric": metric, "backend": backend, "status": "unsupported", "reason": "metric executes on CPU; no CUDA implementation"}
                rows.append(row)
                summary_path.write_text(json.dumps(rows, indent=2, default=float))
                print(row, flush=True)
                continue
            print(f"[{tag}]", flush=True)
            status, secs = run_job(a.mplus, cfg_path, d, tag, backend, a.timeout)
            row = {"metric": metric, "backend": backend, "status": status, "seconds": secs}
            if (d / f"{tag}.h5").exists() and (d / f"{tag}_labels.nii.gz").exists():
                row.update(quality(d, tag, fixed_img, fixed_lab))
            rows.append(row)
            print(row, flush=True)
            summary_path.write_text(json.dumps(rows, indent=2, default=float))
    print("\nmetric backend status seconds  dice_acet dice_femur  fold_roi%  fold_all%")
    for r in rows:
        print(r["metric"], r["backend"], r["status"], round(r["seconds"], 1) if r.get("seconds") is not None else None,
              r.get("dice_acetabulum"), r.get("dice_femur"), r.get("fold_roi_pct"), r.get("fold_all_pct"))


if __name__ == "__main__":
    main()
