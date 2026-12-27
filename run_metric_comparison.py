#!/usr/bin/env python3
"""Run a controlled, same-budget comparison of the supported Mplus metrics.

Each metric gets the same image-geometry initialization, similarity transform,
RSGD optimizer, pyramid, sample fraction and iteration limit. Outputs are saved
per metric and can be summarized with make_metric_roi_report.py.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import time
from pathlib import Path

from run_all_metric_tests import ALL, DEFAULT_FIXED, DEFAULT_FIXED_LABELS, DEFAULT_MOVING, DEFAULT_MOVING_LABELS, metric_section, read_landmarks


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fixed", type=Path, default=DEFAULT_FIXED)
    p.add_argument("--moving", type=Path, default=DEFAULT_MOVING)
    p.add_argument("--fixed-labels", type=Path, default=DEFAULT_FIXED_LABELS)
    p.add_argument("--moving-labels", type=Path, default=DEFAULT_MOVING_LABELS)
    p.add_argument("--landmarks-json", type=Path)
    p.add_argument("--metrics", default=",".join(ALL))
    p.add_argument("--sampling", type=float, default=0.03)
    p.add_argument("--iterations", type=int, default=16)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--timeout", type=int, default=1800)
    p.add_argument("--levels", default="4,2,1", help="pyramid shrink factors; default 4,2,1")
    p.add_argument("--out", type=Path, default=Path("metric_comparison"))
    p.add_argument("--mplus", type=Path, default=Path("build-v21-cpu-gate/bin/mplus"))
    p.add_argument("--prepare-only", action="store_true", help="generate and validate configs without running registrations")
    a = p.parse_args()

    names = [x.strip() for x in a.metrics.split(",") if x.strip()]
    unknown = sorted(set(names) - set(ALL))
    if unknown or not names:
        p.error("unknown or empty metrics; available: " + ", ".join(ALL))
    if not 0 < a.sampling <= 1 or a.iterations < 1 or a.timeout < 1:
        p.error("sampling must be in (0,1]; iterations and timeout must be positive")
    try:
        shrinks = [int(x) for x in a.levels.split(",")]
    except ValueError:
        p.error("levels must be comma-separated positive integers")
    if not shrinks or any(x < 1 for x in shrinks):
        p.error("levels must contain positive integers")
    for f in (a.fixed, a.moving, a.fixed_labels, a.moving_labels):
        if f is not None and not f.is_file():
            p.error(f"input file does not exist: {f}")
    if (a.fixed_labels is None) != (a.moving_labels is None):
        p.error("provide both label maps or neither")
    landmarks = read_landmarks(a.landmarks_json)
    root = Path.cwd()
    mplus = a.mplus if a.mplus.is_absolute() else (root / a.mplus).resolve()
    if not mplus.is_file():
        p.error(f"mplus executable does not exist: {mplus}")
    out = a.out if a.out.is_absolute() else (root / a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    for metric in names:
        if metric in {"label", "dice"} and a.fixed_labels is None:
            rows.append({"metric": metric, "status": "skipped", "reason": "paired label maps unavailable"})
            print(f"SKIP {metric}: paired labels unavailable", flush=True)
            continue
        if metric == "landmark" and landmarks is None:
            rows.append({"metric": metric, "status": "skipped", "reason": "landmark correspondences unavailable"})
            print("SKIP landmark: provide --landmarks-json", flush=True)
            continue
        config = {
            "schema": "mplus.config", "version": 1,
            "inputs": {"fixed": str(a.fixed), "moving": str(a.moving)},
            "outputs": {"image": str(out / f"{metric}_warped.nii.gz"),
                        "transform": str(out / f"{metric}.h5")},
            "backend": "cpu", "threads": a.threads, "seed": a.seed,
            "registration": {"initialization": {"strategy": "image"}},
            "stages": [{
                "name": f"{metric}_comparison",
                "transform": "similarity",
                "initializer": "identity",
                "levels": [{"shrink": s, "smoothing_mm": float(max(s - 1, 0))} for s in shrinks],
                "metric": metric_section(metric, a.sampling, landmarks),
                "optimizer": {"type": "rsgd", "iterations": a.iterations},
            }],
        }
        if a.fixed_labels is not None:
            config["inputs"]["fixed_labels"] = str(a.fixed_labels)
            config["inputs"]["moving_labels"] = str(a.moving_labels)
            config["outputs"]["labels"] = str(out / f"{metric}_warped_labels.nii.gz")
        cfg = out / f"{metric}.json"
        log = out / f"{metric}.log"
        cfg.write_text(json.dumps(config, indent=2) + "\n")
        check = subprocess.run([str(mplus), "register", "-c", str(cfg), "--dry-run"],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if check.returncode:
            log.write_text(check.stdout)
            rows.append({"metric": metric, "status": "failed_validation", "config": str(cfg), "log": str(log)})
            print(f"FAILED VALIDATION {metric}; see {log}", flush=True)
            continue
        if a.prepare_only:
            rows.append({"metric": metric, "status": "validated", "config": str(cfg)})
            print(f"VALIDATED {metric}", flush=True)
            continue
        start = time.monotonic()
        try:
            with log.open("w") as stream:
                run = subprocess.run([str(mplus), "register", "-c", str(cfg)], stdout=stream,
                                     stderr=subprocess.STDOUT, timeout=a.timeout, check=False)
            status, code = ("passed" if run.returncode == 0 else "failed"), run.returncode
        except subprocess.TimeoutExpired:
            status, code = "timeout", None
        seconds = time.monotonic() - start
        row = {"metric": metric, "status": status, "seconds": round(seconds, 2),
               "returncode": code, "config": str(cfg), "log": str(log),
               "transform": config["outputs"]["transform"], "warped_image": config["outputs"]["image"],
               "warped_labels": config["outputs"].get("labels")}
        rows.append(row)
        print(f"{status.upper()} {metric}: {seconds:.1f}s", flush=True)
        (out / "summary.json").write_text(json.dumps({"mplus": str(mplus), "sampling": a.sampling,
            "iterations_per_level": a.iterations, "levels": shrinks,
            "initialization": "image geometry (common to all metrics)", "results": rows}, indent=2) + "\n")

    summary = {"mplus": str(mplus), "sampling": a.sampling, "iterations_per_level": a.iterations,
               "levels": shrinks, "transform": "similarity", "optimizer": "rsgd",
               "initialization": "image geometry (common to all metrics)", "results": rows}
    summary_path = out / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Summary: {summary_path}", flush=True)
    return 1 if any(r["status"] in {"failed", "failed_validation", "timeout"} for r in rows) else 0


if __name__ == "__main__":
    raise SystemExit(main())
