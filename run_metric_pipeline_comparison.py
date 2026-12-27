#!/usr/bin/env python3
"""Compare each Mplus metric through a common rigid-init/similarity/B-spline plan."""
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
    p.add_argument("--iterations", type=int, default=8, help="iterations per level in both optimized stages")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--timeout", type=int, default=1800)
    p.add_argument("--out", type=Path, default=Path("metric_pipeline_comparison"))
    p.add_argument("--mplus", type=Path, default=Path("build-v21-cpu-gate/bin/mplus"))
    p.add_argument("--prepare-only", action="store_true", help="generate/validate every config without registration")
    a = p.parse_args()

    metrics = [x.strip() for x in a.metrics.split(",") if x.strip()]
    unknown = sorted(set(metrics) - set(ALL))
    if not metrics or unknown:
        p.error("unknown or empty metrics; available: " + ", ".join(ALL))
    if not 0 < a.sampling <= 1 or a.iterations < 1 or a.timeout < 1:
        p.error("sampling must be in (0,1]; iterations and timeout must be positive")
    for path in (a.fixed, a.moving, a.fixed_labels, a.moving_labels):
        if path is not None and not path.is_file():
            p.error(f"input file does not exist: {path}")
    if (a.fixed_labels is None) != (a.moving_labels is None):
        p.error("provide both label maps or neither")
    landmarks = read_landmarks(a.landmarks_json)
    base = Path.cwd()
    mplus = a.mplus if a.mplus.is_absolute() else (base / a.mplus).resolve()
    if not mplus.is_file():
        p.error(f"mplus executable does not exist: {mplus}")
    out = a.out if a.out.is_absolute() else (base / a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)

    levels = [{"shrink": 4, "smoothing_mm": 2.0},
              {"shrink": 2, "smoothing_mm": 1.0},
              {"shrink": 1, "smoothing_mm": 0.0}]
    summary_path = out / "summary.json"
    summary = {"mplus": str(mplus), "sampling": a.sampling, "iterations_per_level": a.iterations,
               "levels": [4, 2, 1], "threads": a.threads, "seed": a.seed,
               "initialization": "ROI-based rigid initializer (same fixed/moving ROI labels for each metric)",
               "pipeline": ["similarity (RSGD)", "B-spline exact_spacing 30 mm (RSGD, initializer approximate)"],
               "grid_spacing_mm": 30, "results": []}
    if summary_path.exists():
        try:
            old = json.loads(summary_path.read_text())
            if old.get("pipeline") == summary["pipeline"] and old.get("sampling") == a.sampling and old.get("iterations_per_level") == a.iterations:
                summary["results"] = old.get("results", [])
        except (OSError, json.JSONDecodeError):
            pass

    result_by_metric = {r.get("metric"): r for r in summary["results"]}
    for metric in metrics:
        if metric in {"label", "dice"} and a.fixed_labels is None:
            row = {"metric": metric, "status": "skipped", "reason": "paired label maps unavailable"}
            result_by_metric[metric] = row
            print(f"SKIP {metric}: paired labels unavailable", flush=True)
            continue
        if metric == "landmark" and landmarks is None:
            row = {"metric": metric, "status": "skipped", "reason": "landmark correspondences unavailable"}
            result_by_metric[metric] = row
            print("SKIP landmark: provide --landmarks-json", flush=True)
            continue

        stage_metric = metric_section(metric, a.sampling, landmarks)
        config = {
            "schema": "mplus.config", "version": 1,
            "inputs": {"fixed": str(a.fixed), "moving": str(a.moving)},
            "outputs": {"image": str(out / f"{metric}_warped.nii.gz"),
                        "transform": str(out / f"{metric}.h5")},
            "backend": "cpu", "threads": a.threads, "seed": a.seed,
            "registration": {"initialization": {"strategy": "roi"}},
            "stages": [
                {"name": f"{metric}_similarity", "transform": "similarity", "initializer": "identity",
                 "levels": levels, "metric": stage_metric,
                 "optimizer": {"type": "rsgd", "iterations": a.iterations}},
                {"name": f"{metric}_bspline_30mm", "transform": "bspline", "initializer": "approximate",
                 "grid": {"geometry": "exact_spacing", "spacing_mm": 30, "border_knots": 1},
                 "levels": levels, "metric": stage_metric,
                 "optimizer": {"type": "rsgd", "iterations": a.iterations}},
            ],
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
            result_by_metric[metric] = {"metric": metric, "status": "failed_validation",
                                        "config": str(cfg), "log": str(log)}
            print(f"FAILED VALIDATION {metric}; see {log}", flush=True)
            continue
        if a.prepare_only:
            result_by_metric[metric] = {"metric": metric, "status": "validated", "config": str(cfg)}
            print(f"VALIDATED {metric}", flush=True)
            continue

        prior = result_by_metric.get(metric, {})
        outputs = [Path(config["outputs"][key]) for key in ("image", "transform")]
        if config["outputs"].get("labels"):
            outputs.append(Path(config["outputs"]["labels"]))
        if prior.get("status") == "passed" and all(path.is_file() and path.stat().st_size for path in outputs):
            print(f"SKIP {metric}: completed outputs already exist", flush=True)
            continue

        print(f"RUN {metric}: shared ROI initialization → similarity → 30 mm B-spline", flush=True)
        start = time.monotonic()
        try:
            with log.open("w") as stream:
                run = subprocess.run([str(mplus), "register", "-c", str(cfg)], stdout=stream,
                                     stderr=subprocess.STDOUT, timeout=a.timeout, check=False)
            status, returncode = ("passed" if run.returncode == 0 else "failed"), run.returncode
        except subprocess.TimeoutExpired:
            status, returncode = "timeout", None
        elapsed = time.monotonic() - start
        result_by_metric[metric] = {"metric": metric, "status": status, "seconds": round(elapsed, 2),
                                    "returncode": returncode, "config": str(cfg), "log": str(log),
                                    "transform": config["outputs"]["transform"],
                                    "warped_image": config["outputs"]["image"],
                                    "warped_labels": config["outputs"].get("labels")}
        print(f"{status.upper()} {metric}: {elapsed:.1f}s", flush=True)
        summary["results"] = [result_by_metric[key] for key in metrics if key in result_by_metric]
        summary_path.write_text(json.dumps(summary, indent=2) + "\n")

    summary["results"] = [result_by_metric[key] for key in metrics if key in result_by_metric]
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Summary: {summary_path}", flush=True)
    return 1 if any(r.get("status") in {"failed", "failed_validation", "timeout"}
                    for r in summary["results"]) else 0


if __name__ == "__main__":
    raise SystemExit(main())
