#!/usr/bin/env python3
"""Run one isolated rigid registration for each Mplus metric.

The default image pair is the Dixon C-5/C-6 pair used by
run_metric_benchmark.py. Landmark testing needs user-provided corresponding
physical points; without them that metric is recorded as skipped.
"""
from __future__ import annotations

import argparse
import json
import shlex
import subprocess
import time
from pathlib import Path


DATA = Path("/data/MYDATA/fulldixon-images")
DEFAULT_FIXED = DATA / "C-5/data/wo.nii"
DEFAULT_MOVING = DATA / "C-6/data/wo.nii"
DEFAULT_FIXED_LABELS = DATA / "C-5/data/roi.nii.gz"
DEFAULT_MOVING_LABELS = DATA / "C-6/data/roi.nii.gz"
LEGACY = ("mi", "nmi", "mse", "ngf", "gd", "nc", "label", "dice")
PHYSICAL = ("huber", "charbonnier", "lncc", "mind", "ants_nc", "joint_histogram_mi")
ALL = LEGACY + PHYSICAL + ("landmark",)
LABEL_REQUIRED = {"label", "dice"}


def metric_section(name: str, sampling: float, landmarks: dict | None) -> dict:
    metric = {"derivative_mode": 0}
    for key in ("mi", "nmi", "mse", "ngf", "gd", "nc"):
        metric[key] = {"weight": 1.0 if name == key else 0.0,
                       "derivative": 1.0 if name == key else 0.0,
                       "sampling": sampling}
    metric["label"] = {"weight": 1.0 if name == "label" else 0.0,
                       "derivative": 1.0 if name == "label" else 0.0,
                       "sampling": sampling}
    metric["dice"] = {"weight": 1.0 if name == "dice" else 0.0,
                      "sampling": sampling}
    if name in PHYSICAL:
        settings = {"weight": 1.0, "sampling": sampling}
        if name in ("huber", "charbonnier"):
            settings["delta"] = 0.1
        elif name == "lncc":
            settings.update(radius_mm=2.0, step_mm=2.0, epsilon=1e-6)
        elif name == "mind":
            settings["descriptor_mm"] = 2.0
        elif name == "ants_nc":
            settings["radius_voxels"] = 2
        elif name == "joint_histogram_mi":
            settings["histogram_bins"] = 20
        metric[name] = settings
    if name == "landmark":
        if landmarks is None:
            raise ValueError("landmark test requires --landmarks-json")
        metric[name] = {
            "weight": 1.0,
            "fixed_points_mm": landmarks["fixed_points_mm"],
            "moving_points_mm": landmarks["moving_points_mm"],
        }
    return metric


def read_landmarks(path: Path | None) -> dict | None:
    if path is None:
        return None
    data = json.loads(path.read_text())
    if not isinstance(data, dict) or not all(k in data for k in ("fixed_points_mm", "moving_points_mm")):
        raise ValueError("landmark JSON needs fixed_points_mm and moving_points_mm arrays")
    fixed, moving = data["fixed_points_mm"], data["moving_points_mm"]
    if not isinstance(fixed, list) or not isinstance(moving, list) or not fixed or len(fixed) != len(moving):
        raise ValueError("landmark point arrays must be non-empty and have equal lengths")
    if any(not isinstance(p, list) or len(p) != 3 for p in fixed + moving):
        raise ValueError("each landmark must be an [x, y, z] physical point")
    return data


def make_config(name: str, args: argparse.Namespace, out: Path, landmarks: dict | None) -> dict:
    has_labels = args.fixed_labels is not None and args.moving_labels is not None
    config = {
        "schema": "mplus.config",
        "version": 1,
        "inputs": {"fixed": str(args.fixed), "moving": str(args.moving)},
        "outputs": {
            "image": str(out / f"{name}_warped.nii.gz"),
            "transform": str(out / f"{name}.h5"),
        },
        "backend": "cpu",
        "threads": args.threads,
        "seed": args.seed,
        "stages": [{
            "name": f"{name}_rigid_test",
            "transform": "rigid",
            "initializer": "identity",
            "levels": [{"shrink": 4, "smoothing_mm": 2.0}, {"shrink": 2, "smoothing_mm": 1.0}],
            "metric": metric_section(name, args.sampling, landmarks),
            "optimizer": {"type": "rsgd", "iterations": args.iterations},
        }],
    }
    if has_labels:
        config["inputs"]["fixed_labels"] = str(args.fixed_labels)
        config["inputs"]["moving_labels"] = str(args.moving_labels)
    return config


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixed", type=Path, default=DEFAULT_FIXED)
    parser.add_argument("--moving", type=Path, default=DEFAULT_MOVING)
    parser.add_argument("--fixed-labels", type=Path, default=DEFAULT_FIXED_LABELS)
    parser.add_argument("--moving-labels", type=Path, default=DEFAULT_MOVING_LABELS)
    parser.add_argument("--landmarks-json", type=Path,
                        help="JSON with corresponding fixed_points_mm/moving_points_mm arrays")
    parser.add_argument("--metrics", default=",".join(ALL),
                        help="comma-separated subset; default: all supported metrics")
    parser.add_argument("--sampling", type=float, default=0.03)
    parser.add_argument("--iterations", type=int, default=8,
                        help="iterations per pyramid level (short smoke-test setting)")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--timeout", type=int, default=1800)
    parser.add_argument("--out", type=Path, default=Path("metric_tests_all"))
    parser.add_argument("--mplus", type=Path, default=Path("build-v21-cpu-gate/bin/mplus"))
    parser.add_argument("--prepare-only", action="store_true",
                        help="write configs and validate them with mplus --dry-run, without registering")
    args = parser.parse_args()

    names = [item.strip() for item in args.metrics.split(",") if item.strip()]
    unknown = sorted(set(names) - set(ALL))
    if unknown:
        parser.error("unknown metrics: " + ", ".join(unknown) + "; available: " + ", ".join(ALL))
    if not names or not 0 < args.sampling <= 1 or args.iterations < 1 or args.timeout < 1:
        parser.error("select metrics; sampling must be in (0, 1], iterations and timeout must be positive")

    root = Path.cwd()
    mplus = args.mplus if args.mplus.is_absolute() else (root / args.mplus).resolve()
    for path in (args.fixed, args.moving):
        if not path.is_file():
            parser.error(f"image file does not exist: {path}")
    if (args.fixed_labels is None) != (args.moving_labels is None):
        parser.error("provide both label maps or neither")
    if args.fixed_labels is not None and args.moving_labels is not None:
        if not args.fixed_labels.is_file() or not args.moving_labels.is_file():
            parser.error("label map does not exist; pass --fixed-labels/--moving-labels or disable both with empty values")
    if not mplus.is_file():
        parser.error(f"mplus executable does not exist: {mplus}")
    try:
        landmarks = read_landmarks(args.landmarks_json)
    except (OSError, json.JSONDecodeError, ValueError) as exc:
        parser.error(str(exc))

    out = args.out if args.out.is_absolute() else (root / args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    labels_available = args.fixed_labels is not None and args.moving_labels is not None
    rows = []
    print(f"Metrics: {', '.join(names)}\nOutput: {out}", flush=True)
    for name in names:
        if name in LABEL_REQUIRED and not labels_available:
            print(f"SKIP {name}: paired label maps were not supplied", flush=True)
            rows.append({"metric": name, "status": "skipped", "reason": "paired label maps unavailable"})
            continue
        if name == "landmark" and landmarks is None:
            print("SKIP landmark: pass --landmarks-json with corresponding physical points", flush=True)
            rows.append({"metric": name, "status": "skipped", "reason": "landmark correspondences unavailable"})
            continue
        cfg = out / f"{name}.json"
        log_path = out / f"{name}.log"
        try:
            cfg.write_text(json.dumps(make_config(name, args, out, landmarks), indent=2) + "\n")
        except ValueError as exc:
            print(f"SKIP {name}: {exc}", flush=True)
            rows.append({"metric": name, "status": "skipped", "reason": str(exc)})
            continue

        if args.prepare_only:
            check = subprocess.run([str(mplus), "register", "-c", str(cfg), "--dry-run"],
                                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            log_path.write_text(check.stdout)
            status = "validated" if check.returncode == 0 else "failed_validation"
            rows.append({"metric": name, "status": status, "config": str(cfg), "returncode": check.returncode})
            print(f"{status.upper()} {name}", flush=True)
            continue

        command = [str(mplus), "register", "-c", str(cfg)]
        start = time.monotonic()
        try:
            with log_path.open("w") as log:
                result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                        timeout=args.timeout, check=False)
            status = "passed" if result.returncode == 0 else "failed"
            code = result.returncode
        except subprocess.TimeoutExpired:
            status, code = "timeout", None
        elapsed = time.monotonic() - start
        rows.append({"metric": name, "status": status, "seconds": round(elapsed, 2),
                     "returncode": code, "config": str(cfg), "log": str(log_path)})
        print(f"{status.upper()} {name}: {elapsed:.1f}s (log: {log_path.name})", flush=True)

    summary = {"mplus": str(mplus), "sampling": args.sampling, "iterations_per_level": args.iterations,
               "results": rows}
    summary_path = out / "summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Summary: {summary_path}", flush=True)
    return 1 if any(row["status"] in {"failed", "failed_validation", "timeout"} for row in rows) else 0


if __name__ == "__main__":
    raise SystemExit(main())
