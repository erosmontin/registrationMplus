#!/usr/bin/env python3
"""Prepare the existing F1-F5 owner runner for a CPU-only server.

Use the original handoff manifest/case JSONs; do not regenerate scientific
settings, infer Oxford MRI/label paths, or copy patient data. Verify the
original case and input hashes, remap paths, pin the corrected source and original Pyable
commits, and invoke the canonical preparer. Preparation never registers.
"""
import argparse
import copy
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
REQUIRED = ("dixon_image", "dixon_roi", "oxford_ft1025")
ORIGINAL_PIN = "d7fab10cfbc4d8b6d517e4fd743ee1de2142f0b9"
SOURCE_PIN = "02cda4e0f617395b0da7a50e349df497bdb77474"
PYABLE_PIN = "1756ed0700378ef90e26f242afb17e4793667e57"


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def git(path, *args):
    return subprocess.check_output(["git", "-C", str(path), *args], text=True).strip()


def checked_checkout(path, pin):
    if git(path, "rev-parse", "HEAD") != pin:
        raise ValueError(f"{path} is not the required revision {pin}")
    if git(path, "status", "--porcelain"):
        raise ValueError(f"{path} must be clean; do not reset or overwrite local changes")
    return path


def remap(path, maps):
    p = Path(path)
    if not p.is_absolute():
        raise ValueError(f"Frozen input path is not absolute: {path}")
    for old, new in maps:
        try:
            return new / p.relative_to(old)
        except ValueError:
            pass
    return p


def prepare_case(bundle, original, case, maps, threads):
    name = case["name"]
    path = bundle / "cases" / name / "config.json"
    expected = original["immutable_sha256"].get(case["config"])
    if not expected or not path.is_file() or sha(path) != expected:
        raise ValueError(f"Missing or changed original configuration: {path}")
    raw = json.loads(path.read_text())
    cfg = copy.deepcopy(raw)
    records, changes = {}, []
    # Inputs are frozen by the original owner manifest. Verify bytes, not just
    # names, before using any relocated image, ROI, transform or prior file.
    for key, value in cfg["inputs"].items():
        if not value:
            continue
        rec = case["inputs"].get(key)
        if not rec or rec["path"] != value:
            raise ValueError(f"{name}: input {key} lacks matching original provenance")
        target = remap(value, maps)
        if not target.is_file():
            raise ValueError(f"{name}: missing {key}: {target}; provide an explicit --path-map or use --dixon-only")
        if sha(target) != rec["sha256"]:
            raise ValueError(f"{name}: input bytes differ: {target}; no silent replacement")
        cfg["inputs"][key] = str(target)
        records[key] = {"original": value, "server": str(target), "sha256": rec["sha256"]}
    # Outputs and debug references are set by the canonical preparer. Any
    # other absolute input paths must also be in the original fingerprint list.
    cfg.pop("outputs", None)
    debug = cfg.get("registration", {}).get("debug", {})
    for key in ("directory", "inputs"):
        debug.pop(key, None)

    def other_paths(node):
        if isinstance(node, dict):
            return {k: other_paths(v) for k, v in node.items()}
        if isinstance(node, list):
            return [other_paths(v) for v in node]
        if isinstance(node, str) and Path(node).is_absolute():
            expected_hash = original["immutable_sha256"].get(node)
            if not expected_hash:
                raise ValueError(f"{name}: auxiliary path was not fingerprinted: {node}")
            target = remap(node, maps)
            if not target.is_file() or sha(target) != expected_hash:
                raise ValueError(f"{name}: missing or changed auxiliary file: {target}")
            if not any(r["server"] == str(target) and r["sha256"] == expected_hash for r in records.values()):
                raise ValueError(f"{name}: auxiliary input is outside the canonical runner input fingerprint set: {node}")
            return str(target)
        return node

    for key in list(cfg):
        if key != "inputs":
            cfg[key] = other_paths(cfg[key])
    if cfg.get("backend") != "cpu":
        changes.append({"key": "backend", "from": cfg.get("backend"), "to": "cpu"})
    cfg["backend"] = "cpu"
    if threads is not None and cfg.get("threads") != threads:
        changes.append({"key": "threads", "from": cfg.get("threads"), "to": threads})
        cfg["threads"] = threads

    def clear_placements(node, location=""):
        if isinstance(node, dict):
            for key, value in list(node.items()):
                path = f"{location}.{key}" if location else key
                if key == "backends" and isinstance(value, dict):
                    changes.append({"key": path, "from": value, "to": {}})
                    node[key] = {}
                else:
                    clear_placements(value, path)
        elif isinstance(node, list):
            for index, item in enumerate(node):
                clear_placements(item, f"{location}[{index}]")

    clear_placements(cfg)
    return cfg, {"name": name, "original_config_sha256": expected,
                 "inputs": records, "execution_changes": changes}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original", type=Path, required=True,
                   help="Original handoff or copied directory containing manifest.json, manifest.sha256 and cases/")
    p.add_argument("--itk-dir", type=Path, default=os.environ.get("ITK_DIR"),
                   help="ITK 5.4.8 CMake build/package directory, default ITK_DIR")
    p.add_argument("--pyable", type=Path, help="Optional already-clean checkout at the original Pyable pin")
    p.add_argument("--out", type=Path, required=True, help="New output directory, never overwrite a handoff")
    p.add_argument("--path-map", action="append", default=[], metavar="OLD=NEW",
                   help="Explicit absolute path-prefix mapping; input hashes must still match")
    p.add_argument("--threads", type=int, default=None,
                   help="Override only per-case native worker threads; omit to match the frozen configs")
    p.add_argument("--jobs", type=int, default=4, choices=range(1, 5),
                   help="Canonical runner permits at most four parallel build jobs")
    p.add_argument("--memory-mb", type=int, default=32768,
                   help="Sampled process-group RSS limit; not a hard allocator guarantee")
    p.add_argument("--case-seconds", type=int, default=3600)
    p.add_argument("--dixon-only", action="store_true",
                   help="Explicit partial CPU validation when the frozen Oxford inputs are unavailable")
    p.add_argument("--include-bidirectional", action="store_true",
                   help="Prepare the optional original joint case; enable it with run.sh --optional-bidirectional")
    a = p.parse_args()
    if a.itk_dir is None or not (a.itk_dir / "ITKConfig.cmake").is_file():
        p.error("--itk-dir must contain ITKConfig.cmake (build ITK 5.4.8 first)")
    if not 1024 <= a.memory_mb or a.case_seconds < 30:
        p.error("memory-mb must be >=1024 and case-seconds >=30")
    if a.threads is not None and not 1 <= a.threads <= (os.cpu_count() or 1):
        p.error("threads must be positive and no greater than the detected CPU count")
    out = a.out.resolve()
    if out.exists():
        p.error("output already exists; use its run.sh to resume")
    bundle = a.original.resolve()
    mf = bundle / "manifest.json"
    if sha(mf) != (bundle / "manifest.sha256").read_text().strip():
        raise ValueError("Original manifest digest mismatch")
    original = json.loads(mf.read_text())
    if original.get("schema") != "mplus.final-f1f5.v1" or original.get("revision") != ORIGINAL_PIN or original.get("pyable_revision") != PYABLE_PIN:
        raise ValueError("Expected the original final F1-F5 candidate and matching Pyable pin")
    maps = []
    for item in a.path_map:
        old, new = map(Path, item.split("=", 1))
        if not old.is_absolute() or not new.is_absolute():
            p.error("--path-map requires two absolute paths")
        maps.append((old, new))
    maps.sort(key=lambda pair: len(pair[0].parts), reverse=True)
    names = list(REQUIRED[:2] if a.dixon_only else REQUIRED)
    if a.include_bidirectional:
        names.append("bidirectional_optional")
    all_cases = {c["name"]: c for c in original["cases"]}
    configs = {}
    audit = []
    for name in names:
        if name not in all_cases:
            raise ValueError(f"Original handoff lacks required case {name}")
        cfg, record = prepare_case(bundle, original, all_cases[name], maps, a.threads)
        configs[name] = cfg
        audit.append(record)
    for executable in ("git", "cmake", "ctest"):
        if not shutil.which(executable):
            raise RuntimeError(f"Missing required command: {executable}")
    subprocess.run([sys.executable, "-c",
        "import importlib.metadata as m; "
        "print({n:m.version(n) for n in ('numpy','SimpleITK','Pillow','nanobind','scikit-build-core','matplotlib','scikit-image','vtk','pandas','pynico')})"],
        check=True)
    # Freeze the GCC 11 and CMake package-layout corrections; original case hashes
    # remain tied to the original handoff.
    vendors = ROOT / "workspace" / "server_validation_sources"
    vendors.mkdir(parents=True, exist_ok=True)
    source = vendors / ("mplus-" + SOURCE_PIN[:7])
    if not source.exists():
        subprocess.run(["git", "-C", str(ROOT), "worktree", "add", "--detach", str(source), SOURCE_PIN], check=True)
    checked_checkout(source, SOURCE_PIN)
    if a.pyable:
        pyable = checked_checkout(a.pyable.resolve(), PYABLE_PIN)
    else:
        pyable = vendors / ("pyable-" + PYABLE_PIN[:7])
        if not pyable.exists():
            subprocess.run(["git", "clone", "--no-checkout", "https://github.com/erosmontin/pyable.git", str(pyable)], check=True)
            subprocess.run(["git", "-C", str(pyable), "checkout", "--detach", PYABLE_PIN], check=True)
        checked_checkout(pyable, PYABLE_PIN)
    with tempfile.TemporaryDirectory(prefix="server-configs-", dir=vendors) as temp:
        cmd = [sys.executable, str(source / "run_final_validation.py"), "--out", str(out),
               "--python", sys.executable, "--itk-dir", str(a.itk_dir.resolve()), "--pyable", str(pyable),
               "--jobs", str(a.jobs), "--memory-mb", str(a.memory_mb), "--case-seconds", str(a.case_seconds)]
        # No --gpu: canonical runner explicitly configures MPLUS_ENABLE_CUDA=OFF.
        for name, cfg in configs.items():
            file = Path(temp) / (name + ".json")
            file.write_text(json.dumps(cfg, indent=2) + "\n")
            cmd += ["--case", f"{name}={file}"]
        subprocess.run(cmd, check=True)
    record = {"schema": "mplus.server-cpu-preparation.v1",
              "original_manifest_sha256": sha(mf), "original_candidate": ORIGINAL_PIN, "candidate": SOURCE_PIN,
              "pyable": PYABLE_PIN, "scope": "Dixon-only partial" if a.dixon_only else "all three required cases",
              "cases": audit, "gpu": False, "canonical_manifest_sha256": sha(out / "manifest.json"),
              "note": "Native case thread overrides are execution changes; the canonical runner's environment defaults remain four threads."}
    audit_file = out / "server_preparation.json"
    audit_file.write_text(json.dumps(record, indent=2) + "\n")
    (out / "server_preparation.sha256").write_text(sha(audit_file) + "\n")
    print(f"\nPrepared; no build, registration, or release approval executed.\nRun: {out / 'run.sh'}"
          + (" --optional-bidirectional" if a.include_bidirectional else ""))
    print(f"Results: {out / 'summary.json'}; progress: {out / 'status.json'}")
    if a.dixon_only:
        print("PARTIAL: Oxford is not validated; CUDA remains unvalidated on every CPU-only run.")


if __name__ == "__main__":
    main()
