#!/usr/bin/env python3
"""Create an ROI overlap montage and Dice table from run_all_metric_tests.py."""
from __future__ import annotations

import argparse
import html
import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import SimpleITK as sitk
from scipy import ndimage


LABELS = ((1, "Acetabulum", "deepskyblue", "orangered"),
          (2, "Femur", "gold", "limegreen"))


def dice(fixed: np.ndarray, warped: np.ndarray, label: int) -> float:
    a, b = fixed == label, warped == label
    denom = int(a.sum()) + int(b.sum())
    return 2.0 * int(np.logical_and(a, b).sum()) / denom if denom else float("nan")


def surface_scores(fixed: np.ndarray, warped: np.ndarray, label: int,
                   spacing_zyx: tuple[float, float, float]) -> tuple[float, float]:
    union = (fixed == label) | (warped == label)
    if not union.any():
        return float("nan"), float("nan")
    coords = np.where(union)
    bounds = tuple(slice(max(int(axis.min()) - 1, 0), min(int(axis.max()) + 2, union.shape[i]))
                   for i, axis in enumerate(coords))
    # Restrict the EDT to the union bounding box; this preserves every surface
    # point and its nearest counterpart while avoiding full-volume transforms.
    a, b = (fixed[bounds] == label), (warped[bounds] == label)
    if not a.any() or not b.any():
        return float("nan"), float("nan")
    structure = ndimage.generate_binary_structure(3, 1)
    sa = a & ~ndimage.binary_erosion(a, structure=structure, border_value=0)
    sb = b & ~ndimage.binary_erosion(b, structure=structure, border_value=0)
    to_a = ndimage.distance_transform_edt(~sa, sampling=spacing_zyx)[sb]
    to_b = ndimage.distance_transform_edt(~sb, sampling=spacing_zyx)[sa]
    distances = np.concatenate((to_a, to_b))
    return float(np.mean(distances)), float(np.percentile(distances, 95))


def image_ncc(fixed: np.ndarray, warped: np.ndarray, roi: np.ndarray) -> float:
    a, b = fixed[roi].astype(np.float64), warped[roi].astype(np.float64)
    if a.size < 2 or np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=Path("metric_tests_all/summary.json"))
    parser.add_argument("--out", type=Path, default=Path("metric_tests_all/roi_report"))
    args = parser.parse_args()
    summary_path = args.summary.resolve()
    summary = json.loads(summary_path.read_text())
    out = args.out if args.out.is_absolute() else (Path.cwd() / args.out)
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    mplus = Path(summary["mplus"])
    if not mplus.is_file():
        parser.error(f"mplus executable missing: {mplus}")

    successful = [r for r in summary["results"] if r.get("status") == "passed"]
    if not successful:
        parser.error("summary has no passed registrations")
    first_cfg = json.loads(Path(successful[0]["config"]).read_text())
    fixed_path = Path(first_cfg["inputs"]["fixed"])
    fixed_label_path = Path(first_cfg["inputs"]["fixed_labels"])
    moving_label_path = Path(first_cfg["inputs"]["moving_labels"])
    fixed_image = sitk.ReadImage(str(fixed_path))
    fixed_labels_img = sitk.ReadImage(str(fixed_label_path))
    fixed_labels = sitk.GetArrayFromImage(fixed_labels_img)
    fixed_intensity = sitk.GetArrayFromImage(fixed_image).astype(np.float64)
    spacing_zyx = tuple(reversed(fixed_image.GetSpacing()))

    # Raw identity-grid comparison gives a shared before-registration reference.
    moving_label_img = sitk.ReadImage(str(moving_label_path))
    identity = sitk.Transform(3, sitk.sitkIdentity)
    baseline_label_path = out / "unregistered_identity_warped_labels.nii.gz"
    baseline_label_img = sitk.Resample(moving_label_img, fixed_image, identity,
                                       sitk.sitkNearestNeighbor, 0, moving_label_img.GetPixelID())
    sitk.WriteImage(baseline_label_img, str(baseline_label_path), True)
    baseline_image_path = out / "unregistered_identity_warped_image.nii.gz"
    moving_intensity_img = sitk.ReadImage(str(first_cfg["inputs"]["moving"]))
    baseline_image_img = sitk.Resample(moving_intensity_img, fixed_image, identity,
                                       sitk.sitkLinear, 0.0, moving_intensity_img.GetPixelID())
    sitk.WriteImage(baseline_image_img, str(baseline_image_path), True)
    baseline_labels = sitk.GetArrayFromImage(baseline_label_img)
    baseline_intensity = sitk.GetArrayFromImage(baseline_image_img).astype(np.float64)
    baseline = {"metric": "unregistered_identity", "status": "ok", "seconds": 0.0,
                "warped_labels": str(baseline_label_path), "warped_image": str(baseline_image_path)}
    for label, name, _, _ in LABELS:
        baseline[f"dice_{name.lower()}"] = dice(fixed_labels, baseline_labels, label)
        assd, hd95 = surface_scores(fixed_labels, baseline_labels, label, spacing_zyx)
        baseline[f"assd_{name.lower()}_mm"] = assd
        baseline[f"hd95_{name.lower()}_mm"] = hd95
    baseline["image_ncc_in_roi"] = image_ncc(fixed_intensity, baseline_intensity, fixed_labels > 0)
    baseline["mean_dice"] = float(np.nanmean([baseline["dice_acetabulum"], baseline["dice_femur"]]))

    results = [baseline]
    for entry in successful:
        cfg_path = Path(entry["config"])
        config = json.loads(cfg_path.read_text())
        transform = Path(config["outputs"]["transform"])
        if not transform.is_absolute():
            transform = (summary_path.parent / transform).resolve()
        configured_labels = config.get("outputs", {}).get("labels")
        warped_path = Path(configured_labels) if configured_labels else out / f"{entry['metric']}_warped_labels.nii.gz"
        if not warped_path.is_absolute():
            warped_path = (summary_path.parent / warped_path).resolve()
        if not warped_path.is_file():
            # Older smoke-test configs did not ask Mplus to save warped labels.
            command = [str(mplus), "apply", str(moving_label_path), "-r", str(fixed_path),
                       "-t", str(transform), "-o", str(warped_path), "--labels"]
            proc = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if proc.returncode != 0:
                results.append({"metric": entry["metric"], "status": "label_resample_failed", "message": proc.stdout.strip()})
                continue
        warped_labels = sitk.GetArrayFromImage(sitk.ReadImage(str(warped_path)))
        if warped_labels.shape != fixed_labels.shape:
            results.append({"metric": entry["metric"], "status": "grid_mismatch"})
            continue
        image_path = Path(config["outputs"]["image"])
        if not image_path.is_absolute():
            image_path = (summary_path.parent / image_path).resolve()
        warped_image = sitk.GetArrayFromImage(sitk.ReadImage(str(image_path))).astype(np.float64)
        row = {"metric": entry["metric"], "status": "ok", "seconds": entry.get("seconds"),
               "warped_labels": str(warped_path),
               "warped_image": str(image_path)}
        for label, name, _, _ in LABELS:
            key = name.lower()
            row[f"dice_{key}"] = dice(fixed_labels, warped_labels, label)
            assd, hd95 = surface_scores(fixed_labels, warped_labels, label, spacing_zyx)
            row[f"assd_{key}_mm"] = assd
            row[f"hd95_{key}_mm"] = hd95
        row["mean_dice"] = float(np.nanmean([row["dice_acetabulum"], row["dice_femur"]]))
        row["image_ncc_in_roi"] = image_ncc(fixed_intensity, warped_image, fixed_labels > 0)
        results.append(row)

    okay = [row for row in results if row["status"] == "ok"]
    if not okay:
        (out / "report.json").write_text(json.dumps({"results": results}, indent=2) + "\n")
        parser.error("could not resample ROI labels for any registration; see report.json")

    # Pick the axial slice containing the largest combined fixed ROI area.
    roi_by_slice = np.count_nonzero(fixed_labels > 0, axis=(1, 2))
    z = int(np.argmax(roi_by_slice))
    background = sitk.GetArrayFromImage(fixed_image)[z]
    lo, hi = np.percentile(background, [1, 99.5])
    if hi <= lo:
        lo, hi = float(background.min()), float(background.max() or 1)

    cols = 4
    rows = int(np.ceil(len(okay) / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(5.2 * cols, 4.8 * rows), squeeze=False)
    for ax, item in zip(axes.flat, okay):
        warped = sitk.GetArrayFromImage(sitk.ReadImage(item["warped_labels"]))[z]
        ax.imshow(background, cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
        for label, name, fixed_color, warped_color in LABELS:
            fixed_mask, warped_mask = fixed_labels[z] == label, warped == label
            if fixed_mask.any():
                ax.contour(fixed_mask, levels=[0.5], colors=[fixed_color], linewidths=1.15)
            if warped_mask.any():
                ax.contour(warped_mask, levels=[0.5], colors=[warped_color], linewidths=1.15,
                           linestyles="dashed")
        ax.set_title(f"{item['metric']}\nDice A {item['dice_acetabulum']:.3f} · F {item['dice_femur']:.3f}", fontsize=11)
        ax.set_axis_off()
    for ax in axes.flat[len(okay):]:
        ax.set_axis_off()
    legend = [Line2D([0], [0], color="deepskyblue", lw=2, label="Fixed acetabulum"),
              Line2D([0], [0], color="orangered", lw=2, ls="--", label="Warped acetabulum"),
              Line2D([0], [0], color="gold", lw=2, label="Fixed femur"),
              Line2D([0], [0], color="limegreen", lw=2, ls="--", label="Warped femur")]
    fig.suptitle(f"ROI overlap after registration — axial slice {z}", fontsize=17)
    fig.legend(handles=legend, loc="lower center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0.035, 1, 0.96))
    png = out / "roi_overlay_montage.png"
    fig.savefig(png, dpi=160, bbox_inches="tight")
    plt.close(fig)

    report = {"source_summary": str(summary_path), "fixed_image": str(fixed_path),
              "fixed_labels": str(fixed_label_path), "moving_labels": str(moving_label_path),
              "axial_slice_index": z,
              "note": "Dice for label/dice metric runs is in-sample because those metrics optimize these same ROIs.",
              "results": results}
    report_path = out / "report.json"
    report_path.write_text(json.dumps(report, indent=2, allow_nan=True) + "\n")
    table_rows = "\n".join(
        f"<tr><td>{html.escape(r['metric'])}</td><td>{r.get('seconds', 0.0):.1f}</td>"
        f"<td>{r.get('dice_acetabulum', float('nan')):.4f}</td>"
        f"<td>{r.get('dice_femur', float('nan')):.4f}</td><td>{r.get('assd_acetabulum_mm', float('nan')):.2f}</td>"
        f"<td>{r.get('assd_femur_mm', float('nan')):.2f}</td><td>{r.get('hd95_acetabulum_mm', float('nan')):.2f}</td>"
        f"<td>{r.get('hd95_femur_mm', float('nan')):.2f}</td><td>{r.get('image_ncc_in_roi', float('nan')):.4f}</td>"
        f"<td>{r.get('mean_dice', float('nan')):.4f}</td></tr>" for r in okay)
    skipped_rows = [r for r in summary["results"] if r.get("status") != "passed"]
    skipped_html = "".join(f"<li>{html.escape(r['metric'])}: {html.escape(r.get('reason', r.get('status', 'skipped')))}</li>"
                           for r in skipped_rows) or "<li>None</li>"
    page = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Registration ROI overlap report</title>
<style>body{{font:16px system-ui,sans-serif;max-width:1500px;margin:2rem auto;padding:0 1rem;color:#222}}img{{width:100%;height:auto}}table{{border-collapse:collapse}}th,td{{padding:.5rem 1rem;border-bottom:1px solid #ccc;text-align:right}}th:first-child,td:first-child{{text-align:left}}.note{{color:#555}}</style></head>
<body><h1>Metric comparison: ROI overlap after registration</h1>
<p>Shared setup: {html.escape(str(summary.get('initialization', 'common initialization')))}; {html.escape(str(summary.get('transform', 'same transform')))} transform; {html.escape(str(summary.get('optimizer', 'RSGD')))}; levels {html.escape(str(summary.get('levels', [])))}; {summary.get('iterations_per_level', '—')} iterations/level; sampling {summary.get('sampling', '—')}.</p>
<p>Fixed-image axial slice {z}. Solid contours are fixed ROIs; dashed contours are the moving ROIs resampled through each saved transform.</p>
<img src="roi_overlay_montage.png" alt="ROI overlay montage across metrics">
<h2>Independent outcome measures</h2><p>Dice and symmetric surface distances (ASSD/HD95) compare the propagated moving ROIs to the fixed ROIs. ROI NCC compares registered intensities inside the fixed ROI mask. The identity row is the unregistered baseline.</p>
<table><thead><tr><th>Run</th><th>Seconds</th><th>Dice acet.</th><th>Dice femur</th><th>ASSD acet. mm</th><th>ASSD femur mm</th><th>HD95 acet. mm</th><th>HD95 femur mm</th><th>ROI intensity NCC</th><th>Mean Dice</th></tr></thead><tbody>{table_rows}</tbody></table>
<p class="note">The label and dice objectives are evaluated against the same ROIs they optimize, so their ROI overlap is an in-sample measure. Other metrics are evaluated with the same ROI scores.</p>
<h2>Skipped or unavailable</h2><ul>{skipped_html}</ul>
<p>Source images: {html.escape(str(fixed_path))} and {html.escape(str(moving_label_path))}. JSON details: <a href="report.json">report.json</a>.</p></body></html>"""
    (out / "index.html").write_text(page)
    print(f"HTML report: {out / 'index.html'}")
    print(f"Montage: {png}")
    print(f"Dice table: {report_path}")
    completed_metrics = [r for r in okay if r["metric"] != "unregistered_identity"]
    if len(completed_metrics) != len(successful):
        print(f"Warning: {len(successful) - len(completed_metrics)} label resampling operation(s) failed")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
