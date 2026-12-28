"""Automatic file workflow using the native bounded calibration framework."""
import argparse
import json
from pathlib import Path
import shutil
import time


def auto_register(fixed, moving, *, output, seconds=60, profile='balanced',
                  fixed_labels=None, moving_labels=None, config=None, resume=False):
    """Return the best accepted map under budget and resample originals once.

    Calibration already registers its probes/refinement. This workflow reuses
    its exact selected map rather than optimizing that successful job again.
    The selected spatial resolution and fallback status remain in the report.
    """
    import os
    if os.name != "posix":
        raise RuntimeError("Automatic calibration requires POSIX process control; use Linux or WSL")
    import fcntl
    from . import calibration as engine, read_transform, warp, warp_labels
    import SimpleITK as sitk
    root = Path(output).resolve()
    begin = time.monotonic()
    root.mkdir(parents=True, exist_ok=True)
    with (root/'.workflow.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        result = engine.calibrate(fixed, moving, config, output=root/'calibration',
            seconds=seconds, profile=profile, fixed_labels=fixed_labels,
            moving_labels=moving_labels, resume=resume)
        receipt = root/'registration.json'
        if receipt.exists():
            previous = json.loads(receipt.read_text())
            if previous.get('selected_config_sha256') != result.get('selected_config_sha256'):
                raise ValueError('Selected automatic configuration changed')
            for record in previous.get('artifacts', {}).values():
                if engine._hash(record['path']) != record['sha256']:
                    raise ValueError('Automatic output changed')
            return previous
        report = {'status': 'no_acceptable_map', 'profile': profile,
                  'selected_config': result.get('selected_config'),
                  'selected_config_sha256': result.get('selected_config_sha256'),
                  'selected_result_kind': result.get('selected_result_kind'),
                  'calibration_report': str(root/'calibration/quality_report.json'),
                  'artifacts': {}, 'scientific_usefulness': 'not independently established'}
        if result.get('selected_transform'):
            export_begin = time.monotonic()
            source = result['selected_transform']
            if engine._hash(source['path']) != source['sha256']:
                raise ValueError('Selected native map changed')
            target = root/'transform.h5'
            if target.exists() and engine._hash(target) != source['sha256']:
                raise ValueError('Existing output transform differs')
            if not target.exists():
                shutil.copy2(source['path'], target)
            transform = read_transform(str(target))
            image = root/'registered.nii.gz'
            sitk.WriteImage(warp(moving, transform, fixed).to_sitk(), str(image))
            for name, path in [('transform', target), ('image', image)]:
                report['artifacts'][name] = {'path': str(path), 'sha256': engine._hash(path)}
            if moving_labels is not None:
                label = root/'registered_labels.nii.gz'
                sitk.WriteImage(warp_labels(moving_labels, transform, fixed).to_sitk(), str(label))
                report['artifacts']['labels'] = {'path': str(label), 'sha256': engine._hash(label)}
            for name in ('backward_transform', 'inverse_transform'):
                source = result.get('selected_'+name)
                if not source: continue
                if engine._hash(source['path']) != source['sha256']:
                    raise ValueError('Selected directional map changed')
                path = root/(name+'.h5')
                if path.exists() and engine._hash(path) != source['sha256']:
                    raise ValueError('Existing directional map differs')
                if not path.exists(): shutil.copy2(source['path'], path)
                report['artifacts'][name] = {'path': str(path), 'sha256': engine._hash(path)}
                if name == 'backward_transform':
                    reverse = read_transform(path)
                    image = root/'backward_registered.nii.gz'
                    sitk.WriteImage(warp(fixed, reverse, moving).to_sitk(), str(image))
                    report['artifacts']['backward_image'] = {'path': str(image), 'sha256': engine._hash(image)}
                    if fixed_labels is not None:
                        label = root/'backward_registered_labels.nii.gz'
                        sitk.WriteImage(warp_labels(fixed_labels, reverse, moving).to_sitk(), str(label))
                        report['artifacts']['backward_labels'] = {'path': str(label), 'sha256': engine._hash(label)}
            report['final_export_seconds'] = time.monotonic()-export_begin
            report['status'] = ('accepted_deformable' if result.get('selected_result_kind') ==
                                'accepted_deformable_stage' else 'fallback_or_linear_only')
            report['resolution_scope'] = 'Exact selected bounded probe/refinement; output grid does not imply full-resolution optimization'
        report['total_seconds'] = time.monotonic()-begin
        report['budget_scope'] = 'Calibration worker deadline; final original-grid exports are separate measured work'
        engine._json(receipt, report)
        return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixed')
    parser.add_argument('moving')
    parser.add_argument('--output', required=True)
    parser.add_argument('--seconds', type=float, default=60)
    parser.add_argument('--profile', choices=['fast', 'balanced', 'accurate'], default='balanced')
    parser.add_argument('--fixed-labels')
    parser.add_argument('--moving-labels')
    parser.add_argument('--config')
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    report = auto_register(args.fixed, args.moving, output=args.output, seconds=args.seconds,
        profile=args.profile, fixed_labels=args.fixed_labels, moving_labels=args.moving_labels,
        config=args.config, resume=args.resume)
    print(json.dumps(report))
    if report['status'] != 'accepted_deformable':
        raise SystemExit(2)


if __name__ == '__main__':
    main()
