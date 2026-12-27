#!/usr/bin/env python3
"""Prepare one frozen, owner-run FT1025 CPU smoke test; preparation never registers."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import signal
import socket
import subprocess
import sys
import time


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write(path, data):
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)


def prepare(args):
    repo = Path(__file__).resolve().parents[2]
    cache = args.manifest.resolve()
    meta = json.loads(cache.read_text())
    record = meta['cases']['FT1025']
    if record.get('working_resolution_mm') != 2:
        raise ValueError('Expected the frozen 2 mm smoke cache')
    inputs = {}
    for key in ('fixed', 'moving', 'fixed_guide', 'moving_guide'):
        p = Path(record['inputs'][key])
        p = p.resolve() if p.is_absolute() else (cache.parent / p).resolve()
        expected = meta['files'][str(p)]['sha256']
        if digest(p) != expected:
            raise ValueError('Frozen cache fingerprint differs: ' + str(p))
        inputs[key] = str(p)
    initial = None
    parent_fingerprints = []
    if args.refine_from:
        parent = args.refine_from.resolve()
        parent_manifest = json.loads((parent / 'manifest.json').read_text())
        parent_status = json.loads((parent / 'status.json').read_text())
        parent_config = json.loads((parent / 'config.json').read_text())
        if parent_manifest['inputs'] != inputs or parent_status['jobs']['registration']['state'] != 'completed':
            raise ValueError('Fine continuation requires a completed registration of the identical cached inputs')
        initial = Path(parent_config['outputs']['transform'])
        expected = parent_status['jobs']['registration']['artifacts'].get(str(initial))
        if not expected or digest(initial) != expected:
            raise ValueError('Parent transform fingerprint differs or is missing')
        previous_grid = parent_config['stages'][-1].get('grid', {}).get('spacing_mm', 0)
        if not isinstance(previous_grid, (float, int)) or not 0 < args.fine_grid_mm < previous_grid:
            raise ValueError('Fine continuation grid must be smaller than the previous final grid')
        for name, expected in parent_manifest['sha256'].items():
            if digest(name) != expected:
                raise ValueError('Parent frozen file differs: ' + name)
        parent_fingerprints = [parent / name for name in ('manifest.json', 'status.json', 'config.json')]
    elif args.initialization == 'cached-coarse':
        initial = Path(record['historical']['rigid'])
        initial = initial.resolve() if initial.is_absolute() else (cache.parent / initial).resolve()
        if digest(initial) != meta['files'][str(initial)]['sha256']:
            raise ValueError('Cached coarse transform fingerprint differs')
    reused = None
    if args.reuse_build_from:
        previous = args.reuse_build_from.resolve()
        old_manifest = json.loads((previous / 'manifest.json').read_text())
        for name, expected in old_manifest['sha256'].items():
            if digest(name) != expected:
                raise ValueError('Previous handoff fingerprint differs: ' + name)
        # These gates build native targets with Python OFF. Python tests under
        # src/test are not compilation inputs; CMake and all native files must match.
        configure = json.loads((previous / 'status.json').read_text())['jobs']['configure']['command']
        if '-DMPLUS_BUILD_PYTHON=OFF' not in configure:
            raise ValueError('Native-only build reuse requires a prior Python-OFF configuration')
        def native_files(directory):
            return {str(p.relative_to(directory)): digest(p) for p in directory.rglob('*')
                    if p.is_file() and not (p.suffix == '.py' and p.parent == directory / 'test')}
        old_files = native_files(previous / 'source/src')
        new_files = native_files(repo / 'src')
        if old_files != new_files or old_manifest['itk_dir'] != str(args.itk_dir.resolve()):
            raise ValueError('Build reuse requires identical native source and ITK configuration')
        old_status = json.loads((previous / 'status.json').read_text())
        checked = {}
        for job in ('configure', 'build', 'linear_sequence_regression', 'anatomical_safeguards_regression'):
            entry = old_status['jobs'][job]
            if entry['state'] != 'completed':
                raise ValueError('Previous native gate did not complete: ' + job)
            for name, expected in entry['artifacts'].items():
                if digest(name) != expected:
                    raise ValueError('Previous built artifact differs: ' + name)
            checked[job] = entry
        reused = {'directory': str(previous / 'build'), 'handoff': str(previous), 'verified_jobs': checked}
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    source = out / 'source'
    source.mkdir()
    shutil.copytree(repo / 'src', source / 'src')
    for name in ('LICENSE', 'THIRD_PARTY_NOTICES.md'):
        shutil.copy2(repo / name, source / name)
    shutil.copy2(__file__, out / 'run.py')
    result = out / 'result'
    metric = {'mi': {'weight': 1, 'sampling': 0.1},
              'label': {'weight': 0.2, 'sampling': 0.1},
              'minimum_samples': 2000, 'weight_mode': 'consistent',
              'spatial_derivatives': 'consistent'}
    levels = [{'shrink': 2, 'smoothing_mm': 1}, {'shrink': 1, 'smoothing_mm': 0}]
    stages = []
    for transform in ('rigid', 'similarity'):
        stages.append({'name': transform, 'transform': transform,
                       'initializer': 'identity', 'linear_handoff': 'compose',
                       'levels': levels, 'metric': metric,
                       'optimizer': {'type': 'rsgd', 'scales': 'physical_shift', 'iterations': 20}})
    stages.append({'name': 'bspline_30mm', 'transform': 'bspline', 'initializer': 'approximate',
                   'levels': levels, 'metric': metric,
                   'grid': {'geometry': 'exact_spacing', 'spacing_mm': 30, 'border_knots': 1},
                   'regularization': {'bending': 500},
                   'optimizer': {'type': 'lbfgsb', 'iterations': 15, 'evaluations': 45}})
    if args.refine_from:
        stages = [stages[-1]]
        stages[0].update(name=f'bspline_{args.fine_grid_mm:g}mm', levels=[{'shrink': 1, 'smoothing_mm': 0}])
        stages[0]['grid']['spacing_mm'] = args.fine_grid_mm
        stages[0]['optimizer'].update(iterations=args.fine_iterations, evaluations=args.fine_evaluations)
    config = {'schema': 'mplus.config', 'version': 1, 'backend': 'cpu', 'threads': 4, 'seed': 42,
              'inputs': {'fixed': inputs['fixed'], 'moving': inputs['moving'],
                         'fixed_labels': inputs['fixed_guide'], 'moving_labels': inputs['moving_guide']},
              'outputs': {k: str(result / v) for k, v in {
                  'image': 'warped.nii.gz', 'labels': 'warped_labels.nii.gz',
                  'transform': 'transform.h5', 'jacobian': 'jacobian.nii.gz'}.items()},
              'registration': {'initialization': {'strategy': 'roi'},
                  'debug': {'enabled': True, 'directory': str(result / 'history'),
                            'maximum_frames': 16, 'maximum_bytes': 67108864,
                            'every_iterations': 10, 'snapshot_inputs': False},
                  'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True,
                      'reject_optimizer_failures': True, 'preserve_roi_quality': True,
                      'continue_after_rejection': True, 'roi_quality_tolerance': 0.01,
                      'minimum_jacobian': 0.1, 'maximum_fold_fraction': 0,
                      'minimum_mapped_fraction': 0.5, 'tissues': {'1': {}, '2': {}}}},
              'stages': stages}
    write(out / 'config.json', config)
    if initial:
        config['inputs']['initial_transform'] = str(initial)
        write(out / 'config.json', config)
    itk = args.itk_dir.resolve() / 'ITKConfig.cmake'
    paths = [*source.rglob('*'), out / 'config.json', out / 'run.py', cache, itk,
             *map(Path, inputs.values())]
    if initial:
        paths.append(initial)
    paths.extend(parent_fingerprints)
    if reused:
        paths.extend([previous / 'manifest.json', previous / 'status.json'])
        for entry in reused['verified_jobs'].values():
            paths.extend(map(Path, entry['artifacts']))
    fingerprints = {str(p): digest(p) for p in paths if p.is_file()}
    write(out / 'manifest.json', {'purpose': 'New FT1025 CPU engineering smoke, not historical replay',
          'commit': subprocess.check_output(['git', '-C', str(repo), 'rev-parse', 'HEAD'], text=True).strip(),
          'hostname': socket.gethostname(), 'platform': platform.platform(), 'python': sys.executable,
          'itk_dir': str(itk.parent), 'inputs': inputs, 'sha256': fingerprints,
          'initialization': 'previous_saved_map' if args.refine_from else args.initialization, 'reuse_build': reused,
          'refine_from': str(args.refine_from.resolve()) if args.refine_from else None,
          'quality_scope': 'Guidance labels participate in fitting and are not independent ground truth'})
    print(f'Prepared only. Run after other validation jobs finish:\n{sys.executable} {out / "run.py"} --execute')


def execute():
    import fcntl
    root = Path(__file__).resolve().parent
    lock = (root / '.lock').open('w')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    manifest = json.loads((root / 'manifest.json').read_text())
    for name, expected in manifest['sha256'].items():
        if digest(name) != expected:
            raise ValueError('Fingerprint mismatch: ' + name)
    status_path = root / 'status.json'
    state = json.loads(status_path.read_text()) if status_path.exists() else {'jobs': {}}
    env = dict(os.environ, OMP_NUM_THREADS='4', ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS='4')
    reused = manifest.get('reuse_build')
    build = Path(reused['directory']) if reused else root / 'build'
    result = root / 'result'
    result.mkdir(exist_ok=True)

    def step(name, command, limit, outputs=(), patient=False):
        old = state['jobs'].get(name, {})
        if old.get('state') == 'completed':
            if not all(Path(p).is_file() and digest(p) == h for p, h in old['artifacts'].items()):
                raise ValueError('Completed output changed: ' + name)
            print('Reusing ' + name, flush=True)
            return
        if patient and old:
            raise RuntimeError('Registration was already attempted; inspect preserved artifacts before preparing another run')
        entry = {'state': 'running', 'command': list(map(str, command)), 'limit_seconds': limit}
        state.update(state='running', current_job=name)
        state['jobs'][name] = entry
        write(status_path, state)
        print('Running ' + name + ' (log: ' + str(root / (name + '.log')) + ')', flush=True)
        start = time.monotonic()
        with (root / (name + '.log')).open('w') as log:
            process = subprocess.Popen(list(map(str, command)), stdout=log, stderr=subprocess.STDOUT,
                                       env=env, cwd=root, start_new_session=True)
            try:
                code = process.wait(timeout=limit)
            except (subprocess.TimeoutExpired, KeyboardInterrupt):
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    process.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                code = 124
        entry.update(state='completed' if code == 0 else 'failed', exit_code=code,
                     seconds=time.monotonic() - start,
                     artifacts={str(p): digest(p) for p in outputs if Path(p).is_file()})
        if len(entry['artifacts']) != len(outputs):
            entry['state'] = 'failed'
        state.update(state=entry['state'], current_job=None)
        write(status_path, state)
        if entry['state'] != 'completed':
            raise RuntimeError(name + ' failed; inspect its log')

    native = build / 'bin/mplus'
    if reused:
        print('Reusing fingerprint-verified native build and passed regression checks from ' + reused['handoff'], flush=True)
        state['reused_native_validation'] = reused
        write(status_path, state)
    else:
        step('configure', ['cmake', '-S', root / 'source/src', '-B', build,
             '-DCMAKE_BUILD_TYPE=Release', '-DMPLUS_BUILD_LEGACY=ON', '-DMPLUS_BUILD_PYTHON=OFF',
             '-DMPLUS_ENABLE_CUDA=OFF', '-DBUILD_TESTING=ON', '-DITK_DIR=' + manifest['itk_dir']],
             120, [build / 'CMakeCache.txt'])
        step('build', ['cmake', '--build', build, '--parallel', '2', '--target', 'mplus', 'mplus-debug',
             'linear_sequence_regression', 'anatomical_safeguards_regression'], 1800,
             [native, build / 'bin/mplus-debug', build / 'tests/linear_sequence_regression',
              build / 'tests/anatomical_safeguards_regression'])
        for name in ('linear_sequence_regression', 'anatomical_safeguards_regression'):
            step(name, [build / 'tests' / name], 30)
    step('config_check', [native, 'register', '-c', root / 'config.json', '--dry-run',
         '--save-config', root / 'resolved_config.json'], 30, [root / 'resolved_config.json'])
    step('registration', ['/usr/bin/time', '-v', native, 'register', '-c', root / 'resolved_config.json'],
         900, [Path(p) for p in json.loads((root / 'config.json').read_text())['outputs'].values()], patient=True)
    for axis in (0, 1, 2):
        dest = result / ('frames_axis' + str(axis))
        step('render_axis' + str(axis), [build / 'bin/mplus-debug', result / 'history', '--out', dest,
             '--axis', str(axis), '--spacing-mm', '1', '--orientation', 'landscape', '--annotate'],
             120, [dest / 'index.json'])
    import numpy as np
    import SimpleITK as sitk
    inputs = manifest['inputs']
    fixed = sitk.ReadImage(inputs['fixed'])
    target = sitk.Resample(sitk.ReadImage(inputs['fixed_guide']), fixed, sitk.Transform(3, sitk.sitkIdentity),
                           sitk.sitkNearestNeighbor, 0)
    before = sitk.Resample(sitk.ReadImage(inputs['moving_guide']), fixed, sitk.Transform(3, sitk.sitkIdentity),
                           sitk.sitkNearestNeighbor, 0)
    initial_path = json.loads((root / 'config.json').read_text())['inputs'].get('initial_transform')
    coarse = sitk.Resample(sitk.ReadImage(inputs['moving_guide']), fixed,
                          sitk.ReadTransform(initial_path) if initial_path else sitk.Transform(3, sitk.sitkIdentity),
                          sitk.sitkNearestNeighbor, 0)
    a, b, c, d = (sitk.GetArrayFromImage(x) for x in (target, before,
                   sitk.ReadImage(str(result / 'warped_labels.nii.gz')), coarse))
    def dice(x, y, label):
        n = int((x == label).sum() + (y == label).sum())
        return float(2 * ((x == label) & (y == label)).sum() / n) if n else None
    j = sitk.GetArrayFromImage(sitk.ReadImage(str(result / 'jacobian.nii.gz')))
    finite = np.isfinite(j)
    lines = (root / 'registration.log').read_text().splitlines()
    quality = [json.loads(line.split('deformation_quality:', 1)[1])
               for line in lines if line.lstrip().startswith('deformation_quality:')]
    write(root / 'summary.json', {'processing': 'completed', 'backend': 'cpu', 'case': 'FT1025',
          'initialization': manifest.get('initialization', 'roi'),
          'resolution_mm': 2, 'guidance_dice': {str(k): {'before_identity': dice(a, b, k),
              'coarse_input_map': dice(a, d, k) if initial_path else None,
              'returned_map': dice(a, c, k)} for k in (1, 2)},
          'attempt_quality_reports': quality,
          'fallbacks': [line for line in lines if line.startswith('Mplus fallback:')],
          'jacobian': {'minimum': float(j[finite].min()) if finite.any() else None,
                       'finite_fraction': float(finite.mean()),
                       'nonpositive_fraction_all_nodes': float((finite & (j <= 0)).mean())},
          'quality_gate': 'Not automatically accepted. Review returned checkpoint, fallback logs and PNGs; labels are fitting guidance, not held-out truth.',
          'registration_seconds_includes_outputs': state['jobs']['registration']['seconds']})
    state.update(state='completed_review_required', current_job=None)
    write(status_path, state)
    print('Finished. Review ' + str(root / 'summary.json'), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute', action='store_true', help='Run only from a prepared frozen directory')
    parser.add_argument('--manifest', type=Path, default=Path('/data/PROJECTS/mplus-regression/profile-cache/smoke/manifest.json'))
    parser.add_argument('--itk-dir', type=Path, default=Path('/data/SRC/itk/ITK-5.4.8-build'))
    parser.add_argument('--out', type=Path)
    parser.add_argument('--initialization', choices=('roi', 'cached-coarse'), default='cached-coarse',
                        help='Oxford refinement defaults to the frozen historical coarse map; roi requests from-scratch ROI screening')
    parser.add_argument('--reuse-build-from', type=Path,
                        help='Reuse completed native gates only after identical-source and artifact verification')
    parser.add_argument('--refine-from', type=Path, help='Completed Oxford handoff: run only one fine B-spline from its saved map')
    parser.add_argument('--fine-grid-mm', type=float, default=15)
    parser.add_argument('--fine-iterations', type=int, default=20)
    parser.add_argument('--fine-evaluations', type=int, default=60)
    args = parser.parse_args()
    if args.execute:
        if Path(__file__).name != 'run.py':
            parser.error('Prepare a handoff first, then execute its frozen run.py')
        execute()
    else:
        if args.out is None:
            parser.error('--out is required for preparation')
        import math
        if not math.isfinite(args.fine_grid_mm) or args.fine_grid_mm <= 0 or min(args.fine_iterations, args.fine_evaluations) <= 0:
            parser.error('Fine grid and optimizer budgets must be positive and finite')
        prepare(args)
