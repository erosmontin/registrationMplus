#!/usr/bin/env python3
"""Prepare/resume atlas water-only registration to Dixon patients and controls.

Preparation inventories files and freezes the runner, executable and configuration;
it never registers subjects. Execute the generated run.py under the owner's control.
"""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import html
import json
import os
from pathlib import Path
import platform
import re
import shutil
import signal
import socket
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
DEFAULT_BINARY = ROOT / 'build-v21-validation/oxford-ft1025-01/build/bin/mplus'
SAMPLED_METRICS = {'mi', 'nmi', 'mse', 'label', 'dice', 'huber', 'charbonnier',
                   'lncc', 'mind', 'ants_nc', 'joint_histogram_mi'}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    tmp.replace(path)


def sampling_attempts(stage, fractions):
    """Return the baseline then distinct denser sampling profiles; never retune weights."""
    attempts = [(copy.deepcopy(stage), {})]
    if stage['transform'] != 'bspline' or stage.get('method', 'image') != 'image':
        return attempts
    previous = copy.deepcopy(stage)
    for fraction in fractions:
        retry = copy.deepcopy(stage)
        changes = {}
        for key, term in retry.get('metric', {}).items():
            if key not in SAMPLED_METRICS or not isinstance(term, dict):
                continue
            if not (term.get('weight', 0) or term.get('derivative', term.get('weight', 0))):
                continue
            # Caller passes the native resolved config, including effective defaults.
            if 'sampling' not in term:
                raise ValueError('Sampling recovery requires native-resolved metric defaults')
            before = term['sampling']
            if before > 0 and before < fraction:
                term['sampling'] = fraction
                changes[key] = {'from': before, 'to': fraction}
        if retry != previous:
            attempts.append((retry, changes))
            previous = retry
    return attempts


def validate_sampling_recovery(config, fractions):
    import math
    if not isinstance(fractions, (list, tuple)) or len(fractions) > 3 or any(isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or not 0 < x <= 1 for x in fractions) or any(a >= b for a,b in zip(fractions, fractions[1:])):
        raise ValueError('Sampling recovery requires at most three strictly increasing fractions in (0,1]')
    if not fractions:
        return
    if any(s.get('method', 'image') != 'image' for s in config['stages']):
        raise ValueError('Sampling retries currently require image stages; ROI surface recovery uses its own bounded controls')
    registration = config.get('registration', {})
    quality = registration.get('deformation_quality', {})
    if not all(quality.get(key) for key in ('enabled', 'reject', 'rollback')):
        raise ValueError('Sampling retries require enabled/reject/rollback quality safeguards')
    if registration.get('bidirectional') or registration.get('symmetric') or registration.get('compute_inverse') or config.get('backward_stages'):
        raise ValueError('Sampling retries currently require independent forward registration without inverse generation')
    if quality.get('checkpoint_scope', 'pipeline') != 'pipeline':
        raise ValueError('Sampling retries currently require pipeline checkpoints')
    if any(s['transform'] == 'svf' for s in config['stages']) or config.get('inputs', {}).get('initial_landmarks'):
        raise ValueError('Sampling retries do not yet support SVF or landmark-file initialization')


def run_sampling_recovery(binary, config, folder, fractions, run=None):
    """Restart native stages transactionally; no failed candidate is a retry seed.

    The owner worker supplies one process-tree deadline around this whole function.
    Only a completed native quality rejection triggers another sampling attempt.
    Unexpected process/configuration failures remain fatal.
    """
    validate_sampling_recovery(config, fractions)
    audit = {'schema': 'mplus.sampling_recovery.v1', 'fractions': fractions,
             'state': 'running', 'attempts': [], 'rejected_stages_after_attempts': [],
             'returned_checkpoint': 'initialization'}
    directory = folder / 'attempts'
    directory.mkdir(exist_ok=False)
    index = directory / 'index.json'
    combined_log = folder / 'registration.log'
    current = config.get('inputs', {}).get('initial_transform')
    selected = None
    should_stop = False
    for stage_index, stage in enumerate(config['stages']):
        start_map = current
        profiles = sampling_attempts(stage, fractions)
        for attempt_index, (variant, changes) in enumerate(profiles):
            attempt_dir = directory / f'stage_{stage_index:02d}_attempt_{attempt_index:02d}'
            attempt_dir.mkdir()
            attempt = copy.deepcopy(config)
            attempt['stages'] = [variant]
            if start_map:
                attempt['inputs']['initial_transform'] = str(start_map)
            if attempt['registration'].get('debug', {}).get('enabled'):
                attempt['registration']['debug']['directory'] = str(attempt_dir / 'history')
            attempt['outputs'] = {key: str(attempt_dir / Path(value).name) if value else value
                                  for key, value in config['outputs'].items()}
            save(attempt_dir / 'config.json', attempt)
            item = {'stage_index': stage_index, 'stage': stage['name'], 'attempt': attempt_index,
                    'planned_attempts_for_stage': len(profiles),
                    'state': 'running', 'sampling_changes': changes,
                    'start_map': str(start_map) if start_map else None,
                    'start_map_sha256': sha(start_map) if start_map else None,
                    'config': str(attempt_dir / 'config.json')}
            audit['attempts'].append(item)
            save(index, audit)
            started = time.monotonic()
            try:
                if run is not None:
                    code, lines = run(attempt, attempt_dir)
                else:
                    command = [str(binary), 'register', '-c', str(attempt_dir / 'config.json'),
                               '--save-config', str(attempt_dir / 'resolved_config.json')]
                    if Path('/usr/bin/time').is_file(): command = ['/usr/bin/time', '-v', *command]
                    with (attempt_dir / 'registration.log').open('w') as log:
                        code = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT).returncode
                    lines = (attempt_dir / 'registration.log').read_text().splitlines()
                with combined_log.open('a') as log:
                    log.write('Mplus sampling_attempt: ' + json.dumps(item) + '\n' + '\n'.join(lines) + '\n')
                if code:
                    raise RuntimeError(f'Native attempt exited {code}; no quality retry for an unexpected process failure')
                quality = [json.loads(line.split('deformation_quality:', 1)[1])
                           for line in lines if line.lstrip().startswith('deformation_quality:')]
                stage_quality = [q for q in quality if q.get('direction') == 'forward'
                                 and q.get('checkpoint', '').startswith('stage_0:')]
                if not stage_quality:
                    raise RuntimeError('Native attempt lacks stage quality evidence; recovery cannot infer acceptance')
                passed = all(q['accepted'] for q in stage_quality)
                returned = Path(attempt['outputs']['transform'])
                if not returned.is_file(): raise RuntimeError('Native attempt did not save its returned map')
                # For an initial stage without an explicit map, native rejection
                # returns its accepted initializer. Keep that as the retry seed.
                if start_map is None and not passed:
                    if not any(q.get('checkpoint') == 'initialization' and q.get('accepted') for q in quality):
                        raise RuntimeError('No accepted initialization checkpoint for retry')
                    start_map = str(returned)
                item.update(state='accepted' if passed else 'rejected', seconds=time.monotonic()-started,
                            quality=quality, returned_map=str(returned), returned_map_sha256=sha(returned))
                selected = attempt['outputs']
                current = str(returned)
                save(index, audit)
                if passed:
                    audit['returned_checkpoint'] = f'stage_{stage_index}:' + stage['name']
                    break
            except Exception as error:
                item.update(state='error', reason=str(error), seconds=time.monotonic()-started)
                audit['state'] = 'failed'
                save(index, audit)
                raise
        else:
            audit['rejected_stages_after_attempts'].append(stage_index)
            should_stop = not config['registration']['deformation_quality'].get('continue_after_rejection', False)
        if should_stop: break
    if selected is None:
        raise RuntimeError('Sampling recovery did not produce a returned map')
    for key, value in config['outputs'].items():
        if value:
            source = Path(selected[key])
            if not source.is_file(): raise RuntimeError('Missing selected output: ' + str(source))
            shutil.copy2(source, value)
    audit.update(state='completed', attempts_used=len(audit['attempts']),
                 accepted_new_bspline=any(a['state'] == 'accepted' and config['stages'][a['stage_index']]['transform'] == 'bspline'
                                          for a in audit['attempts']))
    save(index, audit)
    return audit


def discover(root, subjects=None, group='all'):
    selected = set(subjects or [])
    folders = [p for p in sorted(root.iterdir()) if p.is_dir() and re.fullmatch(r'(C-\d+|P\d+-\d+)', p.name)]
    if selected - {p.name for p in folders}:
        raise ValueError('Unknown subject IDs: ' + ', '.join(sorted(selected - {p.name for p in folders})))
    return [p for p in folders if (not selected or p.name in selected)
            and (group == 'all' or (group == 'controls') == p.name.startswith('C-'))]


def default_template(args):
    metric = {'mi': {'weight': 1, 'sampling': args.sampling},
              'label': {'weight': args.label_weight, 'sampling': args.sampling},
              'minimum_samples': 2000, 'weight_mode': 'consistent', 'spatial_derivatives': 'consistent'}
    levels = [{'shrink': 2, 'smoothing_mm': 1}, {'shrink': 1, 'smoothing_mm': 0}]
    stages = [{'name': kind, 'transform': kind, 'initializer': 'identity', 'linear_handoff': 'compose',
               'levels': levels, 'metric': metric,
               'optimizer': {'type': 'rsgd', 'scales': 'physical_shift', 'iterations': args.linear_iterations}}
              for kind in ('rigid', 'similarity')]
    stages.append({'name': f'bspline_{args.grid_mm:g}mm', 'transform': 'bspline', 'initializer': 'approximate',
                   'grid': {'geometry': 'exact_spacing', 'spacing_mm': args.grid_mm, 'border_knots': 1},
                   'levels': levels, 'metric': metric, 'regularization': {'bending': args.bending},
                   'optimizer': {'type': 'lbfgsb', 'iterations': args.bspline_iterations,
                                 'evaluations': args.bspline_evaluations}})
    if args.fine_grid_mm is not None:
        fine = copy.deepcopy(stages[-1])
        fine.update(name=f'bspline_{args.fine_grid_mm:g}mm',
                    levels=[{'shrink': 1, 'smoothing_mm': 0}])
        # Absorb the whole accepted map, including a linear fallback if needed.
        fine['grid']['spacing_mm'] = args.fine_grid_mm
        fine['optimizer'].update(iterations=args.fine_iterations, evaluations=args.fine_evaluations)
        stages.append(fine)
    return {'schema': 'mplus.config', 'version': 1, 'backend': 'cpu', 'stages': stages,
            'registration': {'initialization': {'strategy': 'auto'},
                'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True,
                    'reject_optimizer_failures': True, 'preserve_roi_quality': True,
                    'continue_after_rejection': True, 'roi_quality_tolerance': 0.01,
                    'minimum_jacobian': 0.1, 'maximum_fold_fraction': 0,
                    'minimum_mapped_fraction': 0.5, 'tissues': {'1': {}, '2': {}}}}}


def job_config(template, folder, inputs, args):
    config = copy.deepcopy(template)
    if config.get('channels'):
        raise ValueError('A shared cohort template cannot contain subject-specific additional channels')
    if any(config.get('inputs', {}).get(k) for k in ('initial_transform', 'initial_landmarks')):
        raise ValueError('Remove subject-specific initial inputs from the shared template; use --initial-transform-pattern for per-hip transforms')
    config['inputs'] = {k: str(folder / 'work' / (k + '.nii.gz'))
                        for k in ('fixed', 'moving', 'fixed_labels', 'moving_labels')}
    if inputs.get('initial_transform'):
        config['inputs']['initial_transform'] = inputs['initial_transform']
    config['outputs'] = {k: str(folder / name) for k, name in {
        'image': 'registered_working.nii.gz', 'labels': 'registered_bones_working.nii.gz',
        'transform': 'transform.h5', 'jacobian': 'jacobian_working.nii.gz'}.items()}
    config.update(threads=args.threads, seed=args.seed)
    registration = config.setdefault('registration', {})
    registration.setdefault('initialization', {'strategy': 'auto'})
    # Every job needs its own history directory, including imported HTML configs.
    if args.history or registration.get('debug', {}).get('enabled'):
        debug = registration.setdefault('debug', {})
        debug.update(enabled=True, directory=str(folder / 'history'), snapshot_inputs=False)
        debug.setdefault('maximum_frames', 64)
        debug.setdefault('maximum_bytes', 134217728)
        debug.setdefault('every_iterations', 10)
    return config


def cached_source(args):
    """Read a finished parent batch once; never poll or modify its jobs."""
    parent = args.refine_cached.resolve()
    path = parent / 'manifest.json'
    if sha(path) != (parent / 'manifest.sha256').read_text().strip():
        raise ValueError('Cached parent manifest changed')
    manifest = json.loads(path.read_text())
    for name, expected in manifest['sha256'].items():
        if sha(name) != expected:
            raise ValueError('Cached parent frozen file changed: ' + name)
    status = json.loads((parent / 'status.json').read_text())
    return parent, manifest, status


def cached_job(parent, source_job, status, inputs, args):
    """Build one fine-only stage, retaining the parent objective and quality rules."""
    folder = parent / source_job['id']
    config = json.loads((folder / 'config.json').read_text())
    for key in ('fixed', 'fixed_labels', 'moving', 'atlas_labels'):
        if Path(source_job['inputs'][key]).resolve() != Path(inputs[key]).resolve():
            raise ValueError('Cached subject/side/input association differs: ' + source_job['id'])
    completed_path, summary_path = folder / 'completed.json', folder / 'summary.json'
    if status.get('state') != 'completed' or not completed_path.is_file() or not summary_path.is_file():
        raise ValueError('Cached parent job is not completed: ' + source_job['id'])
    completed = json.loads(completed_path.read_text())
    if sha(summary_path) != completed['artifacts'].get(str(summary_path)):
        raise ValueError('Cached summary fingerprint differs: ' + source_job['id'])
    summary = json.loads(summary_path.read_text())
    transform = folder / 'transform.h5'
    if sha(transform) != completed['artifacts'].get(str(transform)):
        raise ValueError('Cached transform fingerprint differs: ' + source_job['id'])
    coarse = next((s for s in reversed(config['stages']) if s['transform'] == 'bspline' and s.get('method', 'image') == 'image'), None)
    if coarse is None or not 0 < args.fine_grid_mm < coarse['grid']['spacing_mm']:
        raise ValueError('Fine grid must be smaller than the cached B-spline grid')
    reasons = []
    checkpoint = re.match(r'^stage_(\d+):', summary['returned_checkpoint'])
    index = int(checkpoint.group(1)) if checkpoint else -1
    returned_bspline = 0 <= index < len(config['stages']) and config['stages'][index]['transform'] == 'bspline'
    if not returned_bspline and not args.include_cached_fallbacks:
        reasons.append('Parent returned an earlier fallback, not a B-spline')
    dice = summary.get('guidance_dice', {})
    if not all(dice.get(str(k)) is not None and dice[str(k)] >= args.minimum_cached_dice for k in (1, 2)):
        reasons.append(f'Parent guidance Dice below {args.minimum_cached_dice:g}; review initialization/ROI correspondence')
    fine = copy.deepcopy(coarse)
    fine.update(name=f'bspline_{args.fine_grid_mm:g}mm', initializer='approximate',
                levels=[{'shrink': 1, 'smoothing_mm': 0}])
    fine['grid']['spacing_mm'] = args.fine_grid_mm
    fine['optimizer']['iterations'] = args.fine_iterations
    if fine['optimizer'].get('type', 'lbfgsb') == 'lbfgsb':
        fine['optimizer']['evaluations'] = args.fine_evaluations
    template = copy.deepcopy(config)
    template.pop('inputs', None)
    template['stages'] = [fine]
    if not returned_bspline and args.include_cached_fallbacks and getattr(args, 'retry_sampling', []):
        profiles = sampling_attempts(coarse, args.retry_sampling)
        if len(profiles) > 1:
            recovery_coarse = profiles[1][0]
            recovery_coarse.update(name='recovery_' + coarse.get('name', 'bspline'), initializer='approximate')
            template['stages'].insert(0, recovery_coarse)
    inputs['initial_transform'] = str(transform)
    return template, {'root': str(parent), 'job': source_job['id'],
            'completion': str(completed_path), 'completion_sha256': sha(completed_path),
            'inputs_sha256': completed['inputs_sha256'], 'artifacts': completed['artifacts'],
            'guidance_dice': dice, 'returned_checkpoint': summary['returned_checkpoint'],
            'jacobian': summary.get('jacobian'), 'overlay': str(folder / 'overlays.png')}, '; '.join(reasons)


def prepare(args):
    import SimpleITK as sitk
    import numpy as np
    import matplotlib
    folders = discover(args.data_root.resolve(), args.subjects, args.group)
    if not folders:
        raise ValueError('No matching patient/control folders')
    if len(set(args.sides)) != len(args.sides):
        raise ValueError('Duplicate sides')
    cached = cached_source(args) if args.refine_cached else None
    if cached and (args.config or args.initial_transform_pattern):
        raise ValueError('--refine-cached inherits parent configurations; do not combine with --config/--initial-transform-pattern')
    if cached:
        args.spacing_mm = cached[1]['settings']['spacing_mm']
    binary = cached[0] / 'bin/mplus' if cached else args.mplus.resolve()
    if not binary.is_file():
        raise ValueError('Mplus executable is missing; supply --mplus /path/to/mplus')
    template = json.loads(args.config.read_text()) if args.config else default_template(args)
    if args.config and args.fine_grid_mm is not None:
        raise ValueError('With --config, add the fine stage in that JSON; --fine-grid-mm applies to built-in stages')
    if not isinstance(template, dict) or not template.get('stages'):
        raise ValueError('Configuration must contain a nonempty stages array')
    out = args.out.resolve()
    # Check all discovery failures before creating a batch; no image processing here.
    records = []
    cached_templates = {}
    cached_jobs = {j['id']: j for j in cached[1]['jobs']} if cached else {}
    for subject in folders:
        for side in args.sides:
            inputs = {'fixed': str(subject / args.image_relative),
                      'fixed_labels': str(subject / args.roi_relative),
                      'moving': str(args.template_image.resolve()),
                      'atlas_labels': str(Path(args.template_label_pattern.format(side=side)).resolve())}
            if args.initial_transform_pattern:
                inputs['initial_transform'] = str(Path(args.initial_transform_pattern.format(subject=subject.name, side=side)).resolve())
            parent_info, review_reason = None, ''
            job_id = subject.name + '_' + side
            if cached:
                if job_id not in cached_jobs:
                    raise ValueError('Subject/side is absent from the cached batch: ' + job_id)
                stage_template, parent_info, review_reason = cached_job(cached[0], cached_jobs[job_id],
                    cached[2]['jobs'].get(job_id, {}), inputs, args)
                cached_templates[job_id] = stage_template
            missing = [k for k, p in inputs.items() if not Path(p).is_file()]
            reasons = [reason for reason in (review_reason, 'Missing: ' + ', '.join(missing) if missing else '') if reason]
            records.append({'id': job_id, 'subject': subject.name, 'side': side,
                            'group': 'control' if subject.name.startswith('C-') else 'patient',
                            'inputs': inputs, 'blocked': '; '.join(reasons), 'cached_parent': parent_info,
                            'input_stats': {p: [Path(p).stat().st_size, Path(p).stat().st_mtime_ns]
                                            for p in inputs.values() if Path(p).is_file()}})
    out.mkdir(parents=True, exist_ok=False)
    (out / 'bin').mkdir()
    shutil.copy2(binary, out / 'bin/mplus')
    shutil.copy2(__file__, out / 'run.py')
    save(out / 'registration_template.json', template)
    fingerprints = {str(p): sha(p) for p in (out / 'bin/mplus', out / 'run.py', out / 'registration_template.json')}
    for record in records:
        folder = out / record['id']
        folder.mkdir()
        path = folder / 'config.json'
        config = job_config(cached_templates.get(record['id'], template), folder, record['inputs'], args)
        validate_sampling_recovery(config, args.retry_sampling)
        save(path, config)
        fingerprints[str(path)] = sha(path)
        if record['cached_parent']:
            name = record['cached_parent']['completion']
            fingerprints[name] = record['cached_parent']['completion_sha256']
    if cached:
        save(out / 'registration_template.json', {'mode': 'cached B-spline continuation',
            'note': 'Each job inherits its own parent metric, regularization and safeguard settings; see its config.json'})
        fingerprints[str(out / 'registration_template.json')] = sha(out / 'registration_template.json')
        for name in ('manifest.json', 'manifest.sha256'):
            fingerprints[str(cached[0] / name)] = sha(cached[0] / name)
    version = subprocess.run([str(out / 'bin/mplus'), '--version'], capture_output=True, text=True, timeout=10)
    manifest = {'schema': 'mplus.atlas_cohort.v1', 'jobs': records, 'sha256': fingerprints,
                'mode': ('cached_bspline_recovery' if args.retry_sampling else 'cached_fine_only') if cached else 'full_pipeline',
                'cached_parent': str(cached[0]) if cached else None,
                'cached_eligibility': {'minimum_guidance_dice': args.minimum_cached_dice,
                    'include_earlier_fallbacks': args.include_cached_fallbacks} if cached else None,
                'settings': {'spacing_mm': args.spacing_mm, 'timeout_seconds': args.timeout_seconds,
                             'retry_sampling': args.retry_sampling,
                             'native_outputs': not args.no_native_outputs},
                'environment': {'hostname': socket.gethostname(), 'platform': platform.platform(),
                    'python': sys.version, 'python_executable': sys.executable,
                    'simpleitk': sitk.Version_VersionString(), 'numpy': np.__version__,
                    'matplotlib': matplotlib.__version__,
                    'mplus_source': str(binary), 'mplus_version': version.stdout.strip()},
                'label_contract': {'patient': {'1': 'acetabulum', '2': 'femur'},
                    'atlas_original': {'1': 'acetabular cartilage', '2': 'femur', '3': 'femoral cartilage', '4': 'acetabulum'},
                    'atlas_bone_guidance': {'4': 1, '2': 2}},
                'input_integrity': 'Size/mtime captured here; full hashes frozen and checked per job before any image processing'}
    save(out / 'manifest.json', manifest)
    (out / 'manifest.sha256').write_text(sha(out / 'manifest.json') + '\n')
    with (out / 'inventory.csv').open('w') as stream:
        writer = csv.writer(stream)
        writer.writerow(['job', 'subject', 'group', 'side', 'fixed', 'atlas', 'blocked'])
        writer.writerows([j['id'], j['subject'], j['group'], j['side'], j['inputs']['fixed'], j['inputs']['moving'], j['blocked']] for j in records)
    # Resolution validates schema without reading patient images or optimizing.
    check = subprocess.run([str(out / 'bin/mplus'), 'register', '-c', str(out / records[0]['id'] / 'config.json'), '--dry-run'],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=30)
    (out / 'config_check.log').write_text(check.stdout + check.stderr)
    if check.returncode:
        raise RuntimeError('Template config rejected; inspect ' + str(out / 'config_check.log'))
    batch_index(out, manifest, {'jobs': {}})
    print(f'Prepared {len(folders)} subjects, {len(records)} hip jobs; {sum(bool(j["blocked"]) for j in records)} blocked.')
    print('No registration launched. Inventory: ' + str(out / 'inventory.csv'))
    print('Run one subject first:\n' + sys.executable + ' ' + str(out / 'run.py') + ' --execute --subjects ' + folders[0].name)
    print('Run/resume the prepared batch:\n' + sys.executable + ' ' + str(out / 'run.py') + ' --execute')


def crop_side(image, side):
    import SimpleITK as sitk
    image = sitk.DICOMOrient(image, 'LPS')
    size = list(image.GetSize())
    index = [0, 0, 0]
    split = size[0] // 2
    if side == 'L':
        index[0] = split
        size[0] -= split
    else:
        size[0] = split
    return sitk.RegionOfInterest(image, size, index)


def resample_working(image, spacing_mm, labels=False):
    import SimpleITK as sitk
    import numpy as np
    old = image.GetSpacing()
    new = [max(x, spacing_mm) for x in old]
    size = [max(1, int((n - 1) * a / b) + 1) for n, a, b in zip(image.GetSize(), old, new)]
    center = np.array(image.TransformContinuousIndexToPhysicalPoint(tuple((n - 1) / 2 for n in image.GetSize())))
    direction = np.array(image.GetDirection()).reshape(3, 3)
    origin = center - direction @ (np.array(new) * (np.array(size) - 1) / 2)
    source = image
    if not labels:
        # Anti-alias downsampling; never smooth labels or upsample an input axis.
        variance = [max(0., (b*b-a*a)/4) for a, b in zip(old, new)]
        source = sitk.DiscreteGaussian(sitk.Cast(image, sitk.sitkFloat32), variance, useImageSpacing=True)
    return sitk.Resample(source, size, sitk.Transform(3, sitk.sitkIdentity),
                         sitk.sitkNearestNeighbor if labels else sitk.sitkLinear,
                         origin.tolist(), new, image.GetDirection(), 0,
                         sitk.sitkInt16 if labels else sitk.sitkFloat32)


def bone_guidance(atlas):
    import SimpleITK as sitk
    return sitk.Cast(atlas == 4, sitk.sitkInt16) + 2 * sitk.Cast(atlas == 2, sitk.sitkInt16)


def inspect_labels(labels, expected):
    import SimpleITK as sitk
    stats = sitk.LabelShapeStatisticsImageFilter()
    stats.Execute(labels)
    actual = set(stats.GetLabels())
    if actual != set(expected):
        raise ValueError(f'Label IDs {sorted(actual)} differ from expected {sorted(expected)}; review the input and side crop')


def make_report(folder, fixed, warped, fixed_labels, warped_labels, summary):
    import numpy as np
    import SimpleITK as sitk
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    def window(image):
        a = sitk.GetArrayFromImage(image)
        values = a[np.isfinite(a) & (a != 0)]
        if not len(values):
            raise ValueError('Empty/nonfinite image in final display')
        low, high = map(float, np.percentile(values, [1, 99]))
        return np.clip((a-low)/max(high-low, 1e-12), 0, 1), [low, high]
    a, fw = window(fixed)
    b, mw = window(warped)
    f, w = map(sitk.GetArrayFromImage, (fixed_labels, warped_labels))
    fig, axes = plt.subplots(3, 4, figsize=(12, 10))
    for row, axis in enumerate((2, 1, 0)):
        index = a.shape[axis] // 2
        x, y, fl, wl = [np.take(v, index, axis=axis) for v in (a, b, f, w)]
        iy, ix = np.indices(x.shape)
        checker = np.where((ix//6 + iy//6) % 2, x, y)
        for col, v in enumerate((x, y, checker, y)):
            ax = axes[row, col]
            remaining = [d for d in range(3) if d != axis]
            voxel_spacing = fixed.GetSpacing()[::-1]
            ax.imshow(v, cmap='gray', origin='lower', vmin=0, vmax=1,
                      aspect=voxel_spacing[remaining[0]] / voxel_spacing[remaining[1]])
            ax.set_xticks([])
            ax.set_yticks([])
            if row == 0:
                ax.set_title(('Fixed', 'Registered atlas', 'Checkerboard', 'Bone ROI contours')[col])
            if col == 0:
                ax.set_ylabel(f'Image axis {2-axis}, slice {index}')
            if col == 3:
                for k, color in ((1, 'cyan'), (2, 'yellow')):
                    if np.any(fl == k): ax.contour(fl == k, [.5], colors=[color], linewidths=.8)
                for k, color in ((1, '#ff8020'), (2, '#40ff60')):
                    if np.any(wl == k): ax.contour(wl == k, [.5], colors=[color], linewidths=.8, linestyles='dashed')
    fig.suptitle(folder.name + ': returned map; independent image display windows')
    fig.tight_layout()
    fig.savefig(folder / 'overlays.png', dpi=120)
    plt.close(fig)
    summary['display_windows'] = {'fixed': fw, 'registered': mw, 'scope': 'independent nonzero 1st-99th percentiles; display only'}
    text = html.escape(json.dumps(summary, indent=2))
    baseline = summary.get('cached_baseline')
    comparison = ''
    if baseline:
        comparison = '<h2>Cached baseline → returned map</h2><table><tr><th>Label</th><th>Before</th><th>After</th><th>Change</th></tr>'
        for key, value in summary['guidance_dice'].items():
            before, delta = baseline['guidance_dice'].get(key), summary['guidance_dice_change'].get(key)
            comparison += '<tr>' + ''.join('<td>' + html.escape(str(x)) + '</td>' for x in (key, before, value, delta)) + '</tr>'
        comparison += '</table><details><summary>Cached baseline image/ROI panels</summary><img src="baseline_overlays.png" alt="Cached baseline overlays"></details>'
    if summary.get('sampling_recovery'):
        recovery = summary['sampling_recovery']
        comparison += '<h2>Sampling recovery attempts</h2><p>Each retry restarts its stage from the accepted map. Quality thresholds remain unchanged.</p><table><tr><th>Stage</th><th>Attempt</th><th>Sampling changes</th><th>Result</th></tr>'
        for attempt in recovery['attempts']:
            comparison += '<tr>' + ''.join('<td>' + html.escape(str(x)) + '</td>' for x in
                (attempt['stage'], attempt['attempt'], attempt['sampling_changes'] or 'configured baseline', attempt['state'])) + '</tr>'
        comparison += '</table><p><a href="attempts/index.json">Complete attempt audit and native quality reports</a></p>'
    (folder / 'report.html').write_text('<!doctype html><meta charset="utf-8"><title>' + html.escape(folder.name) +
        '</title><style>body{font:16px system-ui;max-width:1200px;margin:32px auto;padding:20px}img{max-width:100%}pre{white-space:pre-wrap}</style><h1>' +
        html.escape(folder.name) + '</h1><p>Fixed ROIs: cyan/yellow solid; registered ROIs: orange/green dashed. Central image-index slices; independent display windows.</p>' +
        '<p>Processing completion is not accuracy acceptance. Guidance labels participate in fitting; inspect returned checkpoints, fallback and coverage.</p>' + comparison + '<img src="overlays.png" alt="Image and bone ROI comparison"><pre>' + text + '</pre>')


def worker(root, job_id):
    import SimpleITK as sitk
    import numpy as np
    manifest = json.loads((root / 'manifest.json').read_text())
    job = next(j for j in manifest['jobs'] if j['id'] == job_id)
    folder = root / job_id
    inputs = job['inputs']
    fingerprints = {p: sha(p) for p in inputs.values()}
    parent = job.get('cached_parent')
    if parent:
        for name, expected in parent['inputs_sha256'].items():
            actual = fingerprints[name] if name in fingerprints else sha(name)
            if actual != expected:
                raise ValueError('Cached parent input changed: ' + name)
        for name, expected in parent['artifacts'].items():
            if sha(name) != expected:
                raise ValueError('Cached parent artifact changed: ' + name)
    save(folder / 'inputs_sha256.json', fingerprints)
    work = folder / 'work'
    work.mkdir(exist_ok=False)
    fixed_native = crop_side(sitk.ReadImage(inputs['fixed'], sitk.sitkFloat32), job['side'])
    moving_native = crop_side(sitk.ReadImage(inputs['moving'], sitk.sitkFloat32), job['side'])
    identity = sitk.Transform(3, sitk.sitkIdentity)
    def labels_on(path, reference):
        return sitk.Resample(sitk.ReadImage(path), reference, identity, sitk.sitkNearestNeighbor, 0, sitk.sitkInt16)
    fixed_labels_native = labels_on(inputs['fixed_labels'], fixed_native)
    atlas_labels_native = labels_on(inputs['atlas_labels'], moving_native)
    inspect_labels(fixed_labels_native, (1, 2))
    inspect_labels(atlas_labels_native, (1, 2, 3, 4))
    fixed = resample_working(fixed_native, manifest['settings']['spacing_mm'])
    moving = resample_working(moving_native, manifest['settings']['spacing_mm'])
    fixed_labels = labels_on(inputs['fixed_labels'], fixed)
    atlas_labels = labels_on(inputs['atlas_labels'], moving)
    moving_labels = bone_guidance(atlas_labels)
    inspect_labels(fixed_labels, (1, 2))
    inspect_labels(moving_labels, (1, 2))
    for name, image in {'fixed': fixed, 'moving': moving, 'fixed_labels': fixed_labels, 'moving_labels': moving_labels}.items():
        sitk.WriteImage(image, str(work / (name + '.nii.gz')))
    config_path = folder / 'config.json'
    binary = root / 'bin/mplus'
    with (folder / 'registration.log').open('w') as log:
        subprocess.run([str(binary), 'register', '-c', str(config_path), '--dry-run', '--save-config', str(folder / 'resolved_config.json')],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    start = time.monotonic()
    retry_report = None
    retry_sampling = manifest['settings'].get('retry_sampling', [])
    if retry_sampling:
        resolved = json.loads((folder / 'resolved_config.json').read_text())
        retry_report = run_sampling_recovery(binary, resolved, folder, retry_sampling)
    else:
        command = [str(binary), 'register', '-c', str(folder / 'resolved_config.json')]
        if Path('/usr/bin/time').is_file(): command = ['/usr/bin/time', '-v', *command]
        with (folder / 'registration.log').open('a') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    seconds = time.monotonic() - start
    transform = sitk.ReadTransform(str(folder / 'transform.h5'))
    warped = sitk.ReadImage(str(folder / 'registered_working.nii.gz'))
    warped_labels = sitk.ReadImage(str(folder / 'registered_bones_working.nii.gz'))
    all_labels = sitk.Resample(atlas_labels_native, fixed, transform, sitk.sitkNearestNeighbor, 0, sitk.sitkInt16)
    sitk.WriteImage(all_labels, str(folder / 'atlas_labels_working.nii.gz'))
    if manifest['settings']['native_outputs']:
        sitk.WriteImage(sitk.Resample(moving_native, fixed_native, transform, sitk.sitkLinear, 0), str(folder / 'registered_native.nii.gz'))
        sitk.WriteImage(sitk.Resample(atlas_labels_native, fixed_native, transform, sitk.sitkNearestNeighbor, 0), str(folder / 'atlas_labels_native.nii.gz'))
    a, b = map(sitk.GetArrayFromImage, (fixed_labels, warped_labels))
    lines = (folder / 'registration.log').read_text().splitlines()
    quality = [json.loads(line.split('deformation_quality:', 1)[1]) for line in lines if line.lstrip().startswith('deformation_quality:')]
    accepted = [q for q in quality if q.get('accepted')]
    j = sitk.GetArrayFromImage(sitk.ReadImage(str(folder / 'jacobian_working.nii.gz')))
    finite = np.isfinite(j)
    summary = {'job': job_id, 'subject': job['subject'], 'side': job['side'], 'group': job['group'],
        'registration_and_output_seconds': seconds, 'working_spacing_mm': list(fixed.GetSpacing()),
        'guidance_dice': {str(k): float(2*((a==k)&(b==k)).sum()/((a==k).sum()+(b==k).sum()))
                          if (a==k).sum()+(b==k).sum() else None for k in (1, 2)},
        'returned_checkpoint': accepted[-1]['checkpoint'] if accepted else 'not reported',
        'optimizer_iteration_cap_observed': any('Too many iterations' in line or 'Maximum number of iterations' in line for line in lines),
        'quality_attempts': quality, 'fallbacks': [line for line in lines if line.startswith('Mplus fallback:')],
        'jacobian': {'minimum': float(j[finite].min()) if finite.any() else None,
                     'finite_fraction': float(finite.mean()), 'nonpositive_fraction': float((finite & (j<=0)).mean())},
        'transform_convention': 'fixed/patient physical point -> moving/atlas physical point, mm',
        'native_outputs_grid': 'LPS-oriented native patient half-volume' if manifest['settings']['native_outputs'] else None,
        'quality_gate': 'Review required; label-guided fit, sampled topology, no automatic accuracy acceptance'}
    if retry_report:
        summary['sampling_recovery'] = retry_report
        summary['returned_checkpoint'] = retry_report['returned_checkpoint']
    if parent:
        summary['cached_baseline'] = {'batch': parent['root'], 'job': parent['job'],
            'guidance_dice': parent['guidance_dice'], 'returned_checkpoint': parent['returned_checkpoint'],
            'jacobian': parent['jacobian']}
        summary['guidance_dice_change'] = {k: summary['guidance_dice'][k] - value
            if summary['guidance_dice'][k] is not None and value is not None else None
            for k, value in parent['guidance_dice'].items()}
        shutil.copy2(parent['overlay'], folder / 'baseline_overlays.png')
    make_report(folder, fixed, warped, fixed_labels, warped_labels, summary)
    if any(sha(p) != h for p, h in fingerprints.items()):
        raise ValueError('An input changed during this job')
    save(folder / 'summary.json', summary)
    artifacts = [folder / n for n in ('transform.h5', 'registered_working.nii.gz', 'registered_bones_working.nii.gz',
                 'jacobian_working.nii.gz', 'atlas_labels_working.nii.gz', 'overlays.png', 'report.html', 'summary.json')]
    if manifest['settings']['native_outputs']:
        artifacts += [folder / 'registered_native.nii.gz', folder / 'atlas_labels_native.nii.gz']
    if parent:
        artifacts.append(folder / 'baseline_overlays.png')
    if retry_report:
        artifacts.extend(p for p in (folder / 'attempts').rglob('*') if p.is_file())
    save(folder / 'completed.json', {'inputs_sha256': fingerprints, 'artifacts': {str(p): sha(p) for p in artifacts}})


def batch_index(root, manifest, state):
    rows = []
    for job in manifest['jobs']:
        current = state['jobs'].get(job['id'], {'state': 'blocked' if job['blocked'] else 'pending'})
        summary_path = root / job['id'] / 'summary.json'
        summary = json.loads(summary_path.read_text()) if current['state'] == 'completed' and summary_path.is_file() else {}
        rows.append({'job': job['id'], 'group': job['group'], 'state': current['state'],
                     'reason': current.get('reason', job['blocked']), 'dice': summary.get('guidance_dice'),
                     'baseline_dice': (job.get('cached_parent') or {}).get('guidance_dice'),
                     'dice_change': summary.get('guidance_dice_change'),
                     'returned_checkpoint': summary.get('returned_checkpoint')})
    save(root / 'summary.json', {'jobs': rows, 'quality_gate': 'Owner review required; processing completion is not accuracy acceptance'})
    body = ''.join('<tr><td><a href="' + html.escape(row['job']) + '/report.html">' + html.escape(row['job']) +
                   '</a></td><td>' + html.escape(row['state']) + '</td><td>' + html.escape(str(row['baseline_dice'] or '')) + '</td><td>' + html.escape(str(row['dice'] or row['reason'])) + '</td><td>' + html.escape(str(row['dice_change'] or '')) + '</td></tr>' for row in rows)
    (root / 'report.html').write_text('<!doctype html><meta charset="utf-8"><title>Atlas cohort</title><style>body{font:16px system-ui;margin:30px}td,th{padding:7px;border:1px solid #ccc}table{border-collapse:collapse}input{padding:8px;margin-bottom:15px}</style><h1>Atlas to patients and controls</h1><p>Each link opens its image/ROI report when completed. Guidance labels are not held-out truth.</p><input id="search" aria-label="Filter hip jobs" placeholder="Search subject, state, Dice or reason"><table><thead><tr><th>Hip job</th><th>Processing</th><th>Cached Dice</th><th>Returned Dice / reason</th><th>Change</th></tr></thead><tbody>' + body + '</tbody></table><script>document.querySelector("#search").addEventListener("input",e=>{for(const r of document.querySelectorAll("tbody tr"))r.hidden=!r.textContent.toLowerCase().includes(e.target.value.toLowerCase())})</script>')


def execute(args):
    import fcntl
    root = Path(__file__).resolve().parent
    lock = (root / '.lock').open('w')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    if sha(root / 'manifest.json') != (root / 'manifest.sha256').read_text().strip():
        raise ValueError('Prepared manifest changed; prepare a new batch')
    manifest = json.loads((root / 'manifest.json').read_text())
    for p, expected in manifest['sha256'].items():
        if sha(p) != expected: raise ValueError('Frozen file changed: ' + p)
    state_path = root / 'status.json'
    state = json.loads(state_path.read_text()) if state_path.is_file() else {'jobs': {}}
    known = {j['subject'] for j in manifest['jobs']}
    if set(args.subjects or []) - known: raise ValueError('Unknown --subjects selection')
    for job in manifest['jobs']:
        if args.subjects and job['subject'] not in args.subjects: continue
        if job['side'] not in args.sides: continue
        if args.group != 'all' and (args.group == 'controls') != (job['group'] == 'control'): continue
        folder = root / job['id']
        old = state['jobs'].get(job['id'])
        if old and old['state'] == 'completed':
            completed = json.loads((folder / 'completed.json').read_text())
            if any(sha(p) != h for section in ('inputs_sha256', 'artifacts') for p,h in completed[section].items()):
                raise ValueError('Completed provenance changed: ' + job['id'])
            print('Reusing ' + job['id'], flush=True)
            continue
        if old or job['blocked']:
            print('Preserving/skipping ' + job['id'] + ': ' + (job['blocked'] or old['state']), flush=True)
            continue
        changed = [p for p, stamp in job['input_stats'].items() if not Path(p).is_file()
                   or [Path(p).stat().st_size, Path(p).stat().st_mtime_ns] != stamp]
        if changed:
            state['jobs'][job['id']] = {'state': 'blocked', 'reason': 'Input stat differs from prepared inventory: ' + ', '.join(changed)}
            save(state_path, state)
            continue
        state.update(state='running', current_job=job['id'])
        state['jobs'][job['id']] = {'state': 'running'}
        save(state_path, state)
        print('Running ' + job['id'] + ' (log: ' + str(folder / 'worker.log') + ')', flush=True)
        config = json.loads((folder / 'config.json').read_text())
        env = dict(os.environ, OMP_NUM_THREADS=str(config['threads']), ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=str(config['threads']))
        start = time.monotonic()
        with (folder / 'worker.log').open('w') as log:
            proc = subprocess.Popen([sys.executable, str(root / 'run.py'), '--worker', job['id']],
                stdout=log, stderr=subprocess.STDOUT, env=env, start_new_session=True)
            try:
                code = proc.wait(timeout=manifest['settings']['timeout_seconds'])
            except (subprocess.TimeoutExpired, KeyboardInterrupt) as error:
                os.killpg(proc.pid, signal.SIGTERM)
                try: proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL)
                    proc.wait()
                code = 130 if isinstance(error, KeyboardInterrupt) else 124
        state['jobs'][job['id']] = {'state': 'completed' if code == 0 and (folder / 'completed.json').is_file() else 'failed',
                                    'exit_code': code, 'seconds': time.monotonic()-start}
        state.update(state='idle', current_job=None)
        save(state_path, state)
        batch_index(root, manifest, state)
        if code == 130: break
    batch_index(root, manifest, state)
    state.update(state='review_required', current_job=None)
    save(state_path, state)
    print('Review ' + str(root / 'report.html'), flush=True)
    return int(any(v['state'] != 'completed' for v in state['jobs'].values()) or any(j['blocked'] for j in manifest['jobs']))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--execute', action='store_true', help='Execute/resume a prepared frozen run.py')
    p.add_argument('--worker', help=argparse.SUPPRESS)
    p.add_argument('--out', type=Path, default=Path('runs/atlas_cohort_2mm'))
    p.add_argument('--data-root', type=Path, default=Path('/data/MYDATA/fulldixon-images'))
    p.add_argument('--subjects', nargs='+', help='Exact subject IDs, e.g. C-1 P08-1; default all selected groups')
    p.add_argument('--group', choices=('all', 'patients', 'controls'), default='all')
    p.add_argument('--sides', nargs='+', choices=('L', 'R'), default=['L', 'R'])
    p.add_argument('--image-relative', default='data/wo.nii')
    p.add_argument('--roi-relative', default='data/roi.nii.gz')
    p.add_argument('--template-image', type=Path, default=Path('/data/MYDATA/CARTILAGE_HIP/images/wo.nii'))
    p.add_argument('--template-label-pattern', default='/data/MYDATA/CARTILAGE_HIP/images/segmentations/parts/combined{side}.nii.gz')
    p.add_argument('--initial-transform-pattern', help='Optional coarse transforms, e.g. /results/{subject}/out{side}.tfm; missing files block jobs')
    p.add_argument('--mplus', type=Path, default=DEFAULT_BINARY)
    p.add_argument('--config', type=Path, help='Expert JSON from HTML; inputs/outputs/threads/seed are assigned per job; shared additional channels are rejected')
    p.add_argument('--spacing-mm', type=float, default=2, help='Working spacing floor in mm; never upsamples an input axis')
    p.add_argument('--grid-mm', type=float, default=30)
    p.add_argument('--fine-grid-mm', type=float, help='Append a finer B-spline, e.g. 15 mm after 30 mm; disabled by default')
    p.add_argument('--fine-iterations', type=int, default=20)
    p.add_argument('--fine-evaluations', type=int, default=60)
    p.add_argument('--refine-cached', type=Path, help='Fine-only continuation of a completed cohort; inherit its spacing/objective/guards and use its saved maps')
    p.add_argument('--minimum-cached-dice', type=float, default=.1, help='Cached-run eligibility screen per guidance label, not a new optimization acceptance threshold')
    p.add_argument('--include-cached-fallbacks', action='store_true', help='Allow fine attempts from earlier accepted linear/initializer maps after review')
    p.add_argument('--retry-sampling', type=float, nargs='+', default=[],
                   help='Up to three increasing retry fractions after B-spline quality rejection, e.g. .25 .5 1; defaults off')
    p.add_argument('--sampling', type=float, default=.1)
    p.add_argument('--label-weight', type=float, default=.2)
    p.add_argument('--bending', type=float, default=500)
    p.add_argument('--linear-iterations', type=int, default=20)
    p.add_argument('--bspline-iterations', type=int, default=15)
    p.add_argument('--bspline-evaluations', type=int, default=45)
    p.add_argument('--threads', type=int, default=4)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--timeout-seconds', type=int, default=900, help='Whole hip worker cap, including preparation, registration, native outputs and report')
    p.add_argument('--history', action='store_true', help='Record bounded native checkpoints in addition to final QC reports')
    p.add_argument('--no-native-outputs', action='store_true', help='Save working-grid outputs only')
    args = p.parse_args()
    if args.execute or args.worker:
        if Path(__file__).name != 'run.py': p.error('Prepare first, then use the generated frozen run.py')
        if args.worker:
            worker(ROOT, args.worker)
            return 0
        return execute(args)
    import math
    if len(args.retry_sampling) > 3 or any(not math.isfinite(x) or not 0 < x <= 1 for x in args.retry_sampling) or any(a >= b for a,b in zip(args.retry_sampling, args.retry_sampling[1:])):
        p.error('--retry-sampling needs at most three strictly increasing fractions in (0,1]')
    if args.refine_cached and args.fine_grid_mm is None:
        args.fine_grid_mm = 15
    if not math.isfinite(args.minimum_cached_dice) or not 0 <= args.minimum_cached_dice <= 1:
        p.error('--minimum-cached-dice must be in [0,1]')
    if not all(math.isfinite(v) for v in (args.spacing_mm, args.grid_mm, args.sampling, args.label_weight, args.bending)):
        p.error('Numeric settings must be finite')
    if min(args.spacing_mm, args.grid_mm, args.threads, args.timeout_seconds, args.linear_iterations, args.bspline_iterations, args.bspline_evaluations) <= 0 or not 0 < args.sampling <= 1 or min(args.label_weight, args.bending, args.seed) < 0:
        p.error('Require positive spacing, counts and budgets; sampling (0,1]; nonnegative weights/seed')
    if args.fine_grid_mm is not None and (not math.isfinite(args.fine_grid_mm) or args.fine_grid_mm <= 0 or (not args.refine_cached and args.fine_grid_mm >= args.grid_mm) or min(args.fine_iterations, args.fine_evaluations) <= 0):
        p.error('--fine-grid-mm must be positive and smaller than --grid-mm, with positive fine budgets')
    prepare(args)
    return 0


if __name__ == '__main__':
    sys.exit(main())
