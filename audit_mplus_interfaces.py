#!/usr/bin/env python3
"""Compare native, Python and HTML configuration interfaces without registration.

Run with the Python environment/package intended for release. This checks API
compatibility and captured defaults; it does not establish registration accuracy,
performance, installed-wheel acceptance or release approval.
"""
import argparse
import hashlib
import importlib
import json
import platform
from pathlib import Path
import subprocess
import sys
import tempfile

from refresh_mplus_configurator_defaults import ROOT, catalog, optimizer_names, collect_templates, differences, read_templates


def digest(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1048576), b''):
            value.update(chunk)
    return value.hexdigest()


def cases(capabilities):
    for transform in capabilities['transforms']:
        yield transform, {'stages': [{'transform': transform}]}, True
    for transform, names in {'rigid': optimizer_names(capabilities, 'linear'),
                             'bspline': optimizer_names(capabilities, 'nonrigid')}.items():
        for optimizer in names:
            yield transform+'_'+optimizer, {'stages': [{'transform': transform,
                'optimizer': {'type': optimizer}}]}, True
    for name in [m['name'] for m in capabilities['metrics'] if not m['physical_term'] and m['name'] != 'dice']:
        metric = {'mi': {'weight': 0}}
        metric[name] = {'weight': 1}
        configuration = {'stages': [{'transform': 'rigid', 'metric': metric}]}
        if name == 'label':
            configuration['inputs'] = {'fixed_labels': 'fixed_roi.nii.gz', 'moving_labels': 'moving_roi.nii.gz'}
        yield 'legacy_'+name, configuration, True
    for name in [m['name'] for m in capabilities['metrics'] if m['physical_term']]:
        term = {'weight': 1}
        if name == 'landmark':
            term.update(fixed_points_mm=[[0, 0, 0]], moving_points_mm=[[0, 0, 0]])
        yield name, {'stages': [{'transform': 'rigid', 'metric': {'mi': {'weight': 0}, name: term}}]}, True
    yield 'roi_dice', {'inputs': {'fixed_labels': 'fixed_roi.nii.gz', 'moving_labels': 'moving_roi.nii.gz'},
        'stages': [{'transform': 'rigid', 'metric': {'mi': {'weight': 0}, 'dice': {'weight': 1}}}]}, True
    yield 'bidirectional', {'preset': 'similarity+bspline', 'registration': {'bidirectional': True}}, True
    yield 'paired_checkpoints', {'preset': 'similarity+bspline', 'registration': {'bidirectional': True,
        'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True, 'checkpoint_scope': 'stage_pairs'}}}, True
    yield 'paired_checkpoints_require_direction', {'preset': 'bspline', 'registration': {
        'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True, 'checkpoint_scope': 'stage_pairs'}}}, False
    yield 'joint_checkpoints_not_stage_pairs', {'preset': 'bspline', 'registration': {'symmetric': True,
        'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True, 'checkpoint_scope': 'stage_pairs'}}}, False
    yield 'motion_stopping', {'stages': [{'transform': 'bspline',
        'convergence': {'enabled': True, 'early_stop': True}}]}, True
    yield 'invalid_backward_stopping', {'stages': [{'transform': 'rigid'}], 'backward_stages': [
        {'transform': 'rigid', 'optimizer': {'type': 'lbfgs'}, 'convergence': {'enabled': True, 'early_stop': True}}]}, False
    yield 'symmetric_svf', {'preset': 'svf', 'registration': {'symmetric': True,
        'inverse_consistency_fixed_weight': .1, 'inverse_consistency_moving_weight': .03}}, True
    guarded={'deformation_quality':{'enabled':True,'reject':True,'rollback':True},'budget':{'enabled':True,'maximum_attempts':4}}
    yield 'bounded_recovery_and_stage_quality', {'registration':guarded,'stages':[{'transform':'bspline',
        'quality':{'minimum_jacobian':.1},'recovery':{'retries':[{'sampling':.5,'optimizer':'rsgd'}]},
        'convergence':{'enabled':True,'early_stop':True,'rules':['objective','gradient'],'combine':'all','action':'advance_stage'}}]}, True
    anatomical={'registration':dict(guarded,initialization={'strategy':'auto','roi_surface_seed':True}),
        'inputs':{'fixed_labels':'fixed_roi.nii.gz','moving_labels':'moving_roi.nii.gz'},'preset':'similarity+bspline'}
    yield 'anatomical_seed', anatomical, True
    yield 'unsupported_paired_surface_seed', dict(anatomical,registration=dict(anatomical['registration'],bidirectional=True)), False
    yield 'secondary_channel', {'stages': [{'transform': 'rigid'}], 'channels': [
        {'name': 'secondary', 'fixed': 'fixed_secondary.nii.gz', 'moving': 'moving_secondary.nii.gz',
         'metric': {'mi': {'weight': 0}, 'huber': {'weight': 1}}}]}, True
    yield 'ants_invalid_lbfgs', {'stages': [{'transform': 'rigid', 'metric': {
        'mi': {'weight': 0}, 'ants_nc': {'weight': 1}}, 'optimizer': {'type': 'lbfgs'}}]}, False
    yield 'inconsistent_weights', {'stages': [{'transform': 'rigid', 'metric': {
        'weight_mode': 'consistent', 'mi': {'weight': 1, 'derivative': .5}}}]}, False
    yield 'invalid_calibration_budget', {'calibration': {'budget_seconds': -1}}, False
    yield 'repeated_linear_corrections', {'stages': [{'transform': t, 'linear_handoff': 'compose'}
        for t in ('similarity', 'rigid', 'similarity', 'rigid', 'scale', 'similarity', 'affine')]}, True
    yield 'full_repeated_bspline_svf_example', json.loads((ROOT/'examples/config/repeated_linear_svf.json').read_text()), capabilities['cuda_built']
    yield 'wrong_versor_parameterization', {'stages': [{'transform': 'affine', 'optimizer': {'type': 'versor_rigid'}}]}, False
    yield 'symmetric_linear_not_supported', {'stages': [{'transform': 'scale'}], 'registration': {'symmetric': True}}, False
    yield 'exponential_exhaustive_grid', {'stages': [{'transform': 'affine', 'optimizer': {'type': 'exhaustive', 'steps': [10]*12}}]}, False
    yield 'additional_optimizer_motion_unsupported', {'stages': [{'transform': 'rigid',
        'optimizer': {'type': 'gradient_descent'}, 'convergence': {'enabled': True, 'early_stop': True}}]}, False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mplus', type=Path, default=ROOT/'workspace/builds/final-cpu/bin/mplus')
    parser.add_argument('--html', type=Path, default=ROOT/'mplus_configurator.html')
    parser.add_argument('--report', type=Path, default=ROOT/'workspace/logs/interfaces.json')
    args = parser.parse_args()
    executable = args.mplus.resolve()
    report = {'scope': 'configuration parity only; no registrations or performance measurements',
              'python': sys.executable, 'platform': platform.platform(),
              'native': {'path': str(executable), 'sha256': digest(executable)}, 'checks': []}
    try:
        module = importlib.import_module('mplus')
        native = importlib.import_module('mplus._mplus')
        report['package'] = {'path': module.__file__, 'version': module.__version__,
            'native_sha256': digest(native.__file__), 'wrapper_sha256': digest(module.__file__),
            'calibration_sha256': digest(importlib.import_module('mplus.calibration').__file__),
            'safeguards_sha256': digest(importlib.import_module('mplus.safeguards').__file__)}
        (ROOT/'workspace/cache').mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='mplus-interface-audit-', dir=ROOT/'workspace/cache') as temporary:
            request = Path(temporary)/'config.json'
            for name, configuration, valid in cases(catalog(executable)):
                request.write_text(json.dumps(configuration))
                process = subprocess.run([str(executable), 'config', '-c', str(request)],
                    capture_output=True, text=True, timeout=10)
                cli = json.loads(process.stdout) if process.returncode == 0 else None
                error = None
                try:
                    # These are file-based requests in both interfaces. labels=True
                    # intentionally substitutes <array> references for array callers.
                    python = module.resolve_config(configuration)
                except (ValueError, RuntimeError, TypeError) as exception:
                    python = None
                    error = str(exception)
                changed = differences(cli, python) if cli is not None and python is not None else []
                passed = (cli is not None) == valid and (python is not None) == valid and not changed
                report['checks'].append({'name': name, 'passed': passed, 'expected_valid': valid,
                    'cli_accepted': cli is not None, 'python_accepted': python is not None,
                    'differences': changed, 'cli_error': process.stderr.strip() if cli is None else None,
                    'python_error': error})
        templates = collect_templates(executable)
        changed = differences(templates, read_templates(args.html.read_text()))
        report['checks'].append({'name': 'html_native_defaults', 'passed': not changed, 'differences': changed})
        report['status'] = 'passed' if all(c['passed'] for c in report['checks']) else 'failed'
    except (ImportError, OSError, ValueError, subprocess.SubprocessError) as exception:
        report.update(status='blocked', error=str(exception))
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2)+'\n')
    failed = [check['name'] for check in report['checks'] if not check['passed']]
    print(f"Interface audit: {report['status']}; {len(report['checks'])} checks; report: {args.report}")
    if failed:
        print('Failed: '+', '.join(failed))
    if report.get('error'):
        print(report['error'])
    return 0 if report['status'] == 'passed' else 1


if __name__ == '__main__':
    raise SystemExit(main())
