"""One bounded combined workflow on the existing 16^3 known-flow phantom.

Owner handoff worker; called by run_safeguard_validation.py with a 30-second cap.
No patient data, tuning, retries or registration repeats. Reports useful recovery
separately from successful orchestration and accepted-map fallback.
"""
import argparse
import hashlib
import json
from pathlib import Path
import resource
import time
import numpy as np
import mplus
from flow_phantom import fixture, flow


def configuration(backend):
    metric = {'mi': {'weight': .2, 'sampling': 1}, 'mse': {'weight': .8, 'sampling': 1},
              'weight_mode': 'consistent', 'overlap_padding_mm': 2}
    if backend == 'hybrid':
        metric['backends'] = {'mi': 'cpu', 'mse': 'cuda', 'regularization': 'cpu'}
    request = {'backend': backend, 'threads': 1, 'seed': 42,
        'gpu': {'device': 0, 'memory_limit_mb': 64},
        'registration': {'initialization': {'strategy': 'image', 'iterations': 0}},
        'stages': [
            {'name': 'rigid_init', 'transform': 'rigid', 'initializer': 'geometry',
             'levels': [{'shrink': 1, 'smoothing_mm': 0}],
             'metric': {'mi': {'weight': 0}, 'mse': {'weight': 1, 'sampling': 1}},
             'optimizer': {'iterations': 0}},
            {'name': 'deform_30mm', 'transform': 'bspline', 'initializer': 'approximate',
             'grid': {'geometry': 'exact_spacing', 'spacing_mm': 30, 'border_knots': 1},
             'levels': [{'shrink': 1, 'smoothing_mm': 0}], 'metric': metric,
             'regularization': {'bending': .05, 'rigidity': .01, 'sample_spacing_mm': 4},
             'optimizer': {'iterations': 40, 'evaluations': 80,
                           'cost_convergence_factor': 1e5, 'projected_gradient_tolerance': 1e-7}}]}
    result = mplus.configure_safeguards(request, checkpoint_scope='stage_pairs',
        continue_after_rejection=True, tissues={'1': {'minimum_dice': .5}},
        stopping={'mode': 'monitor'}, labels=True)
    result['registration']['deformation_quality'].update(minimum_jacobian=.1, maximum_fold_fraction=0)
    return mplus.resolve_config(result, labels=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--backend', choices=('cpu', 'hybrid'), required=True)
    parser.add_argument('--require-cuda', action='store_true')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    config = configuration(args.backend)
    (args.out/'config.json').write_text(json.dumps(config, indent=2)+'\n')
    fixed, moving = fixture()
    z, y, x = np.meshgrid(*[np.linspace(-15, 15, 16)]*3, indexing='ij')
    points = np.stack([x, y, z], -1)
    label = lambda p: ((p[..., 0]/9)**2+(p[..., 1]/7)**2+(p[..., 2]/6)**2 < 1).astype('int16')
    fixed_labels = mplus.Image(label(flow(points)), fixed.spacing, fixed.origin)
    moving_labels = mplus.Image(label(points), moving.spacing, moving.origin)
    start = time.perf_counter()
    result = mplus.register(fixed, moving, config, fixed_labels=fixed_labels, moving_labels=moving_labels)
    registration_seconds = time.perf_counter()-start
    start = time.perf_counter()
    warped = mplus.warp(moving, result.transform, fixed)
    warp_seconds = time.perf_counter()-start
    z, y, x = np.meshgrid(*[np.linspace(-11.5, 11.5, 9)]*3, indexing='ij')
    probes = np.stack([x, y, z], -1).reshape(-1, 3)
    measurements = {}
    for direction, transform, sign in (('forward', result.transform, 1), ('backward', result.backward_transform, -1)):
        mapped = transform.transform_points(probes)
        h = .05
        jacobian = np.stack([(transform.transform_points(probes+np.eye(3)[a]*h)-
                             transform.transform_points(probes-np.eye(3)[a]*h))/(2*h) for a in range(3)], -1)
        determinants = np.linalg.det(jacobian)
        measurements[direction] = {'mapping_mean_mm': float(np.linalg.norm(mapped-flow(probes, sign), axis=1).mean()),
            'identity_mapping_mean_mm': float(np.linalg.norm(probes-flow(probes, sign), axis=1).mean()),
            'minimum_sampled_jacobian': float(determinants.min()), 'sampled_fold_fraction': float(np.mean(determinants <= 0))}
        np.save(args.out/(direction+'-points.npy'), mapped)
        transform.write(str(args.out/(direction+'.h5')))
    np.save(args.out/'warp.npy', warped.array)
    reports = result.reports+result.pair_report.get('backward_reports', [])
    gpu_evaluations = sum(r.get('cuda', {}).get('evaluations', 0) for r in reports)
    returned = result.pair_report.get('returned_deformation_quality', [])
    integration = len(returned) == 2 and all(q['accepted'] for q in returned)
    recovery = integration and all(q['checkpoint'] == 'stage_pair_1:deform_30mm' for q in returned) and all(
        m['mapping_mean_mm'] < m['identity_mapping_mean_mm'] and m['sampled_fold_fraction'] == 0 for m in measurements.values())
    report = {'backend_request': args.backend, 'python_package': mplus.__file__,
        'native_sha256': hashlib.sha256(Path(mplus._mplus.__file__).read_bytes()).hexdigest(),
        'registration_seconds': registration_seconds, 'warp_seconds': warp_seconds,
        'peak_process_rss_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
        'measurements': measurements, 'reports': result.reports, 'pair_report': result.pair_report,
        'gpu_metric_evaluations': gpu_evaluations, 'integration_pass': integration,
        'useful_deformable_recovery_pass': recovery,
        'cuda_execution_pass': gpu_evaluations > 0 if args.require_cuda else None,
        'scope': 'One synthetic observation; no general speed, dense topology or patient-accuracy claim.'}
    # Native reports can explicitly contain unknown/nonfinite objective values.
    def clean(value):
        if isinstance(value, dict):return {k: clean(v) for k, v in value.items()}
        if isinstance(value, (list, tuple)):return [clean(v) for v in value]
        if isinstance(value, float) and not np.isfinite(value):return None
        return value
    (args.out/'report.json').write_text(json.dumps(clean(report), indent=2, allow_nan=False)+'\n')
    print(json.dumps({'integration_pass': integration, 'useful_deformable_recovery_pass': recovery,
                      'gpu_metric_evaluations': gpu_evaluations}))
    if not integration or args.require_cuda and not gpu_evaluations:
        raise SystemExit('Combined integration gate failed; see saved report.')


if __name__ == '__main__':
    main()
