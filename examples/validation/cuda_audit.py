"""Bounded v2.1 CPU baseline; reuses the milestone-10 16^3 known-flow fixture.

No patient inputs, parameter search, backend changes or GPU speed claims.
Use a fresh output directory. Each full registration runs in a fresh process.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import statistics
import subprocess
import sys
import time

import numpy as np
import mplus
from flow_phantom import fixture, flow


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def configuration():
    metric = {'mi': {'weight': 1, 'sampling': .25},
              'ngf': {'weight': .5, 'sampling': 1},
              'ngf_spacing_mm': [2, 2, 2], 'overlap_padding_mm': 2}
    levels = [{'shrink': 1, 'smoothing_mm': 0}]
    return {'backend': 'cpu', 'threads': 1, 'seed': 42, 'stages': [
        {'transform': 'similarity', 'initializer': 'identity', 'metric': metric,
         'levels': levels, 'optimizer': {'iterations': 40}},
        {'transform': 'bspline', 'grid': {'geometry': 'exact_spacing',
         'spacing_mm': 12, 'border_knots': 1}, 'metric': metric, 'levels': levels,
         'optimizer': {'iterations': 40, 'evaluations': 80}}]}


def worker(output):
    fixed, moving = fixture()
    start = time.perf_counter()
    result = mplus.register(fixed, moving, configuration())
    registration_s = time.perf_counter() - start
    start = time.perf_counter()
    warped = mplus.warp(moving, result.transform, fixed)
    warp_s = time.perf_counter() - start
    # Same off-lattice region as milestone 10. QC is outside timed registration/warp.
    z, y, x = np.meshgrid(*[np.arange(-11.5, 12, 1.)]*3, indexing='ij')
    p = np.stack([x, y, z], -1).reshape(-1, 3)
    mapped = result.transform.transform_points(p)
    h = .05
    jac = np.stack([(result.transform.transform_points(p + np.eye(3)[a]*h) -
                     result.transform.transform_points(p - np.eye(3)[a]*h))/(2*h)
                    for a in range(3)], -1)
    det = np.linalg.det(jac)
    error = np.linalg.norm(mapped - flow(p), axis=1)
    write_json(output, {
        'registration_s': registration_s, 'warp_s': warp_s,
        'registration_and_warp_s': registration_s + warp_s,
        'peak_process_rss_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
        'rss_scope': 'whole worker including imports, fixture, registration, warp and QC',
        'mapping_mean_mm': float(error.mean()),
        'identity_mapping_mean_mm': float(np.linalg.norm(p-flow(p), axis=1).mean()),
        'mapping_p95_mm': float(np.quantile(error, .95)),
        'jacobian_min': float(det.min()), 'jacobian_max': float(det.max()),
        'nonpositive_fraction': float(np.mean(det <= 0)),
        'nonfinite_jacobians': int(np.count_nonzero(~np.isfinite(det))),
        'domain': '24^3 off-lattice points in [-11.5,11.5]^3 mm; h=.05 mm',
        'reports': result.reports, 'resolved': result.config,
        'warped_sha256': hashlib.sha256(warped.array.tobytes()).hexdigest(),
        'native_sha256': sha(mplus._mplus.__file__),
        'quality_pass': None, 'note': 'Profiling observation, not release acceptance.'})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--bench', type=Path)
    parser.add_argument('--repetitions', type=int, choices=(1, 2, 3), default=3)
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(args.output)
        return
    if args.output.exists():
        parser.error('output already exists; preserve prior evidence and use a new directory')
    args.output.mkdir(parents=True)
    config = mplus.resolve_config(configuration())
    write_json(args.output/'config.json', config)
    write_json(args.output/'provenance.json', {
        'script_sha256': sha(__file__), 'fixture_sha256': sha(Path(__file__).with_name('flow_phantom.py')),
        'python': sys.executable, 'native_sha256': sha(mplus._mplus.__file__),
        'bench_sha256': sha(args.bench) if args.bench else None,
        'source_commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip(),
        'source_diff': subprocess.check_output(['git', 'diff', '--stat'], text=True),
        'repetitions': args.repetitions,
        'environment': {k: os.environ.get(k) for k in ('PYTHONPATH', 'OMP_NUM_THREADS', 'ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS')},
        'command': sys.argv})
    fixed, moving = fixture()
    for name, image in [('fixed', fixed), ('moving', moving)]:
        import SimpleITK as sitk
        sitk.WriteImage(image.to_sitk(), str(args.output/(name+'.mha')))
    for i in range(args.repetitions):
        with (args.output/f'registration-{i}.log').open('w') as log:
            start = time.perf_counter()
            subprocess.run([sys.executable, str(Path(__file__).resolve()), '--worker',
                            '--output', str(args.output/f'registration-{i}.json')],
                           stdout=log, stderr=subprocess.STDOUT, check=True)
            write_json(args.output/f'process-{i}.json', {'launch_through_worker_exit_s': time.perf_counter()-start})
    if args.bench:
        for term in ('all', 'mi', 'ngf'):
            command = [str(args.bench.resolve()), '-c', str(args.output/'config.json'),
                       '--stage', '1', '--level', '0', '-f', str(args.output/'fixed.mha'),
                       '-m', str(args.output/'moving.mha'), '--evals', str(args.repetitions),
                       '--terms', term]
            with (args.output/f'metric-{term}.log').open('w') as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    observations = [json.loads((args.output/f'registration-{i}.json').read_text())
                    for i in range(args.repetitions)]
    write_json(args.output/'summary.json', {
        'status': 'CPU_BASELINE_ONLY', 'count': len(observations),
        'median_registration_s': statistics.median(o['registration_s'] for o in observations),
        'median_registration_and_warp_s': statistics.median(o['registration_and_warp_s'] for o in observations),
        'peak_process_rss_bytes': max(o['peak_process_rss_bytes'] for o in observations),
        'gpu_speedup': None, 'vram': None, 'transfer_time': None,
        'observations': observations})
    print(args.output/'summary.json')


if __name__ == '__main__':
    main()
