"""Owner-run standalone larger-image MI/NMI benchmark on the same analytic flow.

Default is plan-only. Explicit --execute runs one size and one metric choice on
a modern GPU; no sweep, tuning, patients or local laptop execution.

No patient inputs or tuning. Fresh processes include CUDA cold initialization.
Use a fresh output directory. Hardware access is required for CUDA and NVML queries.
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
from flow_phantom import flow, intensity

OPTIONS = None

def fixture():
    n=OPTIONS.size
    z,y,x=np.meshgrid(*[np.linspace(-15,15,n)]*3,indexing="ij")
    p=np.stack([x,y,z],-1)
    spacing=(30/(n-1),)*3
    return (mplus.Image(intensity(flow(p)).astype("float32"),spacing,(-15,)*3),
            mplus.Image(intensity(p).astype("float32"),spacing,(-15,)*3))


def write(path, value):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def configuration(backend):
    path = Path(__file__).parents[1] / 'config' / 'cuda_mattes.json'
    c = json.loads(path.read_text())
    c['backend'] = backend
    c['gpu']={'device': OPTIONS.device, 'memory_limit_mb': OPTIONS.memory_limit_mb}
    for name in ('mi','nmi'):
        c['stages'][0]['metric'][name]['weight'] = 1 if OPTIONS.metric in ('both',name) else 0
    return c


def worker(backend, output):
    fixed, moving = fixture()
    start = time.perf_counter()
    result = mplus.register(fixed, moving, configuration(backend))
    seconds = time.perf_counter() - start
    start = time.perf_counter()
    warped = mplus.warp(moving, result.transform, fixed)
    warp_s = time.perf_counter() - start
    # Exactly the region used in milestone10; QC excluded from registration timing.
    z, y, x = np.meshgrid(*[np.arange(-11.5, 12, 1.)]*3, indexing='ij')
    points = np.stack([x, y, z], -1).reshape(-1, 3)
    mapped = result.transform.transform_points(points)
    error = np.linalg.norm(mapped - flow(points), axis=1)
    h = .05
    jac = np.stack([(result.transform.transform_points(points + np.eye(3)[a]*h) -
                     result.transform.transform_points(points - np.eye(3)[a]*h))/(2*h)
                    for a in range(3)], -1)
    determinants = np.linalg.det(jac)
    write(output, {'backend': backend, 'registration_s': seconds,
        'warp_s': warp_s, 'registration_and_warp_s': seconds + warp_s,
        'peak_process_rss_bytes': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,
        'mapping_mean_mm': float(error.mean()), 'mapping_p95_mm': float(np.quantile(error, .95)),
        'identity_mapping_mean_mm': float(np.linalg.norm(points - flow(points), axis=1).mean()),
        'jacobian_min': float(determinants.min()), 'jacobian_max': float(determinants.max()),
        'nonpositive_jacobians': int(np.count_nonzero(determinants <= 0)),
        'nonfinite_jacobians': int(np.count_nonzero(~np.isfinite(determinants))),
        'reports': result.reports, 'config': result.config,
        'native_sha256': hashlib.sha256(Path(mplus._mplus.__file__).read_bytes()).hexdigest()})
    # Numerical comparison artifacts, not patient images. Outside timed region.
    np.save(output.with_suffix('.points.npy'), mapped)
    np.save(output.with_suffix('.warp.npy'), warped.array)
    result.transform.write(str(output.with_suffix('.tfm')))


def sample_vram(pid):
    query = subprocess.run(['nvidia-smi', '--query-compute-apps=pid,used_gpu_memory',
                            '--format=csv,noheader,nounits'], capture_output=True, text=True)
    if query.returncode:
        raise RuntimeError('nvidia-smi process-memory query failed: ' + query.stderr)
    memory = 0
    for row in query.stdout.splitlines():
        fields = row.split(',')
        if len(fields) == 2 and fields[0].strip() == str(pid):
            memory = max(memory, int(fields[1].strip())*1048576)
    return memory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--repetitions', type=int, choices=(1, 2, 3), default=3)
    parser.add_argument('--worker', choices=('cpu', 'cuda'), help=argparse.SUPPRESS)
    parser.add_argument('--execute',action='store_true',help='Owner-run only; without this print a plan without allocation/registration')
    parser.add_argument('--size',type=int,choices=(16,32,64,128,256),default=128,help='One image size; not a size sweep')
    parser.add_argument('--metric',choices=('mi','nmi','both'),default='both')
    parser.add_argument('--device',type=int,default=0)
    parser.add_argument('--memory-limit-mb',type=float,default=1024)
    args = parser.parse_args()
    global OPTIONS
    OPTIONS=args
    if args.device<0 or args.memory_limit_mb<=0:parser.error('nonnegative device and positive memory limit required')
    if args.worker:
        worker(args.worker, args.output)
        return
    if not args.execute:
        print(json.dumps({'mode':'PLAN_ONLY_NO_REGISTRATION','size':[args.size]*3,'repetitions':args.repetitions,
              'metric':args.metric,'cpu_config':configuration('cpu'),'cuda_config':configuration('cuda'),
              'approximate_owned_gpu_bytes':(2 if args.metric=='both' else 1)*(args.size**3*.25*1700+args.size**3*4),
              'warning':'Estimate excludes setup RAM, driver and temporary allocation; verify host/GPU headroom. No hardware compatibility claim.'},indent=2))
        return
    if args.output.exists():
        parser.error('output already exists; completed observations must not be overwritten')
    args.output.mkdir(parents=True)
    root = Path(__file__).resolve().parents[2]
    write(args.output/'plan.json', {'command': sys.argv, 'repetitions': args.repetitions,
        'image_size': [args.size]*3, 'metric': args.metric,
        'hardware_query': subprocess.check_output(['nvidia-smi','--query-gpu=name,uuid,compute_cap,memory.total,memory.free,driver_version','--format=csv'],text=True),
        'visible_devices': os.environ.get('CUDA_VISIBLE_DEVICES'),
        'source_commit': subprocess.check_output(['git', '-C', str(root), 'rev-parse', 'HEAD'], text=True).strip(),
        'native_sha256': hashlib.sha256(Path(mplus._mplus.__file__).read_bytes()).hexdigest(),
        'source_diff_sha256': hashlib.sha256(subprocess.check_output(['git', '-C', str(root), 'diff'])).hexdigest(),
        'source_hashes': {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in [Path(__file__).resolve(), Path(__file__).resolve().with_name('flow_phantom.py'),
                      root/'examples/config/cuda_mattes.json',
                      *sorted((root/'src/Metrics/Mplus/cuda').glob('*.cu')),
                      *sorted((root/'src/Metrics/Mplus/cuda').glob('*.h')),
                      root/'src/Metrics/Mplus/itkCudaMattesAdapter.h', root/'src/Metrics/Mplus/itkMplusMattesMetric.h',
                      root/'src/Metrics/Mplus/itkNMIFromMattes.hxx', root/'src/Metrics/Mplus/itkMplus.h', root/'src/Metrics/Mplus/itkMplus.hxx',
                      root/'src/core/include/mplus/Config.h', root/'src/python/_mplus.cxx']},
        'cpu_config': configuration('cpu'), 'cuda_config': configuration('cuda'),
        'threads': 1, 'seed': 42,
        'acceptance': {'maximum_cpu_gpu_mapping_difference_mm': 1e-5,
                       'maximum_cpu_gpu_warp_difference': 1e-6,
                       'absolute_recovery_evaluated_separately': True,
                       'jacobians_evaluated_separately_from_cuda_parity': True},
        'vram_scope': 'sampled nvidia-smi process usage, a lower bound; exact owned-buffer peak is in native reports',
        'rss_scope': 'whole worker including Python/imports, fixture, registration, warp, QC/export',
        'timing_scope': 'registration includes setup, driver cold start, optimization and destruction; warp separate; QC excluded'})
    observations = []
    for i in range(args.repetitions):
        pair = {}
        for backend in ('cpu', 'cuda'):
            output = args.output/f'{backend}-{i}.json'
            with output.with_suffix('.log').open('w') as log:
                start = time.perf_counter()
                child = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), '--worker', backend,
                                          '--output', str(output), '--size',str(args.size),'--metric',args.metric,
                                          '--device',str(args.device),'--memory-limit-mb',str(args.memory_limit_mb)], stdout=log, stderr=subprocess.STDOUT)
                peak = 0
                while child.poll() is None:
                    peak = max(peak, sample_vram(child.pid))
                    try:
                        child.wait(timeout=.02)
                    except subprocess.TimeoutExpired:
                        pass
                if child.returncode:
                    raise RuntimeError(f'{backend} worker failed; see {output.with_suffix(".log")}')
                elapsed = time.perf_counter()-start
            row = json.loads(output.read_text())
            row.update(launch_through_exit_s=elapsed, sampled_process_vram_bytes=peak)
            write(output, row)
            if backend == 'cuda' and not row['reports'][0]['cuda']['evaluations']:
                raise RuntimeError('CUDA registration did not execute GPU work')
            pair[backend] = row
        comparison = {'repetition': i,
            'mapping_max_cpu_gpu_mm': float(np.max(np.linalg.norm(
                np.load(args.output/f'cpu-{i}.points.npy') - np.load(args.output/f'cuda-{i}.points.npy'), axis=1))),
            'warp_max_cpu_gpu': float(np.max(np.abs(np.load(args.output/f'cpu-{i}.warp.npy') -
                                                   np.load(args.output/f'cuda-{i}.warp.npy'))))}
        observations.append(comparison)
        write(args.output/f'comparison-{i}.json', comparison)
    summary = {'comparisons': observations, 'by_backend': {}}
    for backend in ('cpu', 'cuda'):
        rows = [json.loads((args.output/f'{backend}-{i}.json').read_text()) for i in range(args.repetitions)]
        summary['by_backend'][backend] = {
            **{key: statistics.median(r[key] for r in rows)
               for key in ('registration_s', 'registration_and_warp_s', 'launch_through_exit_s')},
            'peak_process_rss_bytes': max(r['peak_process_rss_bytes'] for r in rows),
            'sampled_process_vram_bytes': max(r['sampled_process_vram_bytes'] for r in rows),
            'mapping_mean_mm': rows[0]['mapping_mean_mm'],
            'jacobian_min': min(r['jacobian_min'] for r in rows),
            'jacobian_max': max(r['jacobian_max'] for r in rows)}
    summary['registration_and_warp_speed_ratio_cpu_over_gpu'] = (
        summary['by_backend']['cpu']['registration_and_warp_s'] /
        summary['by_backend']['cuda']['registration_and_warp_s'])
    summary['numerical_gate_pass'] = all(o['mapping_max_cpu_gpu_mm'] < 1e-5 and
                                        o['warp_max_cpu_gpu'] < 1e-6 for o in observations)
    summary['sampled_topology_pass'] = all(json.loads((args.output/f'{b}-{i}.json').read_text())['nonpositive_jacobians'] == json.loads((args.output/f'{b}-{i}.json').read_text())['nonfinite_jacobians'] == 0 for b in ('cpu','cuda') for i in range(args.repetitions))
    summary['absolute_recovery_pass'] = all(json.loads((args.output/f'{b}-0.json').read_text())['mapping_mean_mm'] < json.loads((args.output/f'{b}-0.json').read_text())['identity_mapping_mean_mm'] for b in ('cpu','cuda'))
    write(args.output/'summary.json', summary)
    print(json.dumps(summary, indent=2))
    if not summary['numerical_gate_pass']:
        raise SystemExit('CPU/GPU CUDA parity gate failed; preserve these results')


if __name__ == '__main__':
    main()
