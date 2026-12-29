#!/usr/bin/env python3
"""Prepare/run a resumable affected-only safeguard validation; no patient jobs.

Default is plan-only. --execute builds matching CPU CLI/Python, runs bounded
checks and saves results. --gpu-build optionally rebuilds an existing configured
CUDA build and runs one matching hybrid comparison. No packages are installed
into the user's environment. Source/artifact changes invalidate completed jobs.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import signal
import socket
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
NATIVE_TESTS = ('paired_checkpoint_regression', 'anatomical_safeguards_regression',
                'roi_quality_regression', 'convergence_regression',
                'linear_sequence_regression', 'extended_optimizer_regression')


def sha(path):
    value = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1048576), b''):value.update(block)
    return value.hexdigest()


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def source_files():
    names = subprocess.check_output(['git', 'ls-files', '-co', '--exclude-standard', '--', 'src'], cwd=ROOT, text=True).splitlines()
    names += ['mplus_configurator.html', 'audit_mplus_interfaces.py', 'refresh_mplus_configurator_defaults.py',
              'run_safeguard_validation.py', 'examples/validation/flow_phantom.py',
              'examples/validation/stage_safeguard_workflow.py', 'examples/config/repeated_linear_svf.json']
    return {name: sha(ROOT/name) for name in sorted(set(names)) if (ROOT/name).is_file()}


def artifacts(paths):
    return {str(path): sha(path) for path in paths if path.is_file()}


def native_module(directory):
    modules = list(directory.glob('mplus/_mplus*.so'))+list(directory.glob('mplus/_mplus*.pyd'))
    if len(modules) != 1:raise RuntimeError('Expected one native extension in '+str(directory))
    return modules[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute', action='store_true')
    parser.add_argument('--out', type=Path, default=ROOT/'workspace/runs/stage-safeguards-02')
    parser.add_argument('--build', type=Path, default=ROOT/'workspace/builds/safeguards-cpu')
    parser.add_argument('--python', type=Path, default=Path(sys.executable))
    parser.add_argument('--itk-dir', type=Path, default=Path(os.environ['ITK_DIR']) if os.environ.get('ITK_DIR') else None)
    parser.add_argument('--gpu-build', type=Path, help='Optional existing configured CUDA build, e.g. build-v21-gpu')
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    if args.itk_dir is None:parser.error('Set --itk-dir or ITK_DIR explicitly')
    if args.jobs < 1:parser.error('--jobs must be positive')
    out, build = args.out.resolve(), args.build.resolve()
    # Preserve the selected venv/conda executable path (resolving symlinks can lose it).
    python = str(args.python.absolute())
    gpu = args.gpu_build.resolve() if args.gpu_build else None
    installed = out/'installed'
    command_plan = {'cpu_build': str(build), 'python': python, 'itk_dir': str(args.itk_dir.resolve()),
        'gpu_build': str(gpu) if gpu else None, 'native_tests': NATIVE_TESTS,
        'tests': ['Python safeguard API', 'HTML workflows', 'CLI/Python/HTML parity',
                  'one 16^3 CPU combined workflow']+(['one 16^3 CUDA hybrid workflow and parity'] if gpu else []),
        'limits': {'build_seconds_per_job': 1800, 'test_seconds_per_job': 30, 'jobs': args.jobs},
        'out': str(out), 'scope': 'Affected-only synthetic/interface evidence; no patient runs or release approval'}
    if not args.execute:
        print(json.dumps({'mode': 'plan_only', **command_plan}, indent=2));return 0
    if os.name != 'posix':parser.error('This build/test handoff currently requires Linux or WSL')
    if not (args.itk_dir/'ITKConfig.cmake').is_file():parser.error('ITKConfig.cmake is missing; set --itk-dir')
    if not Path(python).is_file():parser.error('Python executable is missing; set --python')
    if gpu and not (gpu/'CMakeCache.txt').is_file():parser.error('--gpu-build must be an existing configured CUDA build')
    if gpu and 'MPLUS_ENABLE_CUDA:BOOL=ON' not in (gpu/'CMakeCache.txt').read_text():
        parser.error('--gpu-build is not a configured CUDA build')
    suffix = subprocess.check_output([python, '-c', 'import sysconfig;print(sysconfig.get_config_var("EXT_SUFFIX"))'], text=True).strip()
    expected_cpu_extension = build/'python/mplus'/('_mplus'+suffix)
    snapshot = source_files()
    manifest = {'plan': command_plan, 'source_sha256': snapshot,
                'python_sha256': sha(python), 'itk_config_sha256': sha(args.itk_dir/'ITKConfig.cmake'),
                'platform': platform.platform(), 'hostname': socket.gethostname()}
    # JSON roundtrip canonicalizes tuples for exact comparison during resume.
    manifest = json.loads(json.dumps(manifest))
    manifest_path = out/'manifest.json'
    if manifest_path.exists():
        if json.loads(manifest_path.read_text()) != manifest:
            raise RuntimeError('Source/options/environment changed; use a new --out directory')
    else:
        if out.exists() and any(out.iterdir()):raise RuntimeError('Nonempty output has no manifest; use a new --out')
        write(manifest_path, manifest)
    state_path = out/'status.json'
    state = json.loads(state_path.read_text()) if state_path.exists() else {'state': 'prepared', 'jobs': {}}
    env = dict(os.environ, PYTHONPATH=str(installed), PYTHONNOUSERSITE='1', OMP_NUM_THREADS='1')

    def job(name, command, *, outputs=(), inputs=(), timeout=30, environment=None):
        if source_files() != snapshot:raise RuntimeError('Source changed during validation; use a new --out')
        actual_env = environment or env
        signature = {'command': [str(x) for x in command], 'inputs': artifacts(inputs),
                     'pythonpath': actual_env.get('PYTHONPATH'), 'timeout': timeout}
        prior = state['jobs'].get(name)
        if prior and prior['state'] == 'completed':
            if prior['signature'] != signature or prior['artifacts'] != artifacts(outputs) or any(not x.is_file() for x in outputs):
                raise RuntimeError('Completed job artifacts changed: '+name+'; use a new --out')
            print('Reusing '+name, flush=True);return
        # Never reuse or overwrite partial worker outputs from an interrupted attempt.
        if name.startswith('workflow_') and outputs and outputs[0].parent.exists():
            raise RuntimeError('Partial workflow artifacts retained: '+str(outputs[0].parent)+'; use a new --out')
        state['state'] = 'running';state['current_job'] = name
        state['jobs'][name] = {'state': 'running', 'signature': signature}
        write(state_path, state)
        print('Running '+name+'; log: '+str(out/(name+'.log')), flush=True)
        start = time.perf_counter()
        with (out/(name+'.log')).open('w') as log:
            child = subprocess.Popen([str(x) for x in command], cwd=ROOT, env=actual_env,
                                     stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
            try:returncode = child.wait(timeout=timeout)
            except BaseException:
                os.killpg(child.pid, signal.SIGKILL);child.wait();raise
        entry = state['jobs'][name]
        entry.update(state='completed' if returncode == 0 else 'failed', returncode=returncode,
                     elapsed_seconds=time.perf_counter()-start, artifacts=artifacts(outputs))
        if any(not x.is_file() for x in outputs):entry['state'] = 'failed'
        write(state_path, state)
        if entry['state'] != 'completed':raise RuntimeError(name+' failed; inspect its log')

    try:
        job('configure_cpu', ['cmake', '-S', ROOT/'src', '-B', build, '-DCMAKE_BUILD_TYPE=Release',
            '-DMPLUS_BUILD_LEGACY=ON', '-DMPLUS_BUILD_PYTHON=ON', '-DMPLUS_ENABLE_CUDA=OFF', '-DBUILD_TESTING=ON',
            '-DITK_DIR='+str(args.itk_dir.resolve()), '-DPython_EXECUTABLE='+python],
            outputs=[build/'CMakeCache.txt'], timeout=1800)
        built_wrappers = [build/'python/mplus/__init__.py', build/'python/mplus/safeguards.py']
        binaries = [build/'bin/mplus', expected_cpu_extension, *built_wrappers]+[build/'tests'/name for name in NATIVE_TESTS]
        job('build_cpu', ['cmake', '--build', build, '--parallel', str(args.jobs), '--target',
            'mplus', '_mplus', *NATIVE_TESTS], outputs=binaries, inputs=[build/'CMakeCache.txt'], timeout=1800)
        extension = native_module(build/'python')
        # The install directory is isolated from conda/site-packages.
        job('install_cpu', ['cmake', '--install', build, '--component', 'python', '--prefix', installed],
            outputs=[installed/'mplus'/extension.name, installed/'mplus/safeguards.py', installed/'mplus/__init__.py'],
            inputs=[extension, *built_wrappers], timeout=60)
        native_inputs = [native_module(installed), installed/'mplus/safeguards.py', installed/'mplus/__init__.py']
        for name in NATIVE_TESTS:
            job(name, [build/'tests'/name], inputs=[build/'tests'/name])
        job('python_api', [python, '-m', 'unittest', 'discover', '-s', ROOT/'src/python/tests',
            '-p', 'test_safeguards.py', '-v'], inputs=native_inputs)
        browser_env = dict(env, MPLUS_REQUIRE_BROWSER='1')
        job('html', [python, '-m', 'unittest', 'src.test.configurator_browser_test', '-v'], environment=browser_env)
        job('interfaces', [python, ROOT/'audit_mplus_interfaces.py', '--mplus', build/'bin/mplus',
            '--report', out/'interfaces.json'], inputs=native_inputs+[build/'bin/mplus'], outputs=[out/'interfaces.json'])
        worker = ROOT/'examples/validation/stage_safeguard_workflow.py'
        workflow_files = lambda folder: [folder/'report.json', folder/'config.json', folder/'forward.h5',
            folder/'backward.h5', folder/'forward-points.npy', folder/'backward-points.npy', folder/'warp.npy']
        job('workflow_cpu', [python, worker, '--out', out/'cpu', '--backend', 'cpu'],
            inputs=native_inputs, outputs=workflow_files(out/'cpu'))
        if gpu:
            job('configure_gpu', ['cmake', '-S', ROOT/'src', '-B', gpu, '-DMPLUS_BUILD_PYTHON=ON',
                '-DMPLUS_ENABLE_CUDA=ON', '-DPython_EXECUTABLE='+python], outputs=[gpu/'CMakeCache.txt'], timeout=1800)
            job('build_gpu', ['cmake', '--build', gpu, '--parallel', str(args.jobs), '--target', 'mplus', '_mplus'],
                outputs=[gpu/'bin/mplus', gpu/'python/mplus'/('_mplus'+suffix),
                         gpu/'python/mplus/__init__.py', gpu/'python/mplus/safeguards.py'],
                inputs=[gpu/'CMakeCache.txt'], timeout=1800)
            gpu_extension = native_module(gpu/'python')
            gpu_inputs = [gpu_extension, gpu/'python/mplus/__init__.py', gpu/'python/mplus/safeguards.py']
            gpu_env = dict(env, PYTHONPATH=str(gpu/'python'))
            job('interfaces_gpu', [python, ROOT/'audit_mplus_interfaces.py', '--mplus', gpu/'bin/mplus',
                '--report', out/'interfaces_gpu.json'], environment=gpu_env,
                inputs=gpu_inputs+[gpu/'bin/mplus'], outputs=[out/'interfaces_gpu.json'])
            job('workflow_hybrid', [python, worker, '--out', out/'hybrid', '--backend', 'hybrid', '--require-cuda'],
                environment=gpu_env, inputs=gpu_inputs, outputs=workflow_files(out/'hybrid'))
            # Compare saved maps/warps only; no repeat registration.
            compare = '''import json,numpy as np,sys;from pathlib import Path
p=Path(sys.argv[1]);delta={k:float(np.max(np.abs(np.load(p/'cpu'/k)-np.load(p/'hybrid'/k)))) for k in ('forward-points.npy','backward-points.npy','warp.npy')}
passed=all(v <= (1e-6 if k=='warp.npy' else 1e-5) for k,v in delta.items())
(p/'parity.json').write_text(json.dumps({'maximum_component_differences':delta,'passed':passed},indent=2)+'\\n')
raise SystemExit(0 if passed else 1)
'''
            job('saved_map_parity', [python, '-c', compare, out], inputs=workflow_files(out/'cpu')+workflow_files(out/'hybrid'),
                outputs=[out/'parity.json'])
        if source_files() != snapshot:raise RuntimeError('Source changed during validation; results remain pending')
        reports = {name: json.loads((out/name/'report.json').read_text()) for name in ('cpu', 'hybrid') if (out/name/'report.json').exists()}
        summary = {'implementation_checks': 'passed', 'gpu_checks': 'passed' if gpu else 'not_requested',
            'useful_deformable_recovery': {k: v['useful_deformable_recovery_pass'] for k, v in reports.items()},
            'scope': command_plan['scope'], 'manifest': str(manifest_path)}
        quality_pass = all(summary['useful_deformable_recovery'].values())
        summary['quality_gate'] = 'passed' if quality_pass else 'not_accepted'
        write(out/'summary.json', summary)
        state.update(state='completed' if quality_pass else 'completed_quality_not_accepted', current_job=None)
        print('Completed; review '+str(out/'summary.json'), flush=True)
    except BaseException as error:
        state.update(state='failed_or_interrupted', error=str(error));write(state_path, state);raise
    write(state_path, state)
    return 0 if quality_pass else 2


if __name__ == '__main__':
    raise SystemExit(main())
