#!/usr/bin/env python3
"""Freeze only the CPU-02 test corrections; never modify/rebuild the old handoff.

Reuses its compiler flags, ITK libraries, native Python module, Pyable and saved
history. Builds two corrected test translation units and replays saved maps.
No registration, package installation or full CTest/Python suite is scheduled.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import resource
import shlex
import shutil
import signal
import subprocess
import time
import xml.etree.ElementTree as ET

REPO = Path(__file__).resolve().parents[2]
NATIVE = ('cuda_regularization_regression', 'offline_history_regression')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(value, indent=2)+'\n');temp.replace(path)


def prepare(baseline, out):
    baseline, out = baseline.resolve(), out.absolute()
    if out.exists():
        raise ValueError('Use a new continuation directory; preserve earlier results')
    original = json.loads((baseline/'manifest.json').read_text())
    if sha(baseline/'manifest.json') != (baseline/'manifest.sha256').read_text().strip():
        raise ValueError('Original immutable manifest changed')
    if original['gpu']:
        raise ValueError('This continuation is scoped to the CPU-only batch')
    cache = {}
    for line in (baseline/'build-cpu/CMakeCache.txt').read_text().splitlines():
        if '=' in line and ':' in line.split('=', 1)[0] and not line.startswith(('#', '//')):
            key, value = line.split('=', 1);cache[key.split(':')[0]] = value
    server = Path(cache['CMAKE_HOME_DIRECTORY']).parent.parent
    server_out = server.parent/out.name
    for name, digest in original['immutable_sha256'].items():
        try:relative=Path(name).relative_to(server)
        except ValueError:continue
        if relative.parts[0] in ('source', 'pyable') and sha(baseline/relative) != digest:
            raise ValueError('Original frozen source changed: '+name)
    tests = list(ET.parse(baseline/'cpu-ctest.xml').getroot().iter('testcase'))
    failed = [t.attrib['name'] for t in tests if t.find('failure') is not None or t.find('error') is not None]
    if set(failed) != set(NATIVE+('python_api',)):
        raise ValueError('Unexpected baseline failures; review before preparing continuation')
    status = json.loads((baseline/'status.json').read_text())
    if status['jobs']['cpu_build']['status'] != 'passed':
        raise ValueError('Successful original CPU build required')
    out.mkdir(parents=True);(out/'objects').mkdir();(out/'bin').mkdir()
    (out/'source/src/test').mkdir(parents=True);(out/'source/src/python/tests').mkdir(parents=True)
    jobs = []
    for name in NATIVE:
        shutil.copy2(REPO/f'src/test/{name}.cxx', out/f'source/src/test/{name}.cxx')
        directory = baseline/f'build-cpu/test/CMakeFiles/{name}.dir'
        flags = dict(line.split(' = ', 1) for line in (directory/'flags.make').read_text().splitlines() if line.startswith(('CXX_DEFINES = ', 'CXX_INCLUDES = ', 'CXX_FLAGS = ')))
        link = shlex.split((directory/'link.txt').read_text())
        obj = str(server_out/f'objects/{name}.o');binary = str(server_out/f'bin/{name}')
        compile_command = [link[0]] + sum((shlex.split(flags[k]) for k in ('CXX_DEFINES', 'CXX_INCLUDES', 'CXX_FLAGS')), [])
        if any('MPLUS_WITH_CUDA' in item for item in compile_command):
            raise ValueError('Unexpected CUDA definition in CPU build flags')
        compile_command += ['-I'+str(server/'source/src/test'), '-c', str(server_out/f'source/src/test/{name}.cxx'), '-o', obj]
        object_indices = [i for i, item in enumerate(link) if item.endswith('.o')]
        if len(object_indices) != 1 or '-o' not in link:
            raise ValueError('Expected one existing test object/link output')
        link[object_indices[0]] = obj;link[link.index('-o')+1] = binary
        jobs += [{'name': name+'_compile', 'command': compile_command, 'seconds': 900, 'outputs': [obj]},
                 {'name': name+'_link', 'command': link, 'seconds': 120, 'outputs': [binary]}]
    shutil.copy2(REPO/'src/python/tests/test_cuda_spatial.py', out/'source/src/python/tests/test_cuda_spatial.py')
    helper = out/'source/examples/validation';helper.mkdir(parents=True)
    for name in ('flow_phantom.py', 'cuda_spatial_benchmark.py', 'cuda_ngf_benchmark.py'):
        shutil.copy2(baseline/'source/examples/validation'/name, helper/name)
    jobs += [
        {'name': NATIVE[0], 'command': [str(server_out/'bin'/NATIVE[0])], 'seconds': 30, 'outputs': []},
        {'name': 'async_saved_history', 'command': [str(server_out/'bin'/NATIVE[1]), '--async-replay', str(server/'build-cpu/test/offline_history/history'), str(server_out/'results/history')], 'seconds': 30, 'outputs': []},
        {'name': 'python_spatial_affected', 'command': [original['python'], '-m', 'unittest', 'test_cuda_spatial.SpatialInterface.test_explicit_placement_matches_build', 'test_cuda_spatial.SpatialInterface.test_config_and_pyable', '-v'], 'seconds': 30, 'outputs': []}]
    # Preserve the original build/results and freeze exactly the dependencies
    # reused here; no original manifest is edited to pretend its tests passed.
    baseline_hashes = {}
    for parent in (baseline/'source', baseline/'pyable', baseline/'build-cpu/python', baseline/'build-cpu/test/offline_history/history'):
        for p in parent.rglob('*'):
            if p.is_file() and 'workspace' not in p.relative_to(parent).parts and not p.name.endswith(('.pyc', '.nii', '.nii.gz')):
                baseline_hashes[str(server/p.relative_to(baseline))] = sha(p)
    for p in [baseline/'manifest.json', baseline/'status.json', baseline/'cpu-ctest.xml', baseline/'build-cpu/CMakeCache.txt', baseline/'build-cpu/test/offline_history/async/index.json']:
        baseline_hashes[str(server/p.relative_to(baseline))] = sha(p)
    for name in NATIVE:
        for filename in ('flags.make', 'link.txt'):
            p=baseline/f'build-cpu/test/CMakeFiles/{name}.dir'/filename
            baseline_hashes[str(server/p.relative_to(baseline))] = sha(p)
    shutil.copy2(__file__, out/'run.py')
    (out/'run.sh').write_text('#!/bin/sh\nset -eu\nexec '+shlex.quote(original['python'])+' '+shlex.quote(str(server_out/'run.py'))+' --execute\n')
    (out/'run.sh').chmod(0o755)
    manifest = {'schema': 'mplus.cpu02.affected-tests.v1', 'source_revision': subprocess.check_output(['git', '-C', str(REPO), 'rev-parse', 'HEAD'], text=True).strip(),
                'baseline': str(server), 'server_out': str(server_out), 'baseline_revision': original['revision'],
                'baseline_passes_reused': len(tests)-len(failed), 'baseline_failures': failed,
                'baseline_sha256': baseline_hashes, 'jobs': jobs, 'memory_limit_mb_per_process': 8192,
                'python': original['python'], 'status': 'prepared_not_executed',
                'scope': 'test-only correction against original production headers/module; no current-source progress/GPU/package/patient acceptance'}
    manifest['continuation_sha256'] = {str(p.relative_to(out)): sha(p) for p in out.rglob('*') if p.is_file()}
    save(out/'manifest.json', manifest);(out/'manifest.sha256').write_text(sha(out/'manifest.json')+'\n')
    print('Prepared only; owner server command:', server_out/'run.sh')


def execute(root):
    manifest = json.loads((root/'manifest.json').read_text())
    if sha(root/'manifest.json') != (root/'manifest.sha256').read_text().strip():
        raise RuntimeError('Continuation manifest changed')
    for path, digest in dict(manifest['baseline_sha256'], **{str(root/p): h for p, h in manifest['continuation_sha256'].items()}).items():
        if not Path(path).is_file() or sha(path) != digest:
            raise RuntimeError('Frozen artifact changed: '+path)
    state_path = root/'status.json'
    state = json.loads(state_path.read_text()) if state_path.exists() else {'jobs': {}}
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS='1')
    env['PYTHONPATH'] = os.pathsep.join([str(Path(manifest['baseline'])/'build-cpu/python'), str(Path(manifest['baseline'])/'pyable'), str(root/'source/src/python/tests')])
    (root/'cache').mkdir(exist_ok=True);env['TMPDIR'] = str(root/'cache')
    def limits():
        cap = manifest['memory_limit_mb_per_process']*1048576
        resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
    for job in manifest['jobs']:
        name = job['name'];prior = state['jobs'].get(name)
        if prior:
            if prior['status'] != 'passed':
                raise RuntimeError('Failed/interrupted step retained; prepare a corrected continuation: '+name)
            if any(not Path(p).is_file() or sha(p) != h for p, h in prior['artifacts'].items()):
                raise RuntimeError('Completed artifact changed: '+name)
            continue
        state['jobs'][name] = {'status': 'running'};save(state_path, state)
        start = time.monotonic()
        with (root/(name+'.log')).open('w') as log:
            process = subprocess.Popen(job['command'], cwd=Path(manifest['baseline'])/'build-cpu/test', env=env, stdout=log, stderr=subprocess.STDOUT, start_new_session=True, preexec_fn=limits)
            try:code = process.wait(timeout=job['seconds'])
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL);process.wait();code = -9
        paths = [Path(p) for p in job['outputs']]
        if name == 'async_saved_history':paths += [p for p in (root/'results/history').rglob('*') if p.is_file()]
        state['jobs'][name] = {'status': 'passed' if code == 0 and all(p.is_file() for p in paths) else 'failed', 'exit_code': code, 'seconds': time.monotonic()-start, 'artifacts': {str(p): sha(p) for p in paths if p.is_file()}}
        save(state_path, state)
        if state['jobs'][name]['status'] != 'passed':raise RuntimeError('Affected step failed; see '+str(root/(name+'.log')))
    state.update(status='affected_checks_passed', release_approved=False, patient_registrations_run=0)
    save(root/'summary.json', state);save(state_path, state)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__);p.add_argument('--baseline', type=Path);p.add_argument('--out', type=Path);p.add_argument('--execute', action='store_true');a = p.parse_args()
    if a.execute:
        with Path(__file__).with_suffix('.lock').open('w') as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB);execute(Path(__file__).resolve().parent)
    else:
        if a.baseline is None or a.out is None:p.error('--baseline and --out required for preparation')
        prepare(a.baseline, a.out)
