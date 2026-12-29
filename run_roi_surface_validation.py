#!/usr/bin/env python3
"""Freeze an affected-only CPU ROI-surface validation; execution is explicit.

No patient data, dependency installation, existing build mutation or GPU runs.
The frozen runner resumes only fingerprint-matching completed steps.
"""
import argparse
import fcntl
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

ROOT = Path(__file__).resolve().parent


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1048576), b''):
            digest.update(block)
    return digest.hexdigest()


def save(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def prepare(args):
    out = args.out.absolute()
    if out.exists():
        raise ValueError('Use a new empty --out; resume with the existing frozen run.py')
    if not (args.itk_dir / 'ITKConfig.cmake').is_file():
        raise ValueError('Set --itk-dir to an existing ITK 5.4.8 build/install')
    if not args.python.is_file():
        raise ValueError('Set --python to an existing Python executable')
    out.mkdir(parents=True)
    source = out / 'source'
    source.mkdir()
    shutil.copytree(ROOT / 'src', source / 'src', ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
    for name in ('mplus_configurator.html', 'refresh_mplus_configurator_defaults.py',
                 'LICENSE', 'THIRD_PARTY_NOTICES.md'):
        shutil.copy2(ROOT / name, source / name)
    (source / 'examples/config').mkdir(parents=True)
    shutil.copy2(ROOT / 'examples/config/roi_surface_bspline.json', source / 'examples/config/roi_surface_bspline.json')
    reused_browser = None
    evidence_path = ROOT / 'docs/validation/v21_roi_surface_stage.json'
    if evidence_path.is_file():
        evidence = json.loads(evidence_path.read_text()).get('browser', {})
        browser_log = Path(evidence.get('log', ''))
        if (evidence.get('status') == 'PASS' and evidence.get('source_sha256') and browser_log.is_file()
                and sha(browser_log) == evidence.get('log_sha256')
                and all(sha(ROOT / name) == digest for name, digest in evidence['source_sha256'].items())):
            shutil.copy2(browser_log, out / 'browser_reused.log')
            reused_browser = {'source_sha256': evidence['source_sha256'], 'log': str(out / 'browser_reused.log'),
                              'log_sha256': sha(out / 'browser_reused.log')}
    shutil.copy2(Path(__file__), out / 'run.py')
    python = str(args.python.absolute())  # preserve conda/venv executable path
    files = {str(p): sha(p) for p in sorted(source.rglob('*')) if p.is_file()}
    files[str(out / 'run.py')] = sha(out / 'run.py')
    if reused_browser:
        files[reused_browser['log']] = reused_browser['log_sha256']
    for path in (args.itk_dir / 'ITKConfig.cmake', args.itk_dir / 'CMakeCache.txt', Path(python)):
        if path.is_file():
            files[str(path.absolute())] = sha(path)
    manifest = {'schema': 'mplus.roi_surface_validation.v1', 'source_sha256': files,
                'python': python, 'itk_dir': str(args.itk_dir.absolute()), 'jobs': args.jobs,
                'hostname': socket.gethostname(), 'platform': platform.platform(),
                'base_commit': subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
                'working_tree_dirty_at_preparation': bool(subprocess.check_output(['git', 'status', '--porcelain'], cwd=ROOT, text=True).strip()),
                'reused_browser_evidence': reused_browser,
                'scope': 'Affected-only CPU synthetic/interface checks; no patient quality, speedup, GPU or release acceptance'}
    save(out / 'manifest.json', manifest)
    (out / 'manifest.sha256').write_text(sha(out / 'manifest.json') + '\n')
    save(out / 'status.json', {'state': 'prepared', 'steps': {}})
    return out


def execute(root):
    manifest_path = root / 'manifest.json'
    if sha(manifest_path) != (root / 'manifest.sha256').read_text().strip():
        raise RuntimeError('Frozen manifest seal differs')
    manifest = json.loads(manifest_path.read_text())
    for path, digest in manifest['source_sha256'].items():
        if not Path(path).is_file() or sha(path) != digest:
            raise RuntimeError('Frozen source/dependency changed: ' + path)
    source, build = root / 'source', root / 'build'
    python = manifest['python']
    environment = dict(os.environ)
    environment['PYTHONPATH'] = str(build / 'python')
    environment['MPLUS_REQUIRE_BROWSER'] = '1'
    environment['ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS'] = '1'
    status_path = root / 'status.json'
    status = json.loads(status_path.read_text())

    def step(name, command, timeout, outputs=(), cwd=source):
        record = status['steps'].get(name, {})
        if record.get('state') == 'completed':
            for path, digest in record['artifacts'].items():
                if not Path(path).is_file() or sha(path) != digest:
                    raise RuntimeError('Completed validation artifact changed: ' + path)
            print('Verified completed ' + name, flush=True)
            return
        if record:
            raise RuntimeError('Preserving incomplete/failed ' + name + '; prepare a new --out after inspecting its log')
        log = root / (name + '.log')
        record = {'state': 'running', 'command': list(map(str, command)), 'timeout_seconds': timeout}
        status['steps'][name] = record
        status.update(state='running', current=name)
        save(status_path, status)
        print('Running ' + name + ' (log: ' + str(log) + ')', flush=True)
        started = time.monotonic()
        try:
            with log.open('w') as stream:
                process = subprocess.Popen(record['command'], cwd=cwd, env=environment,
                                           stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
                try:
                    code = process.wait(timeout=timeout)
                except BaseException:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                    raise
            if code:
                raise RuntimeError(name + ' failed; inspect ' + str(log))
            paths = [log, *outputs]
            if name == 'build':
                modules = list((build / 'python/mplus').glob('_mplus*.so'))
                if len(modules) != 1:
                    raise RuntimeError('Expected one newly built native extension')
                paths += modules + list((build / 'python/mplus').glob('*.py'))
            for path in paths:
                if not path.is_file():
                    raise RuntimeError('Missing validation output ' + str(path))
            record.update(state='completed', seconds=time.monotonic()-started,
                          artifacts={str(path): sha(path) for path in paths})
            save(status_path, status)
        except BaseException as error:
            record.update(state='failed', seconds=time.monotonic()-started, error=str(error))
            status.update(state='failed')
            save(status_path, status)
            raise

    native_tests = ['roi_surface_fit_regression', 'roi_surface_stage_regression']
    step('configure', ['cmake', '-S', source / 'src', '-B', build,
         '-DITK_DIR=' + manifest['itk_dir'], '-DMPLUS_BUILD_LEGACY=ON', '-DBUILD_TESTING=ON',
         '-DMPLUS_BUILD_PYTHON=ON', '-DMPLUS_ENABLE_CUDA=OFF', '-DCMAKE_BUILD_TYPE=Release',
         '-DPython_EXECUTABLE=' + python], 120, [build / 'CMakeCache.txt'])
    step('build', ['cmake', '--build', build, '--target', 'mplus', '_mplus', *native_tests,
         '-j' + str(manifest['jobs'])], 1800,
         [build / 'bin/mplus', *(build / 'tests' / name for name in native_tests)])
    step('native', ['ctest', '--test-dir', build, '-R', '^roi_surface_(fit|stage)_regression$',
         '--timeout', '20', '--output-on-failure'], 50)
    step('python', [python, '-m', 'unittest', 'discover', '-s', source / 'src/python/tests',
         '-p', 'test_roi_surface.py', '-v'], 30)
    reused = manifest.get('reused_browser_evidence')
    if reused and 'browser' not in status['steps']:
        status['steps']['browser'] = {'state': 'completed', 'seconds': 0, 'reused_matching_local_check': True,
                                     'artifacts': {reused['log']: reused['log_sha256']}}
        save(status_path, status)
    step('browser', [python, source / 'src/test/configurator_browser_test.py',
         'BrowserWorkflow.test_roi_surface_stage_controls_and_handoff_configuration'], 30)
    step('defaults', [python, source / 'refresh_mplus_configurator_defaults.py', '--mplus', build / 'bin/mplus',
         '--html', source / 'mplus_configurator.html', '--check', '--report', root / 'defaults.json'],
         30, [root / 'defaults.json'])
    step('example', [build / 'bin/mplus', 'config', '-c', source / 'examples/config/roi_surface_bspline.json'], 10)
    status.update(state='completed', current=None)
    save(status_path, status)
    save(root / 'summary.json', {'state': 'completed', 'scope': manifest['scope'],
         'steps': {key: value['seconds'] for key, value in status['steps'].items()},
         'native_cli': str(build / 'bin/mplus'), 'python_package': str(build / 'python'),
         'patient_registration_launched': False, 'speedup_established': False, 'release_accepted': False})
    print('Completed affected-only ROI surface validation: ' + str(root / 'summary.json'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute', action='store_true')
    parser.add_argument('--out', type=Path, default=ROOT / 'workspace/runs/roi-surface-01')
    parser.add_argument('--python', type=Path, default=Path(sys.executable))
    parser.add_argument('--itk-dir', type=Path, default=Path(os.environ['ITK_DIR']) if os.environ.get('ITK_DIR') else None)
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    if os.name != 'posix':
        parser.error('This development validation handoff requires Linux or WSL')
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    if not (ROOT/'manifest.json').is_file() and args.itk_dir is None:
        parser.error('Set --itk-dir or ITK_DIR explicitly for preparation')
    root = ROOT if (ROOT / 'manifest.json').is_file() else prepare(args)
    if args.execute:
        with (root / 'execution.lock').open('a') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise RuntimeError('This frozen validation is already running') from None
            execute(root)
    else:
        print('Prepared without executing. Owner command:\n' +
              json.loads((root / 'manifest.json').read_text())['python'] + ' ' + str(root / 'run.py') + ' --execute')


if __name__ == '__main__':
    main()
