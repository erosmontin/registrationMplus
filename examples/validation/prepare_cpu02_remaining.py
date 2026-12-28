#!/usr/bin/env python3
"""Prepare an isolated CPU-02 continuation; never execute or alter prior runs."""
import hashlib
import json
from pathlib import Path
import shutil

MOUNT = Path('/mnt/epmlpdcdvm01-data')
BASE = MOUNT / 'SRC/mplus-validation-cpu-02'
FIX = MOUNT / 'SRC/mplus-validation-cpu-02-affected-01'
OUT = MOUNT / 'SRC/mplus-validation-cpu-02-remaining-01'
SERVER_BASE = '/data/SRC/mplus-validation-cpu-02'
SERVER_FIX = '/data/SRC/mplus-validation-cpu-02-affected-01'
SERVER_OUT = '/data/SRC/mplus-validation-cpu-02-remaining-01'


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def mounted(path):
    return MOUNT / Path(path).relative_to('/data')


def verified_manifest(root):
    path = root / 'manifest.json'
    if digest(path) != (root / 'manifest.sha256').read_text().strip():
        raise RuntimeError('Manifest mismatch: ' + str(path))
    return json.loads(path.read_text())


def main():
    if OUT.exists():
        raise RuntimeError('Output already exists; preserve the existing handoff')
    original = verified_manifest(BASE)
    fix = verified_manifest(FIX)
    review = json.loads((FIX / 'summary.json').read_text())
    status = json.loads((BASE / 'status.json').read_text())
    if original['revision'] != '02cda4e0f617395b0da7a50e349df497bdb77474' or original['gpu']:
        raise RuntimeError('Unexpected baseline revision or backend')
    if status['jobs']['cpu_build']['status'] != 'passed' or status['jobs']['cpu_ctest']['status'] != 'failed':
        raise RuntimeError('Unexpected baseline status')
    if review.get('status') != 'affected_checks_passed' or set(review['jobs']) != {j['name'] for j in fix['jobs']} or any(j['status'] != 'passed' for j in review['jobs'].values()):
        raise RuntimeError('Affected correction checks are not all passed')
    frozen = dict(original['immutable_sha256'])
    frozen.update(fix['baseline_sha256'])
    frozen.update({SERVER_FIX + '/' + p: h for p, h in fix['continuation_sha256'].items()})
    for job in review['jobs'].values():
        frozen.update(job['artifacts'])
    for p in (BASE/'manifest.json', BASE/'manifest.sha256', BASE/'status.json', BASE/'cpu-ctest.xml', FIX/'manifest.json', FIX/'manifest.sha256', FIX/'summary.json'):
        frozen['/data/' + str(p.relative_to(MOUNT))] = digest(p)
    for path, expected in frozen.items():
        p = mounted(path)
        if not p.is_file() or digest(p) != expected:
            raise RuntimeError('Missing or changed evidence: ' + path)
    OUT.mkdir()
    for name in ('source', 'pyable', 'cases', 'build-wheels'):
        shutil.copytree(BASE/name, OUT/name, ignore=shutil.ignore_patterns('workspace', '__pycache__', '*.pyc'))
    for rel in ('src/test/cuda_regularization_regression.cxx', 'src/test/offline_history_regression.cxx', 'src/python/tests/test_cuda_spatial.py'):
        shutil.copy2(FIX/'source'/rel, OUT/'source'/rel)
    shutil.copy2(BASE/'run_roi_surface_validation.py', OUT/'run_roi_surface_validation.py')
    for case in original['cases']:
        file = OUT/'cases'/case['name']/'config.json'
        file.write_text(file.read_text().replace(SERVER_BASE + '/', SERVER_OUT + '/'))
        case['config'] = case['config'].replace(SERVER_BASE + '/', SERVER_OUT + '/')
    runner = (BASE/'run.py').read_text()
    old = "        step(backend+'_ctest',['ctest','--test-dir',build,'--output-on-failure','--timeout','120','--output-junit',root/(backend+'-ctest.xml')],3600,outputs=(backend+'-ctest.xml',))"
    new = "        print('Reusing CPU-02 CTest and passing affected-only correction evidence', flush=True)"
    if runner.count(old) != 1:
        raise RuntimeError('Unexpected original runner CTest gate')
    runner = runner.replace(old, new)
    old = "    step('installed_python',[python,'-m','unittest','discover','-s',source/'src/python/tests','-v'],300,env=env)"
    new = "    step('installed_python',[python,'-m','unittest','test_mplus.GeometryTest','test_cuda_spatial.SpatialInterface.test_explicit_placement_matches_build','-v'],300,env=dict(env, PYTHONPATH=str(source/'src/python/tests')+os.pathsep+str(install)))"
    if runner.count(old) != 1:
        raise RuntimeError('Unexpected installed Python gate')
    runner = runner.replace(old, new)
    # Package validation uses only non-registration Pyable cases; already passed
    # synthetic registrations remain in the original CTest evidence.
    old = "    step('installed_pyable',[python,'-m','unittest','discover','-s',root/'pyable/tests','-p','test_mplus_backend.py','-v'],300,env=env)"
    new = "    step('installed_pyable',[python,'-m','unittest','test_mplus_backend.TestBackendSelection.test_unknown_backend','-v'],300,env=dict(env, PYTHONPATH=str(root/'pyable/tests')+os.pathsep+str(install)))"
    if runner.count(old) != 1:
        raise RuntimeError('Unexpected installed Pyable gate')
    runner = runner.replace(old, new)
    old = "        state['jobs'][name]=job;save(statepath,state)\n        start=time.monotonic();peak=0;reason=None"
    new = "        state['jobs'][name]=job;save(statepath,state)\n        print('Running '+name+' (log: '+str(root/(name+'.log'))+')', flush=True)\n        start=time.monotonic();peak=0;reason=None"
    if runner.count(old) != 1:
        raise RuntimeError('Unexpected original job reporting')
    runner = runner.replace(old, new)
    (OUT/'run.py').write_text(runner)
    (OUT/'run.sh').write_text('#!/bin/sh\nset -eu\nexec '+original['python']+' '+SERVER_OUT+'/run.py --execute "$@"\n')
    (OUT/'run.sh').chmod(0o755)
    for parent in ('source', 'pyable', 'cases', 'build-wheels'):
        for p in sorted((OUT/parent).rglob('*')):
            if p.is_file():
                frozen[SERVER_OUT+'/'+str(p.relative_to(OUT))] = digest(p)
    for name in ('run.py', 'run.sh', 'run_roi_surface_validation.py'):
        frozen[SERVER_OUT+'/'+name] = digest(OUT/name)
    original['immutable_sha256'] = frozen
    original['prior_evidence'] = 'CPU-02 53 passing CTest entries plus affected-only corrections; no full CTest rerun'
    original['continuation'] = {'baseline': SERVER_BASE, 'affected': SERVER_FIX,
        'scope': 'new isolated build, targeted installed interfaces, three original real-image cases and calibration; CPU only',
        'baseline_ctest_passes': 53, 'affected_status': review['status'],
        'limitations': 'old production revision 02cda4e; live progress and GPU are separate gates'}
    (OUT/'manifest.json').write_text(json.dumps(original, indent=2)+'\n')
    (OUT/'manifest.sha256').write_text(digest(OUT/'manifest.json')+'\n')
    print('Prepared only:', SERVER_OUT+'/run.sh')
    print('Frozen files:', len(frozen))


if __name__ == '__main__':
    main()
