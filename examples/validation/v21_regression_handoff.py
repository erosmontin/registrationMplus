"""Prepare a resumable owner-only build/CTest/packaging gate. Prepare runs no tests."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path,value):
    temp=path.with_suffix('.tmp');temp.write_text(json.dumps(value,indent=2)+'\n');temp.replace(path)


def revision(root):
    if subprocess.check_output(['git','-C',str(root),'status','--porcelain','--untracked-files=no'],text=True).strip():
        raise RuntimeError('commit tracked changes before preparing/running the final gate')
    return subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()


def prepare(a):
    root=Path(__file__).resolve().parents[2];out=a.output.resolve()
    if out.exists():raise ValueError('choose a new handoff directory')
    out.mkdir(parents=True)
    plan={'schema':'mplus.owner-regression.v1','source':str(root),'commit':revision(root),
          'python':str(a.python.absolute()),'cpu':str(a.cpu.resolve()),'gpu':str(a.gpu.resolve()) if a.gpu else None,
          'pyable':str(a.pyable.resolve()) if a.pyable else None}
    if a.pyable:plan['pyable_commit']=revision(a.pyable)
    plan['cache_sha256']={str(build.resolve()/'CMakeCache.txt'):sha(build.resolve()/'CMakeCache.txt') for build in (a.cpu,a.gpu) if build}
    import shutil
    shutil.copy2(__file__,out/'runner.py');plan['runner_sha256']=sha(out/'runner.py')
    write(out/'plan.json',plan);write(out/'status.json',{'status':'WAITING_FOR_OWNER_RUN','jobs':{}})
    command=f'#!/bin/sh\nset -eu\nexec {shlex.quote(plan["python"])} {shlex.quote(str(out/"runner.py"))} run --output {shlex.quote(str(out))}\n'
    (out/'run.sh').write_text(command);(out/'run.sh').chmod(0o755)
    print('Prepared only. Owner command: '+shlex.quote(str(out/'run.sh')))


def run(out):
    p=json.loads((out/'plan.json').read_text());state=json.loads((out/'status.json').read_text())
    if revision(p['source'])!=p['commit'] or sha(out/'runner.py')!=p['runner_sha256']:raise RuntimeError('source/runner changed; use a new handoff')
    if p['pyable'] and revision(p['pyable'])!=p['pyable_commit']:raise RuntimeError('Pyable source changed')
    for path,digest in p['cache_sha256'].items():
        if sha(path)!=digest:raise RuntimeError('build configuration changed: '+path)
    environment=dict(os.environ,OMP_NUM_THREADS='1',ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS='1',MPLCONFIGDIR=str(out/'mpl'))
    def job(name,arguments,extra=None):
        old=state['jobs'].get(name,{})
        if old.get('status')=='completed':return
        state['jobs'][name]={'status':'running','command':arguments};write(out/'status.json',state)
        with (out/(name+'.log')).open('ab') as log:
            result=subprocess.run(arguments,stdout=log,stderr=subprocess.STDOUT,env=dict(environment,**(extra or {})))
        state['jobs'][name].update(status='completed' if result.returncode==0 else 'failed',returncode=result.returncode)
        write(out/'status.json',state)
        if result.returncode:raise RuntimeError(name+' failed; retained log. Resume retries failed tests only.')
    for name in ('cpu','gpu'):
        if not p[name]:continue
        build=Path(p[name]);job('build_'+name,['cmake','--build',str(build),'-j1'])
        command=['ctest','--test-dir',str(build),'--output-on-failure','-j1']
        if state['jobs'].get('ctest_'+name,{}).get('status')=='failed':command.append('--rerun-failed')
        job('ctest_'+name,command)
    # Isolated wheel build/install, never overwrite benchmark environments.
    wheel=out/'wheels';wheel.mkdir(exist_ok=True)
    job('wheel',[p['python'],'-m','pip','wheel','--no-deps','--no-build-isolation','--wheel-dir',str(wheel),p['source']],{'ITK_DIR':next(line.split('=',1)[1] for line in (Path(p['cpu'])/'CMakeCache.txt').read_text().splitlines() if line.startswith('ITK_DIR:')),'CMAKE_BUILD_PARALLEL_LEVEL':'1'})
    candidates=list(wheel.glob('mplus-*.whl'))
    if len(candidates)!=1:raise RuntimeError('expected exactly one Mplus wheel')
    target=out/'installed'
    job('wheel_install',[p['python'],'-m','pip','install','--no-deps','--no-index','--target',str(target),str(candidates[0])])
    job('installed_import',[p['python'],'-c','import mplus;from mplus.calibration import calibrate;from mplus.animate import animate;print(mplus.__version__)'],{'PYTHONPATH':str(target)})
    state['status']='completed';write(out/'status.json',state)


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('command',choices=['prepare','run']);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--cpu',type=Path);parser.add_argument('--gpu',type=Path);parser.add_argument('--pyable',type=Path);parser.add_argument('--python',type=Path,default=Path(sys.executable));args=parser.parse_args()
    if args.command=='prepare':prepare(args)
    else:run(args.output)

if __name__=='__main__':main()
