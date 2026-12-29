#!/usr/bin/env python3
"""Freeze F1–F5 release validation; expensive execution is owner-only.

Prepare from a clean committed checkout. Run the resulting run.py --execute.
Completed matching steps resume; interrupted/failed registrations never restart.
No environment promotion, merge, tag or publication is performed.
"""
import argparse
import copy
import fcntl
import io
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tarfile
import time
from run_roi_surface_validation import sha, save

ROOT = Path(__file__).resolve().parent
class RegistrationUnavailable(RuntimeError):
    """Retain failed scientific work while independent owner gates continue."""


ALLOWED_CASES = {'dixon_image', 'dixon_roi', 'oxford_case_a', 'oxford_case_b', 'bidirectional_optional'}


def revision(path):
    return subprocess.check_output(['git', '-C', str(path), 'rev-parse', 'HEAD'], text=True).strip()


def snapshot(repository, destination, paths=None):
    if subprocess.check_output(['git', '-C', str(repository), 'status', '--porcelain'], text=True).strip():
        raise ValueError(f'Commit changes before freezing {repository}')
    command=['git', '-C', str(repository), 'archive', 'HEAD'] + (paths or [])
    destination.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(command))) as archive:
        archive.extractall(destination, filter='data')


def prepare(args):
    if args.itk_dir is None or args.pyable is None:raise ValueError('Preparation requires --itk-dir (or ITK_DIR) and --pyable')
    out=args.out.absolute()
    if out.exists(): raise ValueError('Use a new --out; resume only with its frozen run.py')
    if args.jobs<1 or args.jobs>4 or args.memory_mb<1024 or args.case_seconds<30:
        raise ValueError('Use 1..4 build jobs, >=1024 MiB and >=30 seconds per real case')
    out.mkdir(parents=True)
    # Snapshot source and tooling, excluding historical tracked patient images.
    tracked=subprocess.check_output(['git','-C',str(ROOT),'ls-files'],text=True).splitlines()
    selected=[name for name in tracked if not name.startswith(('data/','runs/'))
              and not name.endswith(('.nii','.nii.gz','.mha','.nrrd','.h5','.tfm'))]
    snapshot(ROOT,out/'source',selected)
    pyable_paths=subprocess.check_output(['git','-C',str(args.pyable),'ls-files'],text=True).splitlines()
    pyable_paths=[name for name in pyable_paths if not name.startswith(('data/','tests/data/','runs/')) and not name.endswith(('.nii','.nii.gz','.mha','.nrrd','.h5','.tfm'))]
    snapshot(args.pyable,out/'pyable',pyable_paths)
    shutil.copy2(__file__,out/'run.py')
    shutil.copy2(ROOT/'run_roi_surface_validation.py',out/'run_roi_surface_validation.py')
    # Pyable declares Hatchling; download wheels only, never install into able.
    dependencies=out/'build-wheels';dependencies.mkdir()
    subprocess.run([str(args.python),'-m','pip','download','--only-binary=:all:','--dest',str(dependencies),'hatchling'],check=True)

    cases=[]
    for item in args.case:
        name,path=item.split('=',1)
        if name not in ALLOWED_CASES or any(c['name']==name for c in cases):raise ValueError('Invalid/duplicate final case name')
        cfg=json.loads(Path(path).read_text());inputs=cfg.get('inputs',{})
        if not inputs.get('fixed') or not inputs.get('moving'):raise ValueError('Each case needs explicit fixed/moving inputs')
        directory=out/'cases'/name;directory.mkdir(parents=True)
        cfg.setdefault('registration',{}).setdefault('debug',{}).update(enabled=True,asynchronous=True,maximum_queued_frames=16,maximum_queued_bytes=33554432,directory=str(out/'results'/name/'history'),maximum_frames=192,maximum_bytes=536870912)
        cfg['registration']['debug']['inputs']={key:value for key,value in inputs.items() if key in ('fixed','moving','fixed_labels','moving_labels') and value}
        cfg['outputs']={}  # The existing worker saves its exact returned transform once.
        save(directory/'config.json',cfg)
        records={key:{'path':str(Path(value).absolute()),'sha256':sha(value)} for key,value in inputs.items() if value and Path(value).is_file()}
        cases.append({'name':name,'config':str(directory/'config.json'),'inputs':records,
                      'optional':name=='bidirectional_optional'})
    immutable={str(p):sha(p) for parent in [out/'source',out/'pyable',out/'cases',out/'build-wheels'] if parent.exists() for p in sorted(parent.rglob('*')) if p.is_file()}
    for p in [out/'run.py',out/'run_roi_surface_validation.py',args.python,args.itk_dir/'ITKConfig.cmake',args.itk_dir/'CMakeCache.txt']:
        if p.is_file():immutable[str(p.absolute())]=sha(p)
    for p in sorted((args.itk_dir/'lib').glob('*.a'))+sorted((args.itk_dir/'lib').glob('*.so*')):
        if p.is_file():immutable[str(p.absolute())]=sha(p)
    environment=json.loads(subprocess.check_output([str(args.python),'-c',"import importlib.metadata as m,json; print(json.dumps({n:m.version(n) for n in ('numpy','SimpleITK','Pillow','nanobind','scikit-build-core')}))"],text=True))
    for case in cases:
        for item in case['inputs'].values():immutable[item['path']]=item['sha256']
    manifest={'schema':'mplus.final-f1f5.v1','revision':revision(ROOT),'pyable_revision':revision(args.pyable),
              'python':str(args.python.absolute()),'itk_dir':str(args.itk_dir.absolute()),'gpu':args.gpu,
              'gpu_architectures':args.gpu_architectures,'jobs':args.jobs,'memory_mb':args.memory_mb,
              'case_seconds':args.case_seconds,'cases':cases,'immutable_sha256':immutable,
              'prior_evidence':'docs/validation.md and docs/validation/v21_final_f1f5.json; no completed compatible registration is scheduled again',
              'environment_versions':environment,'status':'prepared_not_executed','acceptance':'process/build passes are separate from useful deformation and anatomical acceptance; owner decision required'}
    save(out/'manifest.json',manifest)
    (out/'manifest.sha256').write_text(sha(out/'manifest.json')+'\n')
    (out/'run.sh').write_text('#!/bin/sh\nset -eu\nexec '+shlex_quote(str(args.python.absolute()))+' '+shlex_quote(str(out/'run.py'))+' --execute "$@"\n')
    (out/'run.sh').chmod(0o755)
    print(f'Prepared {manifest["revision"]}; not executed. Owner command:\n{out / "run.sh"}')


def shlex_quote(value):
    import shlex
    return shlex.quote(value)


def process_rss(group):
    total=0
    for p in Path('/proc').glob('[0-9]*/status'):
        try:
            if os.getpgid(int(p.parent.name))!=group:continue
            for line in p.read_text().splitlines():
                if line.startswith('VmRSS:'):total+=int(line.split()[1])*1024
        except (OSError,ProcessLookupError):pass
    return total


def real_worker(root,name):
    from mplus.calibration import _worker, _fingerprint
    case=next(c for c in json.loads((root/'manifest.json').read_text())['cases'] if c['name']==name)
    output=root/'results'/name;output.mkdir(parents=True,exist_ok=True)
    cfg=json.loads(Path(case['config']).read_text())
    job={'config':cfg,'inputs':case['inputs'],'fingerprint':_fingerprint(),'result':str(output/'report.json')}
    jobpath=output/'job.json'
    if jobpath.exists() and json.loads(jobpath.read_text())!=job:raise RuntimeError('Immutable real-case job changed')
    save(jobpath,job);_worker(jobpath)  # Existing scientific worker and native engine.


def calibration_worker(root,name):
    import mplus
    case=next(c for c in json.loads((root/'manifest.json').read_text())['cases'] if c['name']==name)
    cfg=json.loads(Path(case['config']).read_text());cfg.pop('stages',None);cfg.pop('preset',None)
    cfg['backend']='auto'  # affected matched CPU/hybrid screening; QC and scientific stages unchanged
    cfg['calibration']={'automatic':True,'profile':'balanced','maximum_candidates':2,'maximum_refinements':1,'budget_seconds':120}
    cfg['registration']['debug']={'enabled':False}
    cfg['registration']['budget']['maximum_seconds']=120
    report=mplus.calibrate(case['inputs']['fixed']['path'],case['inputs']['moving']['path'],cfg,
        fixed_labels=case['inputs']['fixed_labels']['path'],moving_labels=case['inputs']['moving_labels']['path'],
        output=root/'results'/name/'calibration',seconds=120,resume=True)
    save(root/'results'/name/'calibration_receipt.json',{'status':report.get('status'),'selected_config':report.get('selected_config'),'selected_job':report.get('selected_job'),'selected_result_kind':report.get('selected_result_kind')})


def execute(optional=False):
    root=ROOT
    if sha(root/'manifest.json')!=(root/'manifest.sha256').read_text().strip():raise RuntimeError('Frozen manifest changed')
    manifest=json.loads((root/'manifest.json').read_text())
    for path,digest in manifest['immutable_sha256'].items():
        if not Path(path).is_file() or sha(path)!=digest:raise RuntimeError('Frozen input/source/dependency changed: '+path)
    statepath=root/'status.json';state=json.loads(statepath.read_text()) if statepath.exists() else {'jobs':{},'status':'running'}
    python=manifest['python'];source=root/'source';builds={}
    baseenv=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',OMP_NUM_THREADS='4',ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS='4',CMAKE_GENERATOR='Unix Makefiles')
    baseenv.pop('PYTHONPATH',None)
    temporary=source/'workspace/cache/tmp';temporary.mkdir(parents=True,exist_ok=True)
    baseenv['TMPDIR']=str(temporary)
    def step(name,command,seconds=1800,env=None,outputs=(),registration=False):
        prior=state['jobs'].get(name)
        if prior:
            if prior['status']=='passed':
                if any(not Path(p).is_file() or sha(p)!=h for p,h in prior['artifacts'].items()):raise RuntimeError('Completed job artifact changed: '+name)
                return
            if registration and not name.startswith('calibration_'):
                result_path=root/'results'/name/'report.json';jobpath=result_path.with_name('job.json')
                if result_path.is_file() and jobpath.is_file():
                    report=json.loads(result_path.read_text());job_data=json.loads(jobpath.read_text());case=next(c for c in manifest['cases'] if c['name']==name)
                    native=list((root/'installed/mplus').glob('_mplus*.so'))
                    expected=dict([('native_sha256',sha(native[0]))]+[(key,sha(root/'installed/mplus'/file)) for key,file in [('workflow_sha256','calibration.py'),('wrapper_sha256','__init__.py'),('dataset_sha256','dataset.py'),('automatic_sha256','workflow.py'),('cli_sha256','cli.py')]]) if len(native)==1 else None
                    transform=report.get('transform',{})
                    if (report.get('finished_wall_utc') and report.get('fingerprint')==expected and job_data.get('fingerprint')==expected
                        and job_data.get('config')==json.loads(Path(case['config']).read_text()) and job_data.get('inputs')==case['inputs']
                        and transform.get('path') and Path(transform['path']).is_file() and sha(transform['path'])==transform.get('sha256')):
                        paths=[result_path,jobpath,Path(transform['path'])]+[p for p in (root/'results'/name/'history').rglob('*') if p.is_file()]
                        prior.update(status='passed',recovered_completed_result=True,artifacts={str(p):sha(p) for p in paths});save(statepath,state);return
            if registration:raise RegistrationUnavailable('Failed/interrupted registration retained; inspect saved work and prepare an affected-only handoff: '+name)
            raise RuntimeError('Failed/interrupted gate needs inspection and a new affected handoff: '+name)
        command=list(map(str,command));job={'status':'running','command':command,'limit_seconds':seconds,'memory_limit_mb':manifest['memory_mb']}
        state['jobs'][name]=job;save(statepath,state)
        start=time.monotonic();peak=0;reason=None
        with (root/(name+'.log')).open('wb') as log:
            process=subprocess.Popen(command,cwd=source,env=env or baseenv,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
            while process.poll() is None:
                peak=max(peak,process_rss(process.pid))
                if time.monotonic()-start>seconds:reason='process_time_limit'
                if peak>manifest['memory_mb']*1048576:reason='sampled_process_group_RSS_limit'
                if reason:
                    try:os.killpg(process.pid,signal.SIGKILL)
                    except ProcessLookupError:pass
                    break
                time.sleep(.25)
            code=process.wait()
        files=[]
        for pattern in outputs:files.extend(p for p in root.glob(pattern) if p.is_file())
        job.update(status='passed' if code==0 and not reason else 'failed',exit_code=code,reason=reason,
                   seconds=time.monotonic()-start,peak_sampled_group_rss_bytes=peak,artifacts={str(p):sha(p) for p in files})
        save(statepath,state)
        if job['status']!='passed':raise (RegistrationUnavailable if registration else RuntimeError)(name+' failed; inspect '+str(root/(name+'.log')))
    step('isolated_build_dependencies',[python,'-m','pip','install','--no-index','--find-links',root/'build-wheels','--target',root/'build-dependencies','hatchling'],120,outputs=('build-dependencies/hatchling/*.py',))
    baseenv['PYTHONPATH']=str(root/'build-dependencies')
    for backend in ['cpu']+(['gpu'] if manifest['gpu'] else []):
        build=root/('build-'+backend);builds[backend]=build
        command=['cmake','-S',source/'src','-B',build,'-DCMAKE_BUILD_TYPE=Release','-DMPLUS_BUILD_PYTHON=ON','-DBUILD_TESTING=ON',f'-DITK_DIR={manifest["itk_dir"]}',f'-DPython_EXECUTABLE={python}',f'-DMPLUS_PYABLE_SOURCE={root/"pyable"}',f'-DMPLUS_ENABLE_CUDA={"ON" if backend=="gpu" else "OFF"}']
        if backend=='gpu':command += [f'-DCMAKE_CUDA_ARCHITECTURES={manifest["gpu_architectures"]}']
        step(backend+'_configure',command,120)
        step(backend+'_build',['cmake','--build',build,'--parallel',manifest['jobs']],3600,outputs=(f'build-{backend}/bin/mplus',f'build-{backend}/bin/mplus-debug')+((f'build-{backend}/python/mplus/_mplus*.so',) if backend=='gpu' else ()))
        step(backend+'_ctest',['ctest','--test-dir',build,'--output-on-failure','--timeout','120','--output-junit',root/(backend+'-ctest.xml')],3600,outputs=(backend+'-ctest.xml',))
    cpu=builds['cpu'];wheel=root/'wheels'
    step('wheel',[python,'-m','pip','wheel',source,'--no-deps','--no-build-isolation','-w',wheel,
                  '-Cbuild-dir='+str(cpu),'-Ccmake.define.BUILD_TESTING=ON'],1800,outputs=('wheels/*.whl',))
    wheels=list(wheel.glob('mplus-*.whl'))
    if len(wheels)!=1:raise RuntimeError('Expected one pinned Mplus wheel')
    install=root/'installed'
    step('install_isolated',[python,'-m','pip','install','--no-deps','--no-compile','--target',install,wheels[0]],120,outputs=('installed/mplus/_mplus*.so','installed/mplus/*.py','installed/mplus/bin/*'))
    step('pyable_wheel',[python,'-m','pip','wheel',root/'pyable','--no-deps','--no-build-isolation','-w',wheel],120,outputs=('wheels/pyable-*.whl',))
    pyable_wheels=list(wheel.glob('pyable-*.whl'))
    if len(pyable_wheels)!=1:raise RuntimeError('Expected one pinned Pyable wheel')
    step('install_pyable_isolated',[python,'-m','pip','install','--no-deps','--no-compile','--target',install,pyable_wheels[0]],120,outputs=('installed/pyable/*.py',))
    step('install_native',['cmake','--install',cpu,'--prefix',root/'native-install'],180,outputs=('native-install/bin/mplus','native-install/bin/mplus-debug'))
    installed_cli=root/'native-install/bin/mplus'
    env=dict(baseenv,PYTHONPATH=str(install),MPLUS_CLI=str(installed_cli),MPLUS_PYTHON=str(python),MPLUS_DEBUG_BINARY=str(root/'native-install/bin/mplus-debug'),MPLUS_BINARY=str(installed_cli))
    step('packaged_cli',[python,'-c','from mplus.cli import main; main()','--version'],30,env=env)
    step('packaged_renderer',[python,'-c','from mplus.cli import debug; debug()','--help'],30,env=env)
    step('installed_interfaces',[python,source/'audit_mplus_interfaces.py','--mplus',installed_cli,'--html',source/'mplus_configurator.html','--report',root/'interfaces.json'],60,env=env,outputs=('interfaces.json',))
    step('html_native_defaults',[python,source/'refresh_mplus_configurator_defaults.py','--mplus',installed_cli,'--check'],30,env=env)
    step('installed_python',[python,'-m','unittest','discover','-s',source/'src/python/tests','-v'],300,env=env)
    step('installed_pyable',[python,'-m','unittest','discover','-s',root/'pyable/tests','-p','test_mplus_backend.py','-v'],300,env=env)
    if 'gpu' in builds:
        step('gpu_install_module',['cmake','--install',builds['gpu'],'--component','python','--prefix',root/'gpu-installed'],120,outputs=('gpu-installed/mplus/_mplus*.so','gpu-installed/mplus/*.py'))
        gpu_env=dict(env,PYTHONPATH=str(root/'gpu-installed')+os.pathsep+str(install))
        step('gpu_installed_interfaces',[python,source/'audit_mplus_interfaces.py','--mplus',builds['gpu']/'bin/mplus','--html',source/'mplus_configurator.html','--report',root/'interfaces_gpu.json'],60,env=gpu_env,outputs=('interfaces_gpu.json',))
    quality={}
    for case in manifest['cases']:
        if case['optional'] and not optional:continue
        name=case['name'];directory=root/'results'/name
        try:
            step(name,[python,root/'run.py','--real-worker',name],manifest['case_seconds'],env=env,
                 outputs=(f'results/{name}/report.json',f'results/{name}/*.h5',f'results/{name}/job.json',f'results/{name}/history/**/*'),registration=True)
        except RegistrationUnavailable as error:
            quality[name]={'acceptable':False,'returned_deformable':False,'fallback_only':True,'history_complete':False,'failure':str(error)}
            continue  # Preserve the failed case, then attempt independent missing gates.
        report=json.loads((directory/'report.json').read_text())
        quality[name]={'acceptable':report.get('acceptable',False),'returned_deformable':report.get('returned_deformable',False),
                       'fallback_only':report.get('fallback_only',True),'history_complete':json.loads((directory/'history/index.json').read_text()).get('status')=='completed','execution_budget':report.get('pair_report',{}).get('execution_budget'),'minimum_jacobian':report.get('minimum_jacobian'),
                       'fold_fraction':report.get('fold_fraction'),'seconds':report.get('elapsed_seconds'),'peak_rss_mb':report.get('peak_rss_mb')}
        # Existing saved maps/history only. Never re-register to render images.
        step(name+'_render',[root/'native-install/bin/mplus-debug',directory/'history','--out',directory/'frames','--separate-windows','--annotate','--coefficient-heatmaps','--direction','all' if case['optional'] else 'forward'],300,env=env,outputs=(f'results/{name}/frames/**/*',))
        analysis=json.loads((directory/'frames/parameter_analysis.json').read_text())
        quality[name]['returned_nonaffine_probe_rms_mm']={r['direction']:r.get('nonaffine_probe_residual_rms_mm') for r in analysis['records'] if r['event']=='termination'}
        quality[name]['deformation_scope']='sampled affine residual and accepted native-stage evidence; anatomical usefulness requires owner review'
    calibration_ok=False
    if any(c['name']=='dixon_roi' for c in manifest['cases']):
        try:
            step('calibration_dixon_roi',[python,root/'run.py','--calibrate-case','dixon_roi'],180,env=env,
                 outputs=('results/dixon_roi/calibration_receipt.json','results/dixon_roi/calibration/**/*'),registration=True)
            calibrated=json.loads((root/'results/dixon_roi/calibration_receipt.json').read_text())
        except RegistrationUnavailable as error:
            calibrated={'status':'failed_or_interrupted','error':str(error)}
        calibration_ok=calibrated.get('status')=='completed' and bool(calibrated.get('selected_config')) and calibrated.get('selected_result_kind')=='accepted_deformable_stage'
        if calibration_ok:step('selected_config_replay',[installed_cli,'config','-c',calibrated['selected_config']],30,env=env)
    state['calibration_gate']=calibration_ok
    required={name:r for name,r in quality.items() if name!='bidirectional_optional'}
    useful=bool(required) and calibration_ok and all(r['acceptable'] and r['returned_deformable'] and not r['fallback_only'] and r['history_complete'] for r in required.values())
    state.update(status='owner_review_required',real_image_quality=quality,accepted_deformable_gate=useful,useful_deformable_gate='owner_scientific_review_pending',
                 revision=manifest['revision'],pyable_revision=manifest['pyable_revision'],release_approved=False,
                 limitations=['Sampled topology is not global topology.','Guidance labels are not independent validation.','RSS watchdog is sampled and may overshoot.','No default installation changed.'])
    save(root/'summary.json',state);save(statepath,state)
    print(json.dumps({'revision':manifest['revision'],'accepted_deformable_gate':useful,'useful_deformable_gate':'owner_scientific_review_pending','release_approved':False,'summary':str(root/'summary.json')}))
    if not useful:raise SystemExit(2)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--execute',action='store_true')
    parser.add_argument('--real-worker',choices=sorted(ALLOWED_CASES))
    parser.add_argument('--optional-bidirectional',action='store_true')
    parser.add_argument('--calibrate-case',choices=sorted(ALLOWED_CASES))
    parser.add_argument('--out',type=Path)
    parser.add_argument('--python',type=Path,default=Path(sys.executable))
    parser.add_argument('--itk-dir',type=Path,default=Path(os.environ['ITK_DIR']) if os.environ.get('ITK_DIR') else None)
    parser.add_argument('--pyable',type=Path,default=None)
    parser.add_argument('--gpu',action='store_true')
    parser.add_argument('--gpu-architectures',default='50',help='Pinned current M1200 architecture; change explicitly for another owner host')
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--memory-mb',type=int,default=8192)
    parser.add_argument('--case-seconds',type=int,default=3600)
    parser.add_argument('--case',action='append',default=[],metavar='NAME=CONFIG_JSON')
    args=parser.parse_args()
    if args.real_worker:return real_worker(ROOT,args.real_worker)
    if args.calibrate_case:return calibration_worker(ROOT,args.calibrate_case)
    if args.execute:
        with (ROOT/'release-validation.lock').open('w') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            try:return execute(args.optional_bidirectional)
            except Exception as error:
                state=json.loads((ROOT/'status.json').read_text()) if (ROOT/'status.json').exists() else {}
                state.update(status='failed_or_blocked',error=str(error),release_approved=False)
                save(ROOT/'summary.json',state)
                raise
    if args.out is None:parser.error('--out is required for preparation')
    prepare(args)

if __name__=='__main__':main()
