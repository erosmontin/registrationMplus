"""Prepare/run the bounded owner-only Dixon validation. Never register on prepare.

Cached similarity/preprocessed inputs are reused. Default: original robustness
batch. --ngf-only: changed NGF kernel; optionally --spatial-from reuses the
completed CPU bone pair for new CUDA-prior comparisons. No symmetric/SVF reruns.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import time


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def write(path, data):
    temp = path.with_suffix('.tmp')
    temp.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def prepare(a):
    out, base = a.out.resolve(), a.base.resolve()
    if out.exists():
        raise RuntimeError('Use a fresh directory; immutable batches cannot be overwritten')
    native = a.native.resolve()
    if not list((native/'mplus').glob('_mplus*.so')):
        raise RuntimeError('candidate native package missing')
    out.mkdir(parents=True)
    shutil.copytree(native/'mplus', out/'python/mplus', ignore=shutil.ignore_patterns('__pycache__'))
    # Snapshot ELF runtime dependencies too, preserving loader sonames.
    binary = next((out/'python/mplus').glob('_mplus*.so'))
    dependencies = []
    (out/'lib').mkdir()
    for line in subprocess.check_output(['ldd', str(binary)], text=True).splitlines():
        fields = line.split()
        if len(fields)>2 and fields[1]=='=>' and fields[2].startswith('/'):
            source = Path(fields[2]); target=out/'lib'/fields[0]
            shutil.copy2(source, target)
            dependencies.append({'source':str(source),'snapshot':str(target.relative_to(out))})
        elif 'not found' in line:
            raise RuntimeError('Missing runtime dependency: '+line)
    for metric in ('mi','mse','ngf'):
        name='bspline_'+metric+'_cpu';(out/'reference'/name).mkdir(parents=True)
        for file in ('result.json','transform.h5'):shutil.copy2(base/name/file,out/'reference'/name/file)
    for side in ('fixed', 'moving'):
        shutil.copytree(base/side, out/side)
    if (base/'identity').exists():shutil.copytree(base/'identity',out/'identity')
    (out/'similarity').mkdir()
    for name in ('transform.h5','result.json'):
        shutil.copy2(base/'similarity'/name, out/'similarity'/name)
    manifest=json.loads((base/'manifest.json').read_text())
    plans={}
    for name in ('bspline_mi_cuda','bspline_mse_cuda','bspline_ngf_cuda'):
        plan=json.loads(json.dumps(manifest['plans'][name]))
        if json.loads((base/name/'result.json').read_text())['status']!='failed':
            raise RuntimeError('Refuse to repeat a completed successful registration: '+name)
        plans[name]=plan
    source=manifest['plans']['bspline_mi_cpu']
    for name,rigidity in [('mi_approx_control',0),('mi_bone_rigidity',.1)]:
        plan=json.loads(json.dumps(source));st=plan['config']['stages'][0]
        st['initializer']='approximate'
        st['regularization']={'bending':.05,'rigidity':rigidity,'sample_spacing_mm':4,
            'label_weights':{'0':{'bending':1,'rigidity':0},'1':{'bending':1,'rigidity':10},'2':{'bending':1,'rigidity':10}}}
        plan['tissue']=True
        plans[name]=plan
    if a.ngf_only:
        plans={'bspline_ngf_cuda':plans['bspline_ngf_cuda']}
    if a.spatial_from:
        if not a.ngf_only:
            raise RuntimeError('--spatial-from requires --ngf-only; refuse repeating accepted MI/MSE jobs')
        prior=a.spatial_from.resolve()
        verify(prior)
        for name in ('mi_approx_control','mi_bone_rigidity'):
            reference=json.loads((prior/name/'result.json').read_text())
            if reference['status']!='finished':raise RuntimeError('Missing accepted CPU anatomical reference')
            plan=json.loads(json.dumps(json.loads((prior/'manifest.json').read_text())['plans'][name]))
            plan['config']['backend']='hybrid';plan['config']['gpu']={'device':0,'memory_limit_mb':256}
            plan['config']['stages'][0]['metric']['backends']={'mi':'cpu','regularization':'cuda'}
            plans[name+'_cuda']=plan
            (out/'reference'/name).mkdir(parents=True)
            for file in ('result.json','transform.h5'):shutil.copy2(prior/name/file,out/'reference'/name/file)
    manifest['source_commit']=subprocess.check_output(['git','-C',str(Path(__file__).resolve().parents[2]),'rev-parse','HEAD'],text=True).strip()
    manifest['source_status']=subprocess.check_output(['git','-C',str(Path(__file__).resolve().parents[2]),'status','--short'],text=True).strip()
    manifest['native_path']=str(binary)
    manifest['native_sha256']=sha(binary)
    manifest['plans']=plans
    manifest['timeout_seconds']=1200
    manifest['baseline_manifest_sha256']=sha(base/'manifest.json')
    manifest['baseline_path']=str(base)
    manifest['inventory_scope']='copied baseline inventory; each job records actual CUDA device/runtime/free VRAM'
    manifest['bone_labels']={'1':'acetabulum','2':'femur'}
    write(out/'manifest.json',manifest)
    # Freeze the exact original worker; only add fit provenance output.
    worker=(a.harness.resolve()).read_text()
    if 'dump(d/"resolved_config.json",result.config)' not in worker:raise RuntimeError('Unsupported worker layout')
    worker=worker.replace('{"status":"failed","name":a.worker,"error":str(e)}', '{"status":"failed","name":a.worker,"error":str(e),"peak_process_rss_mib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024}')
    worker=worker.replace('    dump(d/"resolved_config.json",result.config)',
        '    dump(d/"fit_report.json",result.fits)\n    dump(d/"resolved_config.json",result.config)')
    (out/'worker.py').write_text(worker)
    manifest['script_sha256']=sha(out/'worker.py');write(out/'manifest.json',manifest)
    shutil.copy2(Path(__file__),out/'runner.py')
    for name,p in plans.items():
        (out/name).mkdir();write(out/name/'requested_config.json',p['config'])
    fingerprint={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file()}
    commit=subprocess.check_output(['git','-C',str(Path(__file__).resolve().parents[2]),'rev-parse','HEAD'],text=True).strip()
    write(out/'plan.json',{'schema':'mplus.owner-dixon-robustness.v1','source_commit':commit,
        'files':fingerprint,'dependencies':dependencies,'harness_source_sha256':sha(a.harness.resolve()),'jobs':list(plans),'python':sys.executable,
        'expected_cost':f'{len(plans)} sequential jobs; up to 1200 s each; owner-run only',
        'acceptance':{'cuda':'no cache/budget error at unchanged256MiB; compare cached matched CPU metrics/geometry; report numerical drift',
            'bone_pair':'only rigidity differs; compare Dice/HD95/ASSD, Green strain, per-bone Jacobians and full-grid folds; no Dice-only acceptance',
            'advanced':'symmetric/SVF are excluded, unresolved correctness gate'},
        'rss':'whole worker incl QC; strain QC separate process, no memory speedup inferred',
        'domain':'full cropped3mm voxel centers; not global injectivity proof',
        'python_environment':'existing able NumPy/SimpleITK environment, not an archived Python environment'})
    (out/'run.sh').write_text('#!/usr/bin/env bash\nset -euo pipefail\nexec '+shlex.quote(sys.executable)+' '+shlex.quote(str(out/'runner.py'))+' run --out '+shlex.quote(str(out))+'\n')
    write(out/'status.json',{'state':'WAITING_FOR_OWNER_RUN','jobs':{n:'pending' for n in plans}})
    print('bash '+shlex.quote(str(out/'run.sh')))


def strain(out, name):
    import numpy as np
    import SimpleITK as sitk
    import mplus
    fixed=sitk.ReadImage(str(out/'fixed/image.nii.gz'))
    labels=sitk.GetArrayFromImage(sitk.ReadImage(str(out/'fixed/roi.nii.gz')))
    transform=mplus.read_transform(out/name/'transform.h5')
    result={}
    for label,bone in [(1,'acetabulum'),(2,'femur')]:
        index=np.argwhere(labels==label)[:,::-1].astype(float)
        points=np.asarray(fixed.GetOrigin())+(index*np.asarray(fixed.GetSpacing()))@np.asarray(fixed.GetDirection()).reshape(3,3).T
        values=[]
        for start in range(0,len(points),8192):
            p=points[start:start+8192];h=.01
            j=np.stack([(transform.transform_points(p+np.eye(3)[a]*h)-transform.transform_points(p-np.eye(3)[a]*h))/(2*h) for a in range(3)],axis=-1)
            green=.5*(np.swapaxes(j,-1,-2)@j-np.eye(3))
            values.append(np.linalg.norm(green,axis=(-2,-1)))
        v=np.concatenate(values)
        result[bone]={'samples':int(v.size),'green_strain_frobenius_mean':float(v.mean()),
            'p95':float(np.quantile(v,.95)),'max':float(v.max()),'nonfinite':int((~np.isfinite(v)).sum())}
    write(out/name/'bone_strain.json',{'step_mm':.01,'scope':'total physical transform at fixed bone voxel centers','bones':result})


def verify(out):
    plan=json.loads((out/'plan.json').read_text())
    for name,value in plan['files'].items():
        if sha(out/name)!=value:raise RuntimeError('Immutable input changed: '+name)
    manifest=json.loads((out/'manifest.json').read_text())
    suffix='' if 'mi_approx_control' in manifest['plans'] else '_cuda'
    if 'mi_approx_control'+suffix not in manifest['plans']:
        return plan
    a=manifest['plans']['mi_approx_control'+suffix]['config']
    b=manifest['plans']['mi_bone_rigidity'+suffix]['config']
    a=json.loads(json.dumps(a));a['stages'][0]['regularization']['rigidity']=b['stages'][0]['regularization']['rigidity']
    if a!=b:raise RuntimeError('Bone comparison differs beyond rigidity')
    return plan


def run(out):
    plan=verify(out)
    env=os.environ.copy();env['PYTHONPATH']=str(out/'python')+os.pathsep+env.get('PYTHONPATH','')
    env['LD_LIBRARY_PATH']=str(out/'lib')+os.pathsep+env.get('LD_LIBRARY_PATH','')
    status={'state':'running','jobs':{n:'pending' for n in plan['jobs']}}
    try:
        for name in plan['jobs']:
            d=out/name;result=d/'result.json'
            if result.exists():
                status['jobs'][name]=json.loads(result.read_text())['status']
            else:
                status['jobs'][name]='running';write(out/'status.json',status)
                argv=[plan['python'],str(out/'worker.py'),'--out',str(out),'--worker',name]
                write(d/'argv.json',argv);start=time.monotonic();exit_code=None
                with (d/'run.log').open('w') as log:
                    try:
                        child=subprocess.run(argv,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=1200)
                        exit_code=child.returncode
                        if not result.exists():write(result,{'status':'failed','exit_code':child.returncode})
                    except subprocess.TimeoutExpired:
                        exit_code=124;write(result,{'status':'timeout','wall_seconds':time.monotonic()-start})
                write(d/'execution.json',{'argv':argv,'exit_code':exit_code,'wall_seconds':time.monotonic()-start})
                status['jobs'][name]=json.loads(result.read_text())['status']
            if status['jobs'][name]=='finished' and not (d/'bone_strain.json').exists():
                with (d/'strain.log').open('w') as log:
                    child=subprocess.run([plan['python'],str(out/'runner.py'),'strain','--out',str(out),'--job',name],env=env,stdout=log,stderr=subprocess.STDOUT,timeout=120)
                if child.returncode:status['jobs'][name]='finished_QC_FAILED'
            write(out/'status.json',status)
        subprocess.run([plan['python'],str(out/'worker.py'),'--out',str(out),'--report-only'],env=env,check=True)
        with (out/'comparison.log').open('w') as log:
            subprocess.run([plan['python'],str(out/'runner.py'),'compare','--out',str(out)],env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        status['quality_gate']='WAITING_FOR_OWNER_REVIEW';status['state']='completed';status['all_jobs_executed_successfully']=all(v=='finished' for v in status['jobs'].values());write(out/'status.json',status)
        if not status['all_jobs_executed_successfully']:return 1
    except BaseException:
        status['state']='interrupted';write(out/'status.json',status);raise


def compare(out):
    import numpy as np
    import SimpleITK as sitk
    import mplus
    baseline=out/'reference'
    f=sitk.ReadImage(str(out/'fixed/image.nii.gz'))
    axes=[np.linspace(0,n-1,8) for n in f.GetSize()]
    indices=np.stack(np.meshgrid(*axes,indexing='ij'),-1).reshape(-1,3)
    points=np.asarray(f.GetOrigin())+(indices*np.asarray(f.GetSpacing()))@np.asarray(f.GetDirection()).reshape(3,3).T
    comparison={}
    jobs=json.loads((out/'plan.json').read_text())['jobs']
    pairs=[('bspline_'+metric+'_cuda','bspline_'+metric+'_cpu') for metric in ('mi','mse','ngf')]
    pairs += [(name+'_cuda',name) for name in ('mi_approx_control','mi_bone_rigidity')]
    for gpu,cpu in pairs:
        if gpu not in jobs:continue
        a=json.loads((baseline/cpu/'result.json').read_text());b=json.loads((out/gpu/'result.json').read_text())
        if b['status']!='finished':comparison[gpu]={'status':b['status']};continue
        ct=mplus.read_transform(baseline/cpu/'transform.h5');gt=mplus.read_transform(out/gpu/'transform.h5')
        delta=np.linalg.norm(ct.transform_points(points)-gt.transform_points(points),axis=1)
        comparison[gpu]={'reference':cpu,'mapping_comparison_samples':len(points),'mapping_max_difference_mm':float(delta.max()),
            'mapping_rms_difference_mm':float(np.sqrt((delta*delta).mean())),
            'mapping_parity_pass':bool(delta.max()<=1e-5),'mapping_tolerance_mm':1e-5,
            'sampled_domain_topology_pass':b['jacobian']['all_grid']['nonfinite']==0 and b['jacobian']['all_grid']['min']>0,
            'cpu_registration_seconds':a['registration_seconds'],'cuda_registration_seconds':b['registration_seconds'],
            'cpu_peak_rss_mib':a['peak_process_rss_mib'],'cuda_peak_rss_mib':b['peak_process_rss_mib'],
            'cpu_fold_fraction':a['jacobian']['all_grid']['fold_fraction'],'cuda_fold_fraction':b['jacobian']['all_grid']['fold_fraction'],
            'actual_execution':[r.get('execution') for r in b.get('optimizer_reports',[])],
            'cuda_evaluations':sum(r.get('cuda',{}).get('evaluations',0) for r in b.get('optimizer_reports',[])),
            'regularization_cuda_evaluations':sum(r.get('regularization_cuda',{}).get('evaluations',0) for r in b.get('optimizer_reports',[])),
            'dice_difference':{bone:b['forward'][bone]['dice']-a['forward'][bone]['dice'] for bone in ('acetabulum','femur')}}
    write(out/'comparison.json',comparison)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('action',choices=['prepare','run','strain','compare','verify'])
    p.add_argument('--out',type=Path,required=True);p.add_argument('--base',type=Path);p.add_argument('--native',type=Path)
    p.add_argument('--harness',type=Path);p.add_argument('--job')
    p.add_argument('--spatial-from',type=Path,help='Reuse completed CPU anatomical pair, prepare only new CUDA-prior jobs with --ngf-only')
    p.add_argument('--ngf-only',action='store_true',help='Prepare only changed-kernel NGF validation; never repeat MI/MSE/bone jobs')
    a=p.parse_args()
    if a.action=='prepare':prepare(a)
    elif a.action=='run':raise SystemExit(run(a.out.resolve()) or 0)
    elif a.action=='compare':compare(a.out.resolve())
    elif a.action=='verify':verify(a.out.resolve());print('Immutable files and applicable comparison settings verified; no registrations executed')
    else:strain(a.out.resolve(),a.job)
if __name__=='__main__':main()
