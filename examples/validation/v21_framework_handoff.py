"""Prepare/run a frozen, resumable v2.1 framework benchmark. Prepare never registers.

Default is the existing small synthetic flow. No Oxford or Dixon registration is
launched. Cached owner patient results remain separate validation evidence.
"""
import argparse
import copy
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shlex
import signal
import shutil
import subprocess
import sys
import time


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1048576),b''):h.update(block)
    return h.hexdigest()


def write(path,value):
    temp=path.with_suffix('.tmp');temp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');temp.replace(path)


def configurations(cuda=False):
    base={'threads':1,'seed':42,'backend':'cpu','registration':{'deformation_quality':{
          'enabled':True,'reject':False,'spacing_mm':2,'maximum_fold_fraction':0,'tissues':{'1':{},'2':{}}}},
          'stages':[{'name':'test','transform':'bspline','grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
          'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1},'overlap_padding_mm':2},
          'regularization':{'bending':.05,'rigidity':.01,'sample_spacing_mm':4},
          'optimizer':{'iterations':10,'evaluations':30}}]}
    jobs={}
    for metric in ('mse','mi','nmi','ngf','nc','gd','huber','charbonnier','lncc','mind','landmark','label'):
        c=copy.deepcopy(base);m={'mi':{'weight':0},'mse':{'weight':0},'overlap_padding_mm':2}
        if metric=='landmark':m[metric]={'weight':1,'fixed_points_mm':[[-4,0,0],[4,0,0]],'moving_points_mm':[[sign*2/(math.pi/15)*math.atan(math.exp(.8*math.pi/15)*math.tan((math.pi/15)*4/2)),0,0] for sign in (-1,1)]}
        elif metric=='label':m[metric]={'weight':1,'sampling':1}
        else:m[metric]={'weight':1,'sampling':1 if metric in ('mse','huber','charbonnier') else .125}
        c['stages'][0]['metric']=m;jobs['bspline_'+metric+'_cpu']=c
    c=copy.deepcopy(jobs['bspline_ngf_cpu']);c['stages'][0]['metric']['ngf_precompute']=True;jobs['bspline_ngf_precomputed_cpu']=c
    c=copy.deepcopy(jobs['bspline_mi_cpu']);c['stages'][0]['metric']['mi_implementation']='v4';jobs['bspline_mi_v4_cpu']=c
    c=copy.deepcopy(base);c['stages'][0]['initializer']='approximate';c['stages'][0]['regularization'].update(label_image='fixed_labels.nii.gz',label_weights={'1':{'bending':1,'rigidity':10},'2':{'bending':1,'rigidity':10}});c['stages'].insert(0,{'name':'initial_similarity','transform':'similarity','initializer':'geometry','metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},'optimizer':{'iterations':5}});jobs['tissue_rigidity_cpu']=c
    for family in ('rigid','similarity','affine'):
        c=copy.deepcopy(base);c['stages']=[{'transform':family,'initializer':'geometry','metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1}},'optimizer':{'iterations':15},'levels':[{'shrink':1,'smoothing_mm':0}]}];jobs[family+'_mse_cpu']=c
    for symmetric in (False,True):
        c=copy.deepcopy(base);c['stages'][0]['transform']='svf';c['registration']['symmetric']=symmetric;c['registration']['inverse_consistency_weight']=.1 if symmetric else 0;jobs['svf_'+('symmetric' if symmetric else 'direct')]=c
    c=copy.deepcopy(base);c['registration'].update(symmetric=True,inverse_consistency_weight=.1);jobs['bspline_symmetric']=c
    c=copy.deepcopy(base);c['registration'].update(bidirectional=True,compute_inverse=True);jobs['bspline_bidirectional_inverse']=c
    c=copy.deepcopy(base);c['channels']=[{'name':'contrast','fixed':'fixed.nii.gz','moving':'moving.nii.gz','weight':.5,'metric':{'mi':{'weight':0},'lncc':{'weight':1,'sampling':.125}}}];jobs['multi_image']=c
    c=copy.deepcopy(base);c['registration']['debug']={'enabled':True,'directory':'DEBUG_DIRECTORY','maximum_frames':8,'every_iterations':5};jobs['debug_snapshots']=c
    c=copy.deepcopy(base);c['registration']['deformation_quality'].update(rollback=True,reject=True,tissues={'1':{'minimum_dice':.5},'2':{'minimum_dice':.5}});good=copy.deepcopy(c['stages'][0]);good['optimizer']['bounds_mm']=[0,1e-12];bad=copy.deepcopy(good);bad['initializer']='refine';bad['optimizer']['bounds_mm']=[5,5.000001];c['stages']=[good,bad];jobs['roi_rollback']=c
    calibration_config=copy.deepcopy(base);calibration_config['registration']['deformation_quality'].pop('tissues');jobs['calibration']={'workflow':'calibration','budget_seconds':60,'registration_config':calibration_config}
    if cuda:
        for device in ('cpu','cuda'):
            c=copy.deepcopy(base);c['backend']='hybrid';c['stages'][0]['metric']={'mi':{'weight':0},'huber':{'weight':1,'sampling':1}};c['channels']=[{'name':'mse','fixed':'fixed.nii.gz','moving':'moving.nii.gz','weight':.5,'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1},'backends':{'mse':device}}}];jobs['hybrid_multi_image_'+device]=c
        c=copy.deepcopy(jobs['bspline_ngf_precomputed_cpu']);c['backend']='cuda';c['gpu']={'memory_limit_mb':256};jobs['bspline_ngf_precomputed_cuda']=c
        c=copy.deepcopy(jobs['tissue_rigidity_cpu']);c['backend']='hybrid';c['stages'][-1]['metric']['backends']={'mse':'cpu','regularization':'cuda'};jobs['tissue_rigidity_hybrid']=c
        for metric in ('mse','mi','nmi','ngf'):
            c=copy.deepcopy(jobs['bspline_'+metric+'_cpu']);c['backend']='cuda';c['gpu']={'memory_limit_mb':256};jobs['bspline_'+metric+'_cuda']=c
    return jobs



def interoperability_configurations(cuda=False):
    """Finite affected-only protocol, not a Cartesian optimizer search."""
    old=configurations(False);base=copy.deepcopy(old['bspline_huber_cpu'])
    metric={'mi':{'weight':0},'mse':{'weight':.2,'sampling':1},
            'huber':{'weight':.4,'sampling':.125},'mind':{'weight':.4,'sampling':.125},
            'derivative_mode':'weighted_sum','weight_mode':'consistent',
            'overlap_padding_mm':2,'diagnostics':True}
    base['stages'][0]['metric']=metric
    jobs={'mixed_unbalanced_lbfgsb':copy.deepcopy(base)}
    for optimizer in ('lbfgsb','lbfgs','rsgd'):
        c=copy.deepcopy(base);c['stages'][0]['optimizer']['type']=optimizer
        c['stages'][0]['metric']['balancing']={'enabled':True,'minimum_factor':.2,'maximum_factor':5,'norm_floor':1e-10}
        jobs['mixed_fixed_'+optimizer]=c
    c=copy.deepcopy(old['similarity_mse_cpu']);c['stages'][0]['optimizer']['type']='conjugate_gradient';c['stages'][0]['metric']['diagnostics']=True;jobs['similarity_conjugate_gradient']=c
    for kind in ('nc','label'):
        c=copy.deepcopy(old['bspline_'+kind+'_cpu']);c['stages'][0]['metric'].update(spatial_derivatives='consistent',diagnostics=True);jobs[kind+'_consistent']=c
    c=copy.deepcopy(jobs['mixed_fixed_lbfgs']);c['registration'].update(symmetric=True,inverse_consistency_weight=.1);jobs['symmetric_fixed_lbfgs']=c
    c=copy.deepcopy(jobs['mixed_fixed_rsgd']);c['stages'][0]['transform']='svf';jobs['svf_fixed_rsgd']=c
    for mode in ('legacy_reference_balance','normalized_direction'):
        c=copy.deepcopy(old['bspline_mse_cpu']);c['stages'][0].pop('regularization');c['stages'][0]['metric'].update(mi={'weight':.2,'sampling':.125},mse={'weight':.8,'sampling':1},derivative_mode=mode,diagnostics=True)
        if mode=='normalized_direction':c['stages'][0]['optimizer']['type']='rsgd'
        jobs[mode]=c
    for device in (('cpu','cuda') if cuda else ('cpu',)):
        c=copy.deepcopy(jobs['mixed_fixed_lbfgsb']);c['backend']='hybrid';c['gpu']={'memory_limit_mb':256}
        c['channels']=[{'name':'mse','fixed':'fixed.nii.gz','moving':'moving.nii.gz','weight':.5,'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1},'backends':{'mse':device},'weight_mode':'consistent'}}]
        jobs['hybrid_channels_fixed_'+device]=c
    c=copy.deepcopy(base);c['registration']['deformation_quality'].pop('tissues')
    jobs['calibration_optimizer_balance']={'workflow':'calibration','budget_seconds':15,'options':{'consider_optimizers':True,'consider_balancing':True,'maximum_refinements':0},'registration_config':c}
    return jobs


INTEROP_REFERENCES={'similarity_conjugate_gradient':'similarity_mse_cpu',
                    'nc_consistent':'bspline_nc_cpu','label_consistent':'bspline_label_cpu',
                    'symmetric_fixed_lbfgs':'bspline_symmetric','svf_fixed_rsgd':'svf_direct',
                    'hybrid_channels_fixed_cpu':'hybrid_multi_image_cpu','hybrid_channels_fixed_cuda':'hybrid_multi_image_cuda'}

def computational_configurations(cuda=False):
    """New policies only; no completed corrective/RC-O job is repeated."""
    base=copy.deepcopy(configurations(False)['bspline_mi_cpu'])
    base['stages'][0]['metric'].update(mse={'weight':.25,'sampling':.125},label={'weight':.2,'sampling':.125})
    base['stages'][0]['levels']=[{'shrink':2,'smoothing_mm':1},{'shrink':1,'smoothing_mm':0}]
    jobs={'compute_reference':base}
    c=copy.deepcopy(base);c['stages'][0]['convergence']={'enabled':True};jobs['compute_monitor']=c
    c=copy.deepcopy(jobs['compute_monitor']);c['stages'][0]['convergence'].update(early_stop=True,minimum_iterations=3,patience=2);jobs['compute_motion_stop']=c
    c=copy.deepcopy(base);c['stages'][0]['metric'].update(sampler='anatomical',sampler_gradient_fraction=.25,sampler_boundary_fraction=.25,sampler_residual_fraction=.25,sampler_memory_limit_bytes=33554432);jobs['compute_anatomical']=c
    c=copy.deepcopy(jobs['compute_monitor']);c['registration']['debug']={'enabled':True,'directory':'DEBUG_DIRECTORY','maximum_frames':24,'every_iterations':2,'snapshot_inputs':True};jobs['compute_history']=c
    if cuda:
        c=copy.deepcopy(jobs['compute_anatomical']);c['backend']='hybrid';c['gpu']={'memory_limit_mb':256};c['stages'][0]['metric']['backends']={'mi':'cuda','mse':'cuda'};jobs['compute_anatomical_hybrid']=c
    return jobs


def anatomical_configurations(cuda=False):
    """Only revised ROI/automatic workflows; preserve completed protocols."""
    base=copy.deepcopy(configurations(False)['bspline_mi_cpu'])
    base['registration']['initialization']={'strategy':'auto','iterations':12}
    base['registration']['deformation_quality'].update(rollback=True,reject=True,
        reject_optimizer_failures=True,preserve_roi_quality=True)
    base['registration']['debug']={'enabled':True,'directory':'DEBUG_DIRECTORY',
        'maximum_frames':24,'every_iterations':2,'snapshot_inputs':True}
    image=copy.deepcopy(base);image['validation_without_rois']=True
    image['registration']['deformation_quality'].pop('tissues')
    image['registration']['deformation_quality']['preserve_roi_quality']=False
    auto={'workflow':'calibration','budget_seconds':60,'registration_config':{},
          'options':{'profile':'balanced','maximum_candidates':2,'maximum_refinements':1}}
    no_roi=copy.deepcopy(auto);no_roi['validation_without_rois']=True
    no_roi['options'].update(profile='fast',maximum_candidates=1)
    return {'roi_initialization_history':base,'image_fallback_history':image,
            'automatic_roi':auto,'automatic_image':no_roi}


def prepare(args):
    import SimpleITK as sitk
    import numpy as np
    from flow_phantom import fixture,flow
    if args.interop or args.computational or args.anatomical_auto:
        import mplus
        if Path(mplus._mplus.__file__).resolve().parent!=args.package.resolve():
            raise ValueError('preparation requires PYTHONPATH pointing to the supplied --package parent')
    out=args.output.resolve()
    if out.exists():raise ValueError('choose a new handoff directory')
    out.mkdir(parents=True);(out/'python/mplus').mkdir(parents=True);(out/'lib').mkdir()
    for source in args.package.glob('*'):
        if source.is_file():shutil.copy2(source,out/'python/mplus'/source.name)
    shutil.copy2(__file__,out/'runner.py');shutil.copy2(Path(__file__).with_name('flow_phantom.py'),out/'flow_phantom.py');shutil.copy2(Path(__file__).with_name('cuda_ngf_benchmark.py'),out/'cuda_ngf_benchmark.py')
    shutil.copy2(args.cli,out/'mplus')
    if args.debug_renderer:shutil.copy2(args.debug_renderer,out/'mplus-debug')
    binaries=[out/'mplus']+([out/'mplus-debug'] if args.debug_renderer else [])+list((out/'python/mplus').glob('_mplus*.so'))
    for binary in binaries:
        for line in subprocess.check_output(['ldd',str(binary)],text=True).splitlines():
            parts=line.split('=>')
            candidate=parts[1].strip().split()[0] if len(parts)==2 else line.strip().split()[0] if line.strip() else ''
            path=Path(candidate)
            if path.is_absolute() and path.is_file() and not (out/'lib'/path.name).exists():shutil.copy2(path,out/'lib'/path.name)
    fixed,moving=fixture()
    for name,image in [('fixed',fixed),('moving',moving)]:sitk.WriteImage(image.to_sitk(),str(out/(name+'.nii.gz')))
    z,y,x=np.meshgrid(*[np.linspace(-15,15,16)]*3,indexing='ij');points=np.stack([x,y,z],-1)
    def label(p):return np.where((p[...,0]+5)**2+p[...,1]**2+p[...,2]**2<36,1,np.where((p[...,0]-5)**2+(p[...,1]-2)**2+p[...,2]**2<25,2,0)).astype('int16')
    for name,p in [('fixed',flow(points)),('moving',points)]:
        image=sitk.GetImageFromArray(label(p));image.SetSpacing((2,)*3);image.SetOrigin((-15,)*3);sitk.WriteImage(image,str(out/(name+'_labels.nii.gz')))
    jobs=[]
    for name,c in (interoperability_configurations(args.cuda) if args.interop else computational_configurations(args.cuda) if args.computational else anatomical_configurations(args.cuda) if args.anatomical_auto else configurations(args.cuda)).items():
        if args.only and name not in args.only:continue
        if args.physical_inset_mm is not None:
            for stage in c.get('stages',[]):
                metric=stage.get('metric',{})
                if any(metric.get(k,{}).get('weight',0) for k in ('huber','charbonnier','lncc','mind')):metric['overlap_padding_mm']=args.physical_inset_mm
        for channel in c.get('channels',[]):
            for key in ('fixed','moving','fixed_mask','moving_mask','spatial_weights','backward_weights','fixed_labels','moving_labels'):
                if channel.get(key):channel[key]=str(out/channel[key])
        for stage in c.get('stages',[]):
            for key in ('weight_image','label_image'):
                if stage.get('regularization',{}).get(key):stage['regularization'][key]=str(out/stage['regularization'][key])
        directory=out/'jobs'/name;directory.mkdir(parents=True);
        if name in ('debug_snapshots','compute_history','roi_initialization_history','image_fallback_history'):c['registration']['debug']['directory']=str(directory/'frames')
        if args.interop or args.computational or args.anatomical_auto:
            if c.get('workflow')=='calibration':
                if not args.anatomical_auto:c['registration_config']=mplus.resolve_config(c['registration_config'],labels=True)
            else:
                without_rois=c.pop('validation_without_rois',False)
                c=mplus.resolve_config(c,labels=not without_rois)
                if without_rois:c['validation_without_rois']=True
        write(directory/'config.json',c);jobs.append({'name':name,'config':str(directory/'config.json')})
    launch=f'#!/bin/sh\nset -eu\nexport PYTHONPATH={shlex.quote(str(out/"python"))}\nexport LD_LIBRARY_PATH={shlex.quote(str(out/"lib"))}${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}\nexport OMP_NUM_THREADS=1 ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=1\nexec {shlex.quote(str(args.python.absolute()))} {shlex.quote(str(out/"runner.py"))} run --output {shlex.quote(str(out))}\n'
    (out/'run.sh').write_text(launch);(out/'run.sh').chmod(0o755)
    files={str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file()}
    revision=subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip()
    references={}
    if args.reference:
        reference=args.reference.resolve()
        for job in jobs:
            directory=reference/'jobs'/(INTEROP_REFERENCES.get(job['name'],job['name']) if args.interop else job['name'])
            references[job['name']]={str(p):sha(p) for p in (directory/'config.json',directory/'status.json',directory/'result.json',directory/'mapped.npy') if p.is_file()}
    write(out/'plan.json',{'schema':'mplus.framework-owner.v1','source_commit':revision,'files':files,'jobs':jobs,'cuda_requested':args.cuda,'job_timeout_seconds':args.job_seconds,'references':references,'documented_validation_physical_inset_mm':args.physical_inset_mm,'protocol':'metric_optimizer_interoperability' if args.interop else 'computational_efficiency' if args.computational else 'anatomical_automatic' if args.anatomical_auto else 'framework','paired_jobs':[['mixed_unbalanced_lbfgsb','mixed_fixed_lbfgsb'],['mixed_fixed_lbfgsb','mixed_fixed_lbfgs'],['mixed_fixed_lbfgsb','mixed_fixed_rsgd'],['hybrid_channels_fixed_cpu','hybrid_channels_fixed_cuda']] if args.interop else [['compute_reference','compute_monitor'],['compute_reference','compute_history'],['compute_reference','compute_motion_stop'],['compute_reference','compute_anatomical'],['compute_anatomical','compute_anatomical_hybrid']] if args.computational else [],
          'domain':'existing 16^3 analytic smooth flow; identical evaluation cube [-11.5,11.5]^3 at 1mm',
          'runtime':'one execution/config; wall includes startup; native registration includes quality checks',
          'limits':['not a tuning matrix','cached patient results not repeated','new modalities/advanced patient trajectories unvalidated','sampled VRAM owned counters are not process VRAM peak']})
    write(out/'status.json',{'status':'WAITING_FOR_OWNER_RUN','jobs':[]})
    print('Prepared only. Owner command: '+shlex.quote(str(out/'run.sh')))


def worker(out,name):
    import resource
    import numpy as np
    import SimpleITK as sitk
    import mplus
    from flow_phantom import flow
    directory=out/'jobs'/name;c=json.loads((directory/'config.json').read_text())
    f=sitk.ReadImage(str(out/'fixed.nii.gz'));m=sitk.ReadImage(str(out/'moving.nii.gz'))
    fl=sitk.ReadImage(str(out/'fixed_labels.nii.gz'));ml=sitk.ReadImage(str(out/'moving_labels.nii.gz'))
    without_rois=c.pop('validation_without_rois',False)
    guidance={} if without_rois else dict(fixed_labels=fl,moving_labels=ml)
    start=time.monotonic();calibration=None
    if c.get('workflow')=='calibration':
        configuration=copy.deepcopy(c['registration_config']);configuration['backend']='auto'
        configuration['calibration']={**configuration.get('calibration',{}),'maximum_candidates':3,**c.get('options',{})}
        calibration=mplus.calibrate(f,m,configuration,output=directory/'calibration',seconds=c['budget_seconds'],**guidance,resume=(directory/'calibration/plan.json').exists())
        write(directory/'calibration_result.json',calibration)
        if not calibration.get('selected_transform'):
            write(directory/'result.json',{'calibration':calibration,'acceptance':'no acceptable configuration; no result fabricated'})
            return
        selected=json.loads((directory/'calibration'/calibration['selected_job']/'result.json').read_text())
        from types import SimpleNamespace
        c=next(job['config'] for job in calibration['jobs'] if job['name']==calibration['selected_job'])
        r=SimpleNamespace(transform=mplus.read_transform(calibration['selected_transform']['path']),
            reports=selected['reports'],pair_report=selected['pair_report'],config=c,inverse_transform=None,backward_transform=None)
    else:r=mplus.register(f,m,c,**guidance)
    seconds=time.monotonic()-start
    z,y,x=np.meshgrid(*[np.arange(-11.5,12,1.)]*3,indexing='ij');p=np.stack([x,y,z],-1).reshape(-1,3)
    mapped=r.transform.transform_points(p);error=np.linalg.norm(mapped-flow(p),axis=1)
    determinants=mplus.jacobian_determinants(r.transform,f).array
    report={'name':name,'registration_and_qc_seconds':seconds,'peak_rss_mb':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
            'mapping_mean_mm':float(error.mean()),'mapping_rms_mm':float(np.sqrt(np.mean(error**2))),
            'jacobian_min':float(np.nanmin(determinants)),'jacobian_max':float(np.nanmax(determinants)),
            'fold_fraction':float(np.mean(determinants<=0)),'nonfinite_jacobian_fraction':float(np.mean(~np.isfinite(determinants))),'reports':r.reports,'pair_report':r.pair_report,'config':r.config}
    if calibration is not None:report['calibration']=calibration
    if json.loads((out/'plan.json').read_text()).get('protocol') in ('metric_optimizer_interoperability','computational_efficiency','anatomical_automatic'):
        warp_start=time.monotonic();warped=mplus.warp(m,r.transform,f);warped_labels=mplus.warp_labels(ml,r.transform,f)
        report['final_warp_seconds']=time.monotonic()-warp_start
        sitk.WriteImage(warped.to_sitk(),str(directory/'warped.nii.gz'));sitk.WriteImage(warped_labels.to_sitk(),str(directory/'warped_labels.nii.gz'))
        report['registration_qc_and_final_warp_seconds']=seconds+report['final_warp_seconds']
        report['peak_rss_mb']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
    if c.get('registration',{}).get('debug',{}).get('enabled'):
        history=Path(c['registration']['debug']['directory']);report['history']=json.loads((history/'index.json').read_text())
        if (out/'mplus-debug').exists():
            render_start=time.monotonic()
            try:
                subprocess.run([str(out/'mplus-debug'),str(history),'--out',str(directory/'offline_frames'),'--annotate'],check=True)
                report['offline_render_seconds']=time.monotonic()-render_start
                from mplus.animate import animate
                report['offline_animation_frames']=animate(directory/'offline_frames',str(directory/'offline.gif'))
            except Exception as error:
                report['offline_render_error']=str(error)  # retain completed registration; never repeat it for rendering
                report['offline_render_seconds']=time.monotonic()-render_start
    reverse=r.inverse_transform or r.backward_transform
    if reverse is not None:
        rt=np.linalg.norm(reverse.transform_points(mapped)-p,axis=1);report['round_trip_rms_mm']=float(np.sqrt(np.mean(rt**2)));report['round_trip_max_mm']=float(rt.max());report['round_trip_reverse_kind']='inverse' if r.inverse_transform is not None else 'independently optimized backward'
    np.save(directory/'mapped.npy',mapped);r.transform.write(str(directory/'forward.h5'))
    report['peak_rss_mb']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
    write(directory/'result.json',report)


def run(out):
    plan=json.loads((out/'plan.json').read_text())
    for path,digest in plan['files'].items():
        if sha(out/path)!=digest:raise ValueError('immutable artifact changed: '+path)
    for files in plan.get('references',{}).values():
        for path,digest in files.items():
            if sha(Path(path))!=digest:raise ValueError('cached reference changed: '+path)
    rows=[]
    for job in plan['jobs']:
        directory=out/'jobs'/job['name'];status=directory/'status.json'
        if status.exists() and json.loads(status.read_text()).get('status')=='finished':
            rows.append(json.loads(status.read_text()));continue
        if (directory/'result.json').exists() or (directory/'forward.h5').exists():
            complete=(directory/'result.json').exists()
            row={'name':job['name'],'status':'finished','returncode':0 if complete else None,'wall_seconds':None,'recovered_completed_result':complete,'retained_transform_without_report':not complete}
            write(status,row);rows.append(row);continue
        start=time.monotonic()
        peak=None;vram_warning=None;timed_out=False
        with (directory/'run.log').open('ab') as log:
            process=subprocess.Popen([sys.executable,str(out/'runner.py'),'worker','--output',str(out),'--name',job['name']],stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
            try:
                while process.poll() is None:
                    if plan.get('job_timeout_seconds',0)>0 and time.monotonic()-start>=plan['job_timeout_seconds']:
                        timed_out=True
                        try:os.killpg(process.pid,signal.SIGTERM)
                        except ProcessLookupError:pass
                        try:process.wait(timeout=3)
                        except subprocess.TimeoutExpired:
                            try:os.killpg(process.pid,signal.SIGKILL)
                            except ProcessLookupError:pass
                            process.wait()
                        break
                    if plan.get('cuda_requested') and vram_warning is None:
                        try:
                            from cuda_ngf_benchmark import sample_vram
                            measured=sample_vram(process.pid,timeout=1);peak=max(peak or 0,measured)
                        except Exception as e:vram_warning=str(e)
                    try:process.wait(timeout=.1)
                    except subprocess.TimeoutExpired:pass
            finally:
                if process.poll() is None:
                    try:os.killpg(process.pid,signal.SIGTERM)
                    except ProcessLookupError:pass
                    try:process.wait(timeout=3)
                    except subprocess.TimeoutExpired:
                        try:os.killpg(process.pid,signal.SIGKILL)
                        except ProcessLookupError:pass
                        process.wait()
        row={'name':job['name'],'status':'finished','returncode':process.returncode,'wall_seconds':time.monotonic()-start,'timed_out':timed_out,'sampled_process_vram_bytes':peak,'vram_scope':'sampled lower bound, not exact peak','vram_warning':vram_warning}
        write(status,row);rows.append(row);write(out/'status.json',{'status':'running','jobs':rows})
    import numpy as np
    summary=[]
    for row in rows:
        result=out/'jobs'/row['name']/'result.json'
        summary.append(dict(row,results=json.loads(result.read_text()) if result.exists() else None))
    parity={}
    for metric in ('mse','mi','nmi','ngf'):
        paths=[out/'jobs'/('bspline_'+metric+'_'+backend)/'mapped.npy' for backend in ('cpu','cuda')]
        if all(p.exists() for p in paths):parity[metric]={'mapping_max_mm':float(np.linalg.norm(np.load(paths[0])-np.load(paths[1]),axis=1).max())}
    paired={}
    for first,second in plan.get('paired_jobs',[]):
        paths=[out/'jobs'/name/'mapped.npy' for name in (first,second)]
        if all(p.exists() for p in paths):
            errors=np.linalg.norm(np.load(paths[0])-np.load(paths[1]),axis=1)
            paired[first+' / '+second]={'mapping_max_mm':float(errors.max()),'mapping_rms_mm':float(np.sqrt(np.mean(errors**2)))}
    comparisons={}
    fields=('registration_and_qc_seconds','mapping_rms_mm','jacobian_min','fold_fraction','peak_rss_mb','round_trip_rms_mm')
    for row in summary:
        references=plan.get('references',{}).get(row['name'],{})
        old=next((Path(p) for p in references if Path(p).name=='result.json'),None)
        status=next((Path(p) for p in references if Path(p).name=='status.json'),None)
        previous=json.loads(old.read_text()) if old else {};current=row.get('results') or {}
        pair={'previous':{k:previous.get(k) for k in fields},'current':{k:current.get(k) for k in fields},'current_returncode':row['returncode'],'timed_out':row.get('timed_out',False),'previous_returncode':json.loads(status.read_text()).get('returncode') if status else None}
        for label,result in [('previous',previous),('current',current)]:
            pair[label]['quality']=result.get('pair_report',{}).get('returned_deformation_quality',result.get('pair_report',{}).get('deformation_quality'))
            pair[label]['termination']=[r.get('stop') for r in result.get('reports',[])]
        oldconfig=next((Path(p) for p in references if Path(p).name=='config.json'),None)
        if oldconfig:
            oldsettings=json.loads(oldconfig.read_text());newsettings=json.loads((out/'jobs'/row['name']/'config.json').read_text())
            pair['configuration_before']=oldsettings;pair['configuration_after']=newsettings
            pair['documented_validation_physical_inset_mm']=plan.get('documented_validation_physical_inset_mm')
        oldmap=next((Path(p) for p in references if Path(p).name=='mapped.npy'),None);newmap=out/'jobs'/row['name']/'mapped.npy'
        if oldmap and newmap.exists():pair['mapping_change_max_mm']=float(np.linalg.norm(np.load(oldmap)-np.load(newmap),axis=1).max())
        comparisons[row['name']]=pair
    if plan.get('protocol')=='computational_efficiency':
        by_name={row['name']:row for row in summary}
        for first,second in plan.get('paired_jobs',[]):
            pair={}
            for side,name in [('reference',first),('candidate',second)]:
                row=by_name.get(name,{});result=row.get('results') or {}
                pair[side]=dict(name=name,returncode=row.get('returncode'),timed_out=row.get('timed_out'),
                    termination=[r.get('stop') for r in result.get('reports',[])],
                    deformation_quality=result.get('pair_report',{}).get('deformation_quality'),
                    configuration=result.get('config'),offline_render_error=result.get('offline_render_error'),
                    **{key:result.get(key) for key in fields})
            pair['mapping']=paired.get(first+' / '+second)
            pair['interpretation']='changed objective or stopping needs independent recovery/QC; monitor/history require trajectory parity'
            comparisons[first+' / '+second]=pair
        write(out/'comparison.json',comparisons)
    elif plan.get('protocol')=='anatomical_automatic':
        for row in summary:
            result=row.get('results') or {};pair=result.get('pair_report',{});calibration=result.get('calibration') or {}
            comparisons[row['name']].update(initialization=calibration.get('initialization',pair.get('initialization')),
                selected_job=calibration.get('selected_job'),selection_scope=calibration.get('selection_scope'),
                selected_transform=calibration.get('selected_transform'),all_attempt_quality=pair.get('deformation_quality'),
                exact_returned_quality=pair.get('returned_deformation_quality'),offline_render_error=result.get('offline_render_error'))
        write(out/'comparison.json',comparisons)
    elif plan.get('references'):write(out/'comparison.json',comparisons)
    write(out/'summary.json',{'jobs':summary,'cpu_cuda_mapping':parity,'paired_mapping_comparisons':paired,'interpretation':'process success, numerical parity and anatomical quality are separate gates; caps are not convergence'})
    if plan.get('protocol') in ('metric_optimizer_interoperability','computational_efficiency','anatomical_automatic'):
        fields=['name','returncode','timed_out','wall_seconds','registration_and_qc_seconds','mapping_rms_mm','jacobian_min','fold_fraction','peak_rss_mb','sampled_process_vram_bytes','termination']
        with (out/'summary.csv').open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
            for row in summary:
                result=row.get('results') or {};writer.writerow({key:json.dumps([x.get('stop') for x in result.get('reports',[])]) if key=='termination' else row.get(key,result.get(key)) for key in fields})
        lines=['# Affected owner validation comparison','',
               'All maps use the same known-flow evaluation region. Changed settings are explicit in comparison.json.',
               'Process completion, convergence and deformation quality are separate gates. See summary.csv and per-job logs.', '',
               '| Configuration | Exit | Mapping RMS mm | Fold fraction | Wall seconds | Peak RSS MiB |',
               '|---|---:|---:|---:|---:|---:|']
        for row in summary:
            result=row.get('results') or {};lines.append('| '+' | '.join(str(x) for x in (row['name'],row['returncode'],result.get('mapping_rms_mm'),result.get('fold_fraction'),row.get('wall_seconds'),result.get('peak_rss_mb')))+' |')
        lines+=['','Mapped comparisons: `summary.json:paired_mapping_comparisons`. Gradient norms/weights/cosines and termination: per-job result.json. GPU peak is sampled, not exact. Missing reports remain missing; no accuracy is inferred from a timeout.']
        (out/'report.md').write_text('\n'.join(lines)+'\n')
    write(out/'status.json',{'status':'completed','jobs':rows})


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=['prepare','run','worker']);p.add_argument('--output',type=Path,required=True);p.add_argument('--package',type=Path);p.add_argument('--cli',type=Path);p.add_argument('--python',type=Path,default=Path(sys.executable));p.add_argument('--cuda',action='store_true');p.add_argument('--interop',action='store_true',help='prepare only final metric/optimizer interoperability profiles');p.add_argument('--computational',action='store_true',help='new sampling/stopping/history validation only');p.add_argument('--anatomical-auto',action='store_true',help='affected ROI/fallback and bounded automatic workflow only');p.add_argument('--debug-renderer',type=Path);p.add_argument('--name');p.add_argument('--only',nargs='+');p.add_argument('--job-seconds',type=float,default=0);p.add_argument('--reference',type=Path);p.add_argument('--physical-inset-mm',type=float);a=p.parse_args()
    if sum((a.interop,a.computational,a.anatomical_auto))>1:p.error('choose one protocol')
    if (a.computational or a.anatomical_auto) and a.command=='prepare' and not a.debug_renderer:p.error('this protocol requires --debug-renderer')
    if a.job_seconds<0:p.error('--job-seconds must be nonnegative')
    if a.physical_inset_mm is not None and (not math.isfinite(a.physical_inset_mm) or a.physical_inset_mm<0):p.error('--physical-inset-mm must be finite nonnegative')
    if a.only and set(a.only)-set(interoperability_configurations(a.cuda) if a.interop else computational_configurations(a.cuda) if a.computational else anatomical_configurations(a.cuda) if a.anatomical_auto else configurations(a.cuda)):p.error('unknown --only configurations')
    if a.command=='prepare':prepare(a)
    elif a.command=='worker':worker(a.output,a.name)
    else:run(a.output)

if __name__=='__main__':main()
