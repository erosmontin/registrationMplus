#!/usr/bin/env python3
"""Frozen owner-run C-5/C-6 comparison; prepare copies artifacts, never registers."""
import argparse, copy, hashlib, json, os, shutil, subprocess, sys, time
from pathlib import Path

def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
def write(p,j):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix('.tmp');t.write_text(json.dumps(j,indent=2,allow_nan=False)+'\n');t.replace(p)
def prepare(a):
 out=a.output.resolve()
 if out.exists():raise ValueError('choose a fresh directory')
 out.mkdir(parents=True);(out/'python/mplus').mkdir(parents=True);(out/'lib').mkdir()
 for p in a.package.glob('*'):
  if p.is_file():shutil.copy2(p,out/'python/mplus'/p.name)
 shutil.copy2(__file__,out/'runner.py');shutil.copy2(a.renderer,out/'mplus-debug');shutil.copy2(a.metrics,out/'dixon_metrics.py')
 for b in [out/'mplus-debug',*list((out/'python/mplus').glob('_mplus*.so'))]:
  for line in subprocess.check_output(['ldd',str(b)],text=True).splitlines():
   parts=line.split('=>');v=parts[1].strip().split()[0] if len(parts)==2 else line.strip().split()[0] if line.strip() else ''
   p=Path(v)
   if p.is_absolute() and p.is_file() and not (out/'lib'/p.name).exists():shutil.copy2(p,out/'lib'/p.name)
 inputs={'fixed':'/data/MYDATA/fulldixon-images/C-5/data/wo.nii','moving':'/data/MYDATA/fulldixon-images/C-6/data/wo.nii','fixed_labels':'/data/MYDATA/fulldixon-images/C-5/data/roi.nii.gz','moving_labels':'/data/MYDATA/fulldixon-images/C-6/data/roi.nii.gz'}
 for v in inputs.values():
  if not Path(v).is_file():raise ValueError('missing input '+v)
 levels=[{'shrink':4,'smoothing_mm':2},{'shrink':2,'smoothing_mm':1},{'shrink':1,'smoothing_mm':0}]
 metric={'mi':{'weight':1,'sampling':.2},'weight_mode':'consistent','spatial_derivatives':'consistent'}
 stages=[{'name':'similarity','transform':'similarity','initializer':'moments','levels':levels,'metric':metric,'optimizer':{'iterations':50}}, {'name':'bspline','transform':'bspline','initializer':'approximate','levels':levels,'grid':{'geometry':'exact_spacing','spacing_mm':30,'border_knots':1},'metric':metric,'regularization':{'bending':.05},'optimizer':{'iterations':30,'evaluations':90}}]
 quality={'enabled':True,'reject':True,'rollback':True,'minimum_jacobian':.1,'maximum_fold_fraction':0,'maximum_mean_strain':1,'minimum_mapped_fraction':.5,'reject_optimizer_failures':True}
 base={'threads':4,'seed':42,'backend':'cpu','registration':{'initialization':{'strategy':'image'},'deformation_quality':quality},'stages':stages}
 jobs={}
 for name,strategy,guided in [('image_init','image',False),('roi_init','auto',False),('roi_guided','auto',True)]:
  c=copy.deepcopy(base);c['registration']['initialization']['strategy']=strategy
  if guided:c['stages'][-1]['metric']['label']={'weight':.2,'sampling':.2};c['registration']['deformation_quality'].update(tissues={'1':{},'2':{}},preserve_roi_quality=True)
  jobs[name]={'workflow':'register','config':c,'guidance':strategy=='auto','debug':True}
 jobs['automatic_roi']={'workflow':'calibration','config':{'backend':'auto','threads':4,'calibration':{'profile':'balanced','maximum_candidates':2,'maximum_refinements':1}},'guidance':True,'seconds':900}
 for name,job in jobs.items():write(out/'configs'/f'{name}.json',job)
 files={str(p):sha(p) for p in out.rglob('*') if p.is_file()};files.update({v:sha(v) for v in inputs.values()})
 plan={'schema':'mplus.dixon-owner.v1','source_commit':subprocess.check_output(['git','rev-parse','HEAD'],text=True).strip(),'inputs':inputs,'fingerprints':files,'jobs':list(jobs),'deadline_seconds':3600,'evaluation':'original fixed grid, labels 1 acetabulum / 2 femur; guidance scores not independent validation','notes':['CPU selected conservatively; process VRAM sampled if nvidia-smi available','automatic selected probe may be coarse; no extra registration','no ground-truth mapping or global topology claim']}
 write(out/'plan.json',plan)
 script=f'''#!/bin/sh
set -eu
export PYTHONPATH={out}/python
export LD_LIBRARY_PATH={out}/lib${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}
export OMP_NUM_THREADS=4 ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS=4
exec {a.python} {out}/runner.py run --output {out}
'''
 (out/'run.sh').write_text(script);(out/'run.sh').chmod(0o755);write(out/'status.json',{'status':'WAITING_FOR_OWNER_RUN','jobs':{}})
 print(out/'run.sh')
def worker(root,name):
 import resource
 import numpy as np
 import SimpleITK as sitk
 import mplus
 from dixon_metrics import metrics,jac_summary
 plan=json.loads((root/'plan.json').read_text());job=json.loads((root/'configs'/f'{name}.json').read_text());d=root/'jobs'/name;d.mkdir(parents=True,exist_ok=True)
 paths=plan['inputs'];f=sitk.ReadImage(paths['fixed']);m=sitk.ReadImage(paths['moving']);fl=sitk.ReadImage(paths['fixed_labels']);ml=sitk.ReadImage(paths['moving_labels']);start=time.monotonic()
 c=job['config'];guidance={'fixed_labels':fl,'moving_labels':ml} if job['guidance'] else {}
 if job['workflow']=='calibration':
  report=mplus.calibrate(f,m,c,output=d/'calibration',seconds=job['seconds'],resume=(d/'calibration/plan.json').exists(),**guidance)
  if not report.get('selected_transform'):
   write(d/'result.json',{'status':'no_acceptable_configuration','calibration':report,'elapsed_seconds':time.monotonic()-start});return
  t=mplus.read_transform(report['selected_transform']['path']);pair=next(x for x in report['jobs'] if x['name']==report['selected_job']).get('pair_report',{});reports=[]
 else:
  c['registration']['debug']={'enabled':True,'directory':str(d/'history'),'snapshot_inputs':True,'maximum_frames':32,'spacing_mm':4}
  result=mplus.register(f,m,c,**guidance);t=result.transform;pair=result.pair_report;reports=result.reports;report=None;t.write(str(d/'forward.h5'))
 reg_seconds=time.monotonic()-start
 warped=mplus.warp(m,t,f);labels=mplus.warp_labels(ml,t,f);sitk.WriteImage(warped.to_sitk(),str(d/'warped.nii.gz'));sitk.WriteImage(labels.to_sitk(),str(d/'labels.nii.gz'))
 j=mplus.jacobian_determinants(t,f);sitk.WriteImage(j.to_sitk(),str(d/'jacobian.nii.gz'));arr=j.array;fixed_grid_labels=sitk.Resample(fl,f,sitk.Transform(3,sitk.sitkIdentity),sitk.sitkNearestNeighbor,0,fl.GetPixelID());fa=sitk.GetArrayViewFromImage(fixed_grid_labels)
 qc={'all':jac_summary(arr),'acetabulum':jac_summary(arr,fa==1),'femur':jac_summary(arr,fa==2)}
 result={'status':'completed','registration_seconds':reg_seconds,'total_seconds':time.monotonic()-start,'peak_rss_mib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,'roi':metrics(fixed_grid_labels,labels.to_sitk()),'jacobians':qc,'pair_report':pair,'optimizer_reports':reports,'calibration':report,'roi_evaluation':'guidance labels; not independent accuracy','history_note':'calibration probes have no optimizer history; selected map saved in calibration' if report else 'registration history'}
 write(d/'result.json',result)
 if job['workflow']=='register':
  try:
   subprocess.run([str(root/'mplus-debug'),str(d/'history'),'--out',str(d/'frames'),'--annotate'],check=True)
   from mplus.animate import animate
   result['animation_frames']=animate(d/'frames',str(d/'animation.gif'))
  except Exception as e:result['offline_render_error']=str(e)
  write(d/'result.json',result)
 else:
  try:
   from PIL import Image
   a=sitk.GetArrayViewFromImage(f);b=warped.array;k=a.shape[0]//2;lo,hi=np.percentile(a[k],[1,99]);scale=max(float(hi-lo),1e-12)
   images=[Image.fromarray(np.uint8(np.clip((x[k]-lo)*255/scale,0,255))) for x in (a,b)]
   (d/'frames').mkdir(exist_ok=True)
   for i,image in enumerate(images):image.save(d/'frames'/f'{i:04d}.bmp')
   images[0].save(d/'animation.gif',save_all=True,append_images=images[1:],duration=700,loop=0)
   result['animation_note']='offline fixed/selected-warp blink; calibration does not record trajectory frames'
  except Exception as e:result['offline_render_error']=str(e)
  write(d/'result.json',result)
def run(root):
 import fcntl
 lock=(root/'runner.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 plan=json.loads((root/'plan.json').read_text())
 for p,h in plan['fingerprints'].items():
  if not Path(p).is_file() or sha(p)!=h:raise ValueError('fingerprint mismatch: '+p)
 state=json.loads((root/'status.json').read_text());
 for name in plan['jobs']:
  if state['jobs'].get(name,{}).get('status') in ('completed','failed'):continue
  d=root/'jobs'/name;d.mkdir(parents=True,exist_ok=True);start=time.monotonic()
  # A completed result is authoritative even if interrupted before status update.
  if (d/'result.json').exists():state['jobs'][name]={'status':'completed','recovered_result':True};write(root/'status.json',state);continue
  if (d/'forward.h5').exists():
   state['jobs'][name]={'status':'failed','reason':'saved transform without complete report; retained without rerunning registration'};write(root/'status.json',state);continue
  with (d/'run.log').open('a') as log:
   p=subprocess.Popen([sys.executable,str(root/'runner.py'),'worker','--output',str(root),'--name',name],stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
   peak=None
   while p.poll() is None:
    if time.monotonic()-start>plan['deadline_seconds']:
     import signal
     os.killpg(p.pid,signal.SIGTERM)
     try:p.wait(timeout=10)
     except subprocess.TimeoutExpired:os.killpg(p.pid,signal.SIGKILL);p.wait()
     break
    try:
     lines=subprocess.check_output(['nvidia-smi','--query-compute-apps=pid,used_memory','--format=csv,noheader,nounits'],text=True,timeout=2).splitlines()
     values=[int(line.split(',')[1]) for line in lines if int(line.split(',')[0])==p.pid]
     if values:peak=max(peak or 0,*values)
    except Exception:pass
    time.sleep(1)
  state['jobs'][name]={'status':'completed' if p.returncode==0 and (d/'result.json').exists() else 'failed','returncode':p.returncode,'wall_seconds':time.monotonic()-start,'sampled_process_vram_mib':peak,'vram_scope':'sampled process lower bound; null means unavailable or no GPU context'};write(root/'status.json',state)
 rows=[]
 for name in plan['jobs']:
  p=root/'jobs'/name/'result.json';rows.append({'name':name,'execution':state['jobs'].get(name),'result':json.loads(p.read_text()) if p.exists() else None})
 write(root/'comparison.json',{'rows':rows,'interpretation':plan['evaluation'],'notes':plan['notes']})
 import csv
 with (root/'comparison.csv').open('w',newline='') as stream:
  cols=['name','status','registration_seconds','total_seconds','peak_rss_mib','sampled_process_vram_mib','acetabulum_dice','femur_dice','acetabulum_assd_mm','femur_assd_mm','acetabulum_hd95_mm','femur_hd95_mm','jacobian_min','fold_fraction']
  writer=csv.DictWriter(stream,fieldnames=cols);writer.writeheader()
  for row in rows:
   v=row['result'] or {};roi=v.get('roi',{});jac=v.get('jacobians',{}).get('all',{});ex=row['execution'] or {}
   writer.writerow({'name':row['name'],'status':v.get('status',ex.get('status')),'registration_seconds':v.get('registration_seconds'),'total_seconds':v.get('total_seconds'),'peak_rss_mib':v.get('peak_rss_mib'),'sampled_process_vram_mib':ex.get('sampled_process_vram_mib'),'acetabulum_dice':roi.get('acetabulum',{}).get('dice'),'femur_dice':roi.get('femur',{}).get('dice'),'acetabulum_assd_mm':roi.get('acetabulum',{}).get('assd_mm'),'femur_assd_mm':roi.get('femur',{}).get('assd_mm'),'acetabulum_hd95_mm':roi.get('acetabulum',{}).get('hd95_mm'),'femur_hd95_mm':roi.get('femur',{}).get('hd95_mm'),'jacobian_min':jac.get('min'),'fold_fraction':jac.get('fold_fraction')})
 state['status']='completed';write(root/'status.json',state)
def main():
 p=argparse.ArgumentParser();p.add_argument('command',choices=['prepare','run','worker']);p.add_argument('--output',type=Path,required=True);p.add_argument('--package',type=Path);p.add_argument('--renderer',type=Path);p.add_argument('--metrics',type=Path);p.add_argument('--python',type=Path,default=Path(sys.executable));p.add_argument('--name');a=p.parse_args()
 if a.command=='prepare':prepare(a)
 elif a.command=='run':run(a.output.resolve())
 else:worker(a.output.resolve(),a.name)
if __name__=='__main__':main()
