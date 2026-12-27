#!/usr/bin/env python3
"""Run a checkpointed C-5/C-6 metric x optimizer registration comparison."""
from __future__ import annotations
import argparse, csv, hashlib, html, itertools, json, os, subprocess, time
from pathlib import Path
import numpy as np
import SimpleITK as sitk
from run_all_metric_tests import ALL, metric_section, read_landmarks
from make_metric_roi_report import dice, surface_scores

ROOT = Path(__file__).resolve().parent
DATA = Path('/data/MYDATA/fulldixon-images')
LINEAR = ('rsgd', 'lbfgs', 'conjugate_gradient')
SPLINE = ('rsgd', 'lbfgsb', 'lbfgs')
LEVELS = [{'shrink':4,'smoothing_mm':2.0},{'shrink':2,'smoothing_mm':1.0},{'shrink':1,'smoothing_mm':0.0}]

def save_json(path, obj):
    tmp=path.with_suffix('.tmp'); tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n'); os.replace(tmp,path)

def config_for(a, out, metric, linear, spline, landmarks):
    folder=out / f'{metric}__{linear}__{spline}'
    ms=metric_section(metric,a.sampling,landmarks)
    opt={'type':linear,'iterations':a.iterations,'scales':'physical_shift'}
    if linear == 'rsgd': opt.update(minimum_step=0.01,maximum_step=0.5)
    bo={'type':spline,'iterations':a.iterations,'evaluations':a.iterations*3}
    if spline=='rsgd': bo.update(minimum_step=0.01,maximum_step=0.5)
    cfg={'schema':'mplus.config','version':1,
         'inputs':{'fixed':str(a.fixed),'moving':str(a.moving),'fixed_labels':str(a.fixed_labels),'moving_labels':str(a.moving_labels)},
         'outputs':{'image':str(folder/'warped.nii.gz'),'labels':str(folder/'labels.nii.gz'),'transform':str(folder/'transform.h5')},
         'backend':'cpu','threads':a.threads,'seed':42,
         'registration':{'initialization':{'strategy':'roi'},
           'debug':{'enabled':True,'directory':str(folder/'history'),'maximum_frames':30,'maximum_bytes':268435456,'every_iterations':1000000,'motion_mm':1000000,'maximum_seconds':1000000,'snapshot_inputs':False},
           'deformation_quality':{'enabled':True,'reject':True,'rollback':True,'reject_optimizer_failures':True,'preserve_roi_quality':True,'continue_after_rejection':True,'roi_quality_tolerance':0.01,'minimum_jacobian':0.1,'maximum_fold_fraction':0,'maximum_mean_strain':1,'minimum_mapped_fraction':0.5,'tissues':{'1':{},'2':{}}}},
         'stages':[{'name':'similarity','transform':'similarity','initializer':'identity','levels':LEVELS,'metric':ms,'optimizer':opt},
                   {'name':'bspline_30mm','transform':'bspline','initializer':'approximate','grid':{'geometry':'exact_spacing','spacing_mm':30,'border_knots':1},'levels':LEVELS,'metric':ms,'regularization':{'bending':0.05,'folding':10},'optimizer':bo}]}
    return folder,cfg

def evaluate(folder, fixed, moving, fixed_array):
    history=folder/'history'/'index.json'
    if not history.exists(): return {}
    h=json.loads(history.read_text()); frames=h.get('frames',[])
    result={'history_status':h.get('status'),'history_warnings':h.get('warnings',[])}
    candidates=[('roi_initialization','stage_start','similarity'),('similarity_attempt','stage_end','similarity'),('bspline_attempt','stage_end','bspline_30mm'),('returned','termination','returned')]
    for name,event,stage in candidates:
        found=[f for f in frames if f.get('event')==event and f.get('stage')==stage and f.get('replayable') and f.get('transform')]
        if not found: continue
        f=found[-1]; t=sitk.ReadTransform(str(folder/'history'/f['transform']))
        w=sitk.Resample(moving,fixed,t,sitk.sitkNearestNeighbor,0,moving.GetPixelID())
        arr=sitk.GetArrayFromImage(w); entry={'transform':str(folder/'history'/f['transform']),'fingerprint':f.get('transform_fingerprint')}
        for label,part in ((1,'acetabulum'),(2,'femur')):
            entry['dice_'+part]=float(dice(fixed_array,arr,label))
            assd,hd95=surface_scores(fixed_array,arr,label,tuple(reversed(fixed.GetSpacing())))
            entry['assd_'+part+'_mm']=float(assd) if np.isfinite(assd) else None
            entry['hd95_'+part+'_mm']=float(hd95) if np.isfinite(hd95) else None
        entry['mean_dice']=(entry['dice_acetabulum']+entry['dice_femur'])/2
        result[name]=entry
    result['events']=[{'event':f.get('event'),'stage':f.get('stage'),'metadata':f.get('metadata',{})} for f in frames if 'reject' in f.get('event','') or 'rollback' in f.get('event','')]
    return result

def report(out, summary):
    cols=['metric','linear_optimizer','bspline_optimizer','status','seconds','roi_initialization','similarity_attempt','bspline_attempt','returned','details']
    def val(row,name):
        x=row.get('quality',{}).get(name,{}).get('mean_dice'); return '—' if x is None else f'{x:.3f}'
    rows=[]
    for r in summary['results']:
        detail=html.escape(r.get('reason',''))
        if r.get('config'): detail += ' <a href="'+html.escape(os.path.relpath(r['config'],out),quote=True)+'">config</a>'
        if r.get('log') and Path(r['log']).exists(): detail += ' <a href="'+html.escape(os.path.relpath(r['log'],out),quote=True)+'">log</a>'
        if r.get('overlay'): detail += ' <a href="'+html.escape(os.path.relpath(r['overlay'],out),quote=True)+'">overlay</a>'
        rows.append('<tr>'+''.join('<td>'+v+'</td>' for v in [html.escape(str(r['metric'])),html.escape(str(r['linear_optimizer'])),html.escape(str(r['bspline_optimizer'])),html.escape(str(r['status'])),html.escape(str(r.get('seconds','—'))),*[val(r,k) for k in ('roi_initialization','similarity_attempt','bspline_attempt','returned')],detail])+'</tr>')
    page='''<!doctype html><html><head><meta charset="utf-8"><title>Metric and optimizer comparison</title><style>body{font-family:system-ui;margin:2em;line-height:1.45}table{border-collapse:collapse;font-size:14px}td,th{padding:.4em;border:1px solid #ccc}th{position:sticky;top:0;background:#eee}tr:nth-child(even){background:#f7f7f7}</style></head><body><h1>Real-image metric and optimizer comparison</h1><p>C-5 fixed, C-6 moving. ROI initialization → similarity → 30 mm B-spline. The table shows mean Dice for two labels on the full fixed grid. Stage attempts can be rejected; compare with the returned map and inspect the history and logs. Scores use the same labels that guide initialization and, for label and Dice metrics, optimization: they are not independent accuracy.</p><p>ROI quality and sampled Jacobian guards are enabled; sampled checks do not guarantee topology. Iteration limits, optimizer failures, unsupported configurations, and timeouts are retained. Same settings across metrics are not necessarily optimal for any one metric. Full parameters and per-tissue surface scores are in <a href="summary.json">summary.json</a>.</p><table><thead><tr>'''+''.join('<th>'+html.escape(c)+'</th>' for c in cols)+'</tr></thead><tbody>'+''.join(rows)+'</tbody></table></body></html>'
    (out/'index.html').write_text(page)
    with (out/'summary.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(cols)
        for r in summary['results']:w.writerow([r['metric'],r['linear_optimizer'],r['bspline_optimizer'],r['status'],r.get('seconds',''),*[val(r,k) for k in ('roi_initialization','similarity_attempt','bspline_attempt','returned')],r.get('reason','')])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'real_metric_optimizer_matrix_v1')
    p.add_argument('--mplus',type=Path,default=ROOT/'build-v21-cpu-gate/bin/mplus')
    p.add_argument('--fixed',type=Path,default=DATA/'C-5/data/wo.nii');p.add_argument('--moving',type=Path,default=DATA/'C-6/data/wo.nii')
    p.add_argument('--fixed-labels',type=Path,default=DATA/'C-5/data/roi.nii.gz');p.add_argument('--moving-labels',type=Path,default=DATA/'C-6/data/roi.nii.gz')
    p.add_argument('--landmarks-json',type=Path);p.add_argument('--sampling',type=float,default=.05);p.add_argument('--iterations',type=int,default=30);p.add_argument('--threads',type=int,default=4);p.add_argument('--timeout',type=int,default=1800)
    p.add_argument('--prepare-only',action='store_true');p.add_argument('--retry-incomplete',action='store_true')
    a=p.parse_args()
    for key in ('out','mplus','fixed','moving','fixed_labels','moving_labels'):
        setattr(a,key,getattr(a,key).resolve())
    if not 0<a.sampling<=1 or min(a.iterations,a.threads,a.timeout)<1:p.error('invalid sampling, iteration, thread, or timeout value')
    for path in (a.mplus,a.fixed,a.moving,a.fixed_labels,a.moving_labels):
        if not path.is_file(): p.error(f'missing file: {path}')
    landmarks=read_landmarks(a.landmarks_json);a.out.mkdir(parents=True,exist_ok=True)
    signature={'version':1,'inputs':[str(a.fixed),str(a.moving),str(a.fixed_labels),str(a.moving_labels)],'mplus':str(a.mplus),'sampling':a.sampling,'iterations':a.iterations,'threads':a.threads,'timeout_seconds':a.timeout,'landmarks':landmarks,'grid_mm':30,'seed':42}
    path=a.out/'summary.json'
    if path.exists():
        summary=json.loads(path.read_text())
        if summary['settings']!=signature: p.error('output has different settings; choose another --out')
    else: summary={'settings':signature,'results':[]}
    old={(r['metric'],r['linear_optimizer'],r['bspline_optimizer']):r for r in summary['results']}
    plan=[]
    ordered_metrics = tuple(m for m in ALL if m not in ("gd", "nc", "mind")) + ("mind", "nc", "gd")
    for metric,linear,spline in itertools.product(ordered_metrics,LINEAR,SPLINE):
        key=(metric,linear,spline); row=old.get(key,{'metric':metric,'linear_optimizer':linear,'bspline_optimizer':spline,'status':'pending'})
        if metric=='landmark' and landmarks is None: row.update(status='skipped',reason='paired physical landmarks were not supplied')
        elif metric in ('ants_nc','joint_histogram_mi') and (linear!='rsgd' or spline!='rsgd'): row.update(status='unsupported',reason='this metric supports RSGD only')
        else:
            folder,cfg=config_for(a,a.out,metric,linear,spline,landmarks);folder.mkdir(exist_ok=True);cf=folder/'config.json'
            cfgtext=json.dumps(cfg,indent=2)+'\n'
            if cf.exists() and cf.read_text()!=cfgtext: p.error(f'configuration changed: {cf}')
            cf.write_text(cfgtext);row['config']=str(cf);row['log']=str(folder/'run.log')
            check=subprocess.run([str(a.mplus),'register','-c',str(cf),'--dry-run'],stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True)
            if check.returncode: row.update(status='invalid',reason=check.stderr.strip()[-1500:])
            elif row['status']=='running': row.update(status='interrupted',reason='previous batch ended during this job')
        plan.append(row)
    summary['results']=plan;save_json(path,summary);report(a.out,summary)
    print('Plan:',{s:sum(r['status']==s for r in plan) for s in sorted({r['status'] for r in plan})},flush=True)
    if a.prepare_only:return
    fixed=sitk.ReadImage(str(a.fixed_labels));moving=sitk.ReadImage(str(a.moving_labels));fixed_array=sitk.GetArrayFromImage(fixed)
    for r in plan:
        if r['status'] not in (('pending','interrupted','failed','timeout') if a.retry_incomplete else ('pending','interrupted')):continue
        folder=Path(r['config']).parent
        # Preserve previous attempts and never mix their history with a new registration.
        history=folder/'history'
        if history.exists():
            archive=folder/f'history_previous_{int(time.time())}';history.rename(archive)
        r.update(status='running',reason='');save_json(path,summary);report(a.out,summary)
        print('RUN',folder.name,flush=True);start=time.monotonic()
        try:
            with open(r['log'],'w') as log: proc=subprocess.run([str(a.mplus),'register','-c',r['config']],stdout=log,stderr=subprocess.STDOUT,timeout=a.timeout)
            r.update(status='completed' if proc.returncode==0 else 'failed',returncode=proc.returncode)
        except subprocess.TimeoutExpired:r.update(status='timeout',returncode=None,reason=f'exceeded {a.timeout} seconds')
        r['seconds']=round(time.monotonic()-start,2)
        r['quality_checks']=[]
        for line in Path(r['log']).read_text(errors='replace').splitlines():
            if line.lstrip().startswith('deformation_quality: '):
                try:r['quality_checks'].append(json.loads(line.split('deformation_quality: ',1)[1]))
                except json.JSONDecodeError:pass
        try:r['quality']=evaluate(folder,fixed,moving,fixed_array)
        except Exception as e:r['quality_error']=str(e)
        if r['status']=='completed':
            try:
                import matplotlib; matplotlib.use('Agg')
                import matplotlib.pyplot as plt
                img=sitk.GetArrayFromImage(sitk.ReadImage(str(a.fixed)))
                warped=sitk.GetArrayFromImage(sitk.ReadImage(str(folder/'labels.nii.gz')))
                z=int(np.argmax(np.count_nonzero(fixed_array>0,axis=(1,2))))
                fig,ax=plt.subplots(figsize=(8,8));lo,hi=np.percentile(img[z],[1,99.5]);ax.imshow(img[z],cmap='gray',vmin=lo,vmax=hi)
                for label,fc,wc in ((1,'cyan','orangered'),(2,'yellow','lime')):
                    for mask,color,style in ((fixed_array[z]==label,fc,'solid'),(warped[z]==label,wc,'dashed')):
                        if mask.any() and not mask.all():ax.contour(mask,levels=[.5],colors=[color],linestyles=style,linewidths=1)
                ax.set_title(folder.name+' | cyan/yellow fixed; orange/green warped');ax.axis('off');fig.tight_layout()
                fig.savefig(folder/'overlay.png',dpi=130);plt.close(fig);r['overlay']=str(folder/'overlay.png')
            except Exception as e:r['overlay_error']=str(e)
        save_json(path,summary);report(a.out,summary);print(r['status'].upper(),folder.name,r['seconds'],flush=True)
    print('Summary:',path,flush=True)
if __name__=='__main__':main()
