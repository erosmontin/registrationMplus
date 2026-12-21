"""One bounded paired registration on the existing 16^3 phantom; no tuning.

Explicit --execute required. Separate workers measure complete registration+warp,
RAM, sampled process VRAM and exact native owned buffers. A matching native hash
and source hash are required to resume. Completed measurements are never rerun.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time
import numpy as np
import mplus
from flow_phantom import fixture, flow
from cuda_ngf_benchmark import sample_vram


def write(p, data):
    q=p.with_suffix('.tmp');q.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n');q.replace(p)


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def config(backend):
    c={'backend':backend,'threads':1,'seed':42,'gpu':{'device':0,'memory_limit_mb':32},'stages':[{
        'transform':'bspline','grid':{'geometry':'exact_spacing','spacing_mm':12,'border_knots':1},
        'levels':[{'shrink':1,'smoothing_mm':0}],
        'metric':{'mi':{'weight':0},'mse':{'weight':1,'sampling':1},'overlap_padding_mm':2,'weight_mode':'consistent','diagnostics':True},
        'regularization':{'bending':.05,'rigidity':.01,'sample_spacing_mm':4,
            'label_weights':{'1':{'bending':1,'rigidity':10},'2':{'bending':1,'rigidity':10}}},
        'optimizer':{'iterations':40,'evaluations':80,'cost_convergence_factor':1e5,'projected_gradient_tolerance':1e-7}}]}
    if backend=='hybrid':c['stages'][0]['metric']['backends']={'mse':'cpu','regularization':'cuda'}
    return c


def worker(out,backend):
    f,m=fixture();labels=np.ones(f.array.shape,dtype=np.int16);labels[:,:,8:]=2
    prior=mplus.Image(labels,f.spacing,f.origin,f.direction)
    c=json.loads((out/(backend+'-config.json')).read_text())
    start=time.perf_counter();r=mplus.register(f,m,c,regularization_labels=prior);seconds=time.perf_counter()-start
    start=time.perf_counter();w=mplus.warp(m,r.transform,f);warp=time.perf_counter()-start
    z,y,x=np.meshgrid(*[np.arange(-11.5,12,1.)]*3,indexing='ij');p=np.stack([x,y,z],-1).reshape(-1,3)
    mapped=r.transform.transform_points(p);error=np.linalg.norm(mapped-flow(p),axis=1)
    h=.05;j=np.stack([(r.transform.transform_points(p+np.eye(3)[a]*h)-r.transform.transform_points(p-np.eye(3)[a]*h))/(2*h) for a in range(3)],-1);det=np.linalg.det(j)
    np.save(out/(backend+'-mapped.npy'),mapped);np.save(out/(backend+'-warp.npy'),w.array)
    write(out/(backend+'.json'),{'registration_s':seconds,'warp_s':warp,'registration_and_warp_s':seconds+warp,
        'peak_process_rss_bytes':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024,'mapping_mean_mm':float(error.mean()),
        'identity_mapping_mean_mm':float(np.linalg.norm(p-flow(p),axis=1).mean()),'jacobian_min':float(det.min()),'jacobian_max':float(det.max()),
        'fold_fraction':float(np.mean(det<=0)),'reports':r.reports,'config':r.config})


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);p.add_argument('--execute',action='store_true');p.add_argument('--worker',choices=['cpu','hybrid']);a=p.parse_args();out=a.out.resolve()
    if a.worker:worker(out,a.worker);return
    if not a.execute:print(json.dumps({'mode':'plan_only','cpu':config('cpu'),'hybrid':config('hybrid'),'repetitions':1},indent=2));return
    expected={'native_sha256':sha(Path(mplus._mplus.__file__)),'runner_sha256':sha(Path(__file__)),
        'fixture_sha256':sha(Path(__file__).with_name('flow_phantom.py')),'vram_sampler_sha256':sha(Path(__file__).with_name('cuda_ngf_benchmark.py')),
        'configs':{n:config(n) for n in ['cpu','hybrid']},'repetitions':1,'timeout_s_per_job':30,'memory_scope':'worker RSS incl imports/QC; sampled VRAM lower bound; exact owned buffers separate'}
    if (out/'plan.json').exists():
        if json.loads((out/'plan.json').read_text())!=expected:raise RuntimeError('changed benchmark fingerprint; use a new directory')
        for n,c in expected['configs'].items():
            if json.loads((out/(n+'-config.json')).read_text())!=c:raise RuntimeError('changed immutable config')
    else:
        out.mkdir(parents=True,exist_ok=False);write(out/'plan.json',expected)
        for n,c in expected['configs'].items():write(out/(n+'-config.json'),c)
    state={'state':'running','jobs':{n:'pending' for n in ['cpu','hybrid']}};write(out/'status.json',state)
    try:
        for n in ['cpu','hybrid']:
            if not (out/(n+'.json')).exists():
                state['jobs'][n]='running';write(out/'status.json',state)
                start=time.perf_counter();peak=0
                with (out/(n+'.log')).open('w') as log:
                    child=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),'--out',str(out),'--worker',n],stdout=log,stderr=subprocess.STDOUT)
                    while child.poll() is None:
                        peak=max(peak,sample_vram(child.pid))
                        if time.perf_counter()-start>30:child.kill();child.wait();raise RuntimeError(n+' timeout; retained log')
                        try:child.wait(timeout=.02)
                        except subprocess.TimeoutExpired:pass
                if child.returncode:raise RuntimeError(n+' failed; see log')
                r=json.loads((out/(n+'.json')).read_text());r.update(process_s=time.perf_counter()-start,sampled_process_vram_bytes=peak);write(out/(n+'.json'),r)
            state['jobs'][n]='completed';write(out/'status.json',state)
        c,g=[json.loads((out/(n+'.json')).read_text()) for n in ['cpu','hybrid']]
        delta=np.linalg.norm(np.load(out/'cpu-mapped.npy')-np.load(out/'hybrid-mapped.npy'),axis=1)
        warp=float(np.max(np.abs(np.load(out/'cpu-warp.npy')-np.load(out/'hybrid-warp.npy'))))
        gpu=g['reports'][0]['regularization_cuda'];accepted=float(delta.max())<=1e-5 and warp<=1e-6 and gpu['evaluations']>0
        write(out/'summary.json',{'cpu':c,'hybrid':g,'mapping_max_difference_mm':float(delta.max()),'warp_max_difference':warp,
            'registration_and_warp_ratio':c['registration_and_warp_s']/g['registration_and_warp_s'],'parity_pass':accepted,
            'absolute_quality_pass':all(r['mapping_mean_mm']<r['identity_mapping_mean_mm'] and r['fold_fraction']==0 for r in [c,g])})
        state.update(state='completed',parity_pass=accepted);write(out/'status.json',state)
        if not accepted:raise RuntimeError('paired parity failed; results retained')
    except BaseException:
        state['state']='failed_or_interrupted';write(out/'status.json',state);raise


if __name__=='__main__':main()
