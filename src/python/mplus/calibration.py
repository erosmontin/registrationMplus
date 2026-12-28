"""Bounded native registration calibration; every long run is owner initiated.

python -m mplus.calibration FIXED MOVING --output RUN --seconds 120 [--config JSON] [--resume]
"""
import argparse
import copy
import hashlib
import json
import math
import os
import re
from pathlib import Path
import signal
import subprocess
import sys
import time


def _json(path, value):
    path = Path(path)
    temp = path.with_suffix(path.suffix + '.tmp')
    def explicit_unknown(item):
        if isinstance(item, float) and not math.isfinite(item): return None
        if isinstance(item, dict): return {key:explicit_unknown(v) for key,v in item.items()}
        if isinstance(item, (list,tuple)): return [explicit_unknown(v) for v in item]
        return item
    temp.write_text(json.dumps(explicit_unknown(value), indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def _hash(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def _fingerprint():
    from . import _mplus
    return {'native_sha256': _hash(_mplus.__file__), 'workflow_sha256': _hash(__file__),
            'wrapper_sha256': _hash(Path(__file__).with_name('__init__.py')),
            'dataset_sha256': _hash(Path(__file__).with_name('dataset.py')),
            'automatic_sha256': _hash(Path(__file__).with_name('workflow.py')),
            'cli_sha256': _hash(Path(__file__).with_name('cli.py'))}


def _merge_configuration(defaults, overrides):
    out=copy.deepcopy(defaults)
    for key,value in overrides.items():
        out[key]=_merge_configuration(out.get(key,{}) if isinstance(out.get(key),dict) else {},value) if isinstance(value,dict) else copy.deepcopy(value)
    return out


def _automatic_configuration(configuration, profile=None):
    from . import _mplus
    c=copy.deepcopy(configuration);options=c.get('calibration',{})
    strategy=c.get('registration',{}).get('initialization',{})
    strategy=strategy if isinstance(strategy,str) else strategy.get('strategy')
    automatic=options.get('automatic',not ('stages' in c or 'preset' in c or strategy=='legacy'))
    if automatic:
        chosen=profile or options.get('profile','balanced')
        defaults=json.loads(_mplus.calibration_defaults(chosen))
        c=_merge_configuration(defaults,c)
        c.setdefault('calibration',{})['profile']=chosen
        c['calibration']['automatic']=True
    elif profile is not None:
        raise ValueError('profile conflicts with explicit expert stages; use calibration.automatic=true to opt into profiles')
    return c


def _roi_criteria(configuration, labels, preserve=False):
    quality=configuration['registration']['deformation_quality']
    for label in labels:
        quality['tissues'].setdefault(str(int(label)),{'minimum_dice':.1,'maximum_hd95_mm':30,'maximum_assd_mm':10,
            'minimum_volume_ratio':.5,'maximum_volume_ratio':2,'maximum_shape_change':.5,
            'minimum_jacobian':.1,'maximum_fold_fraction':0,'maximum_mean_strain':1})
    if preserve and labels:quality['preserve_roi_quality']=True


def _explicit_primary_guidance(configuration):
    q=configuration.get('registration',{}).get('deformation_quality',{})
    if q.get('tissues') or q.get('maximum_bone_compressed_fraction',1)<1 or q.get('maximum_bone_mean_strain',1e30)<1e30:return True
    for stage in configuration.get('stages',[])+configuration.get('backward_stages',[]):
        metric=stage.get('metric',{});term=metric.get('label',{})
        dice=metric.get('dice',{})
        if (term.get('weight',0) or
                dice.get('weight',0) or
                (metric.get('sampler')=='anatomical' and metric.get('sampler_boundary_fraction',0))):
            return True
    return False


def _optimizer_failures(reports):
    """Shared native classification; a cap is not failure or convergence."""
    from . import _mplus
    return [str(r.get('stop','')) for r in reports
            if not r.get('checkpoint_rejected',False) and _mplus.optimizer_failed(str(r.get('stop','')))]


def _mapping_probes(transform, reference, maximum=512):
    """Sample the same flattened grid sites without allocating a dense field."""
    import numpy as np
    size = tuple(reference.GetSize())  # ITK x, y, z; flattened arrays are z, y, x.
    count = math.prod(size)
    if count < 1 or maximum < 1:
        raise ValueError('mapping probes require a nonempty reference and positive count')
    indices = np.arange(0, count, max(1, math.ceil(count / maximum)), dtype=np.int64)
    xyz = np.column_stack((indices % size[0], (indices // size[0]) % size[1],
                           indices // (size[0] * size[1])))
    direction = np.asarray(reference.GetDirection()).reshape(3, 3)
    points = np.ascontiguousarray((xyz * reference.GetSpacing()) @ direction.T + reference.GetOrigin())
    # The previous dense DisplacementField export stores float components and
    # exposes them as doubles. Preserve that rounding in saved parity probes.
    return (transform.transform_points(points) - points).astype(np.float32).astype(np.float64)


def _worker(path):
    expected=os.environ.get('MPLUS_CALIBRATION_PARENT_PID')
    if expected and sys.platform.startswith('linux'):
        import ctypes
        ctypes.CDLL(None).prctl(1,signal.SIGKILL)
        if os.getppid()!=int(expected): raise RuntimeError('calibration coordinator disappeared')
    import resource
    import numpy as np
    import SimpleITK as sitk
    from . import register, warp, Image, _mplus
    job = json.loads(Path(path).read_text())
    if job['fingerprint'] != _fingerprint():
        raise RuntimeError('calibration build/workflow fingerprint changed')
    for item in job['inputs'].values():
        if _hash(item['path']) != item['sha256']:
            raise RuntimeError('calibration input changed')
    read = lambda key: sitk.ReadImage(job['inputs'][key]['path'])
    fixed, moving = read('fixed'), read('moving')
    kw = {}
    if 'fixed_labels' in job['inputs']:
        kw = {'fixed_labels': read('fixed_labels'), 'moving_labels': read('moving_labels')}
    if job.get('workflow')=='initialization':
        from . import _image, _intensity, _labels, read_transform
        f,m=_image(fixed),_image(moving);configuration=copy.deepcopy(job['config']);explicit=configuration.get('inputs',{}).get('initial_transform')
        configuration['inputs']={}
        if explicit:configuration.setdefault('registration',{})['initialization']={'strategy':'image'}
        arguments={}
        if kw:
            fl,ml=_image(kw['fixed_labels']),_image(kw['moving_labels']);arguments=dict(fixed_labels=_labels(fl),fixed_labels_geometry=fl.geometry,moving_labels=_labels(ml),moving_labels_geometry=ml.geometry)
        start=time.monotonic()
        transform,metadata,a,b=_mplus._initialize(_intensity(f),f.geometry,_intensity(m),m.geometry,json.dumps(configuration),**arguments)
        metadata=json.loads(metadata)
        if explicit:
            transform=read_transform(explicit);metadata.update(selected='explicit_transform',transform={'reference':explicit,'sha256':_hash(explicit)},reason='explicit initial transform takes precedence')
        artifact=Path(job['result']).with_suffix('.h5');transform.write(str(artifact))
        normalized={}
        if metadata['guidance_usable']:
            for name,array,geometry in [('fixed_labels',a,f.geometry),('moving_labels',b,m.geometry)]:
                path=Path(job['result']).parent/(name+'.nii.gz');sitk.WriteImage(Image(array,*geometry).to_sitk(),str(path));normalized[name]={'path':str(path),'sha256':_hash(path)}
        _json(job['result'],dict(initialization=metadata,transform={'path':str(artifact),'sha256':_hash(artifact)},guidance=normalized,elapsed_seconds=time.monotonic()-start,peak_rss_mb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,fingerprint=_fingerprint(),finished_wall_utc=time.time()))
        return
    start = time.monotonic()
    r = register(fixed, moving, job['config'], **kw)
    # Common physical evaluation grid for all candidates/phases; anti-alias first.
    factors = [max(1, round(4 / s)) for s in fixed.GetSpacing()]
    evaluation = sitk.Shrink(sitk.DiscreteGaussian(fixed, 4.), factors)
    source = sitk.DiscreteGaussian(moving, 4.)
    a = sitk.GetArrayFromImage(evaluation).astype(float)
    b = warp(source, r.transform, evaluation).array.astype(float)
    valid = np.isfinite(a) & np.isfinite(b)
    a, b = a[valid], b[valid]
    a, b = a - a.mean(), b - b.mean()
    denominator = float(np.sum(a*a) * np.sum(b*b))
    image_score = float(np.sum(a*b)**2 / denominator) if denominator > 0 else 0.
    checks = r.pair_report.get('returned_deformation_quality', r.pair_report.get('deformation_quality', []))
    acceptable = bool(checks) and all(q['accepted'] for q in checks)
    failures=_optimizer_failures(r.reports+r.pair_report.get('backward_reports',[]))
    acceptable=acceptable and not failures
    tissues = [t for q in checks for t in q.get('tissues', {}).values() if t['defined']]
    domain_strain = max([q['domain']['mean_green_strain_frobenius'] for q in checks] or [0])
    probes = _mapping_probes(r.transform, evaluation)
    report = {'optimizer_failures':failures,'mapping_probe_mm':probes.tolist(), 'acceptable': acceptable, 'fold_fraction':max([q['domain']['fold_fraction'] for q in checks] or [1]),
              'minimum_jacobian':min([q['domain']['minimum_jacobian'] for q in checks if q['domain']['minimum_jacobian'] is not None] or [0]), 'image_score': image_score, 'strain': domain_strain,
              'roi_measures_available': bool(tissues), 'reports': r.reports, 'pair_report': r.pair_report,
              'elapsed_seconds': time.monotonic()-start, 'peak_rss_mb': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,
              'initialization':job.get('initialization'), 'fingerprint': _fingerprint(), 'evaluation': 'common physical ~4mm anti-aliased fixed grid, squared NCC proxy'}
    if not tissues and denominator<=0:
        report['acceptable']=False
        report['rejection']='no defined image-quality proxy and no ROI measures'
    if tissues:
        report.update(overlap_score=float(np.mean([t['dice'] for t in tissues])),
                      assd_mm=float(np.mean([t['assd_mm'] for t in tissues])),
                      shape_change=float(np.mean([t['normalized_shape_change'] for t in tissues])),
                      log_volume_ratio=float(np.mean([abs(math.log(max(t['volume_ratio_warped_to_native_moving'],1e-30))) for t in tissues])))
    returned = r.pair_report.get('returned_deformation_quality', [])
    def deformable(reports, direction):
        attempted = [item for item in reports if not item.get('checkpoint_rejected')]
        checkpoint = next((q.get('checkpoint', '') for q in returned if q.get('direction') == direction), '')
        return bool(attempted and any(attempted[-1].get('coefficient_size', [])) and checkpoint != 'initialization')
    directional = {'forward': deformable(r.reports, 'forward')}
    if r.backward_transform is not None:
        directional['backward'] = deformable(r.pair_report.get('backward_reports', []), 'backward')
        reverse_grid = sitk.Shrink(sitk.DiscreteGaussian(moving, 4.), [max(1, round(4/s)) for s in moving.GetSpacing()])
        report['backward_mapping_probe_mm'] = _mapping_probes(r.backward_transform, reverse_grid).tolist()
    report['returned_directional_deformable'] = directional
    # Kernel statistics, rather than a requested backend name, establish that
    # this measured probe actually performed accelerated objective work.
    report['gpu_objective_executed'] = any(
        item.get(component, {}).get('evaluations', 0) > 0
        and item.get(component, {}).get('peak_owned_bytes', 0) > 0
        for item in r.reports+r.pair_report.get('backward_reports', [])
        for component in ('cuda', 'regularization_cuda'))
    report['returned_deformable'] = all(directional.values())
    report['fallback_only'] = not report['returned_deformable'] and any(s.get('transform') in ('bspline','svf') for s in job['config'].get('stages', [])+job['config'].get('backward_stages', []))
    if job.get('evaluation_labels'):
        from . import assess_transform
        criteria = {'enabled': True, 'reject': False,
                    'tissues': {str(label): {} for label in job['evaluation_labels']}}
        report['independent_roi_quality'] = assess_transform(r.transform, fixed, moving,
            fixed_labels=read('evaluation_fixed_labels'), moving_labels=read('evaluation_moving_labels'), settings=criteria)
        if r.backward_transform is not None:
            report['independent_backward_roi_quality'] = assess_transform(r.backward_transform, moving, fixed,
                fixed_labels=read('evaluation_moving_labels'), moving_labels=read('evaluation_fixed_labels'), settings=criteria)
        report['evaluation_scope'] = 'Explicit separate evaluation ROIs; subject independence depends on manifest grouping'
    artifact = Path(job['result']).with_suffix('.h5')
    r.transform.write(str(artifact))
    report['transform'] = {'path': str(artifact), 'sha256': _hash(artifact)}
    for name, transform in [('backward_transform', r.backward_transform), ('inverse_transform', r.inverse_transform)]:
        if transform is not None:
            path = artifact.with_name(artifact.stem+'_'+name+'.h5');transform.write(str(path))
            report[name] = {'path': str(path), 'sha256': _hash(path)}
    report['elapsed_seconds'] = time.monotonic()-start
    report['peak_rss_mb'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024
    report['finished_wall_utc']=time.time()
    _json(job['result'], report)


def _execute(job_path, deadline, memory_mb, state, state_path):
    """Owner-run worker watchdog; never used to poll an external owner batch."""
    log = Path(job_path).with_suffix('.log')
    with log.open('ab') as stream:
        process = subprocess.Popen([sys.executable, '-m', 'mplus.calibration', '--worker', str(job_path)],
                                   stdout=stream, stderr=subprocess.STDOUT, start_new_session=True,
                                   env=dict(os.environ,MPLUS_CALIBRATION_PARENT_PID=str(os.getpid())))
        started=time.monotonic();before=state.get('consumed_seconds',0);last_heartbeat=started
        state['running'] = {'pid': process.pid, 'job': str(job_path), 'started_wall_utc':time.time(),'consumed_before_job':before}
        _json(state_path, state)
        peak, reason = 0., None
        while process.poll() is None:
            try:
                for line in Path(f'/proc/{process.pid}/status').read_text().splitlines():
                    if line.startswith('VmRSS:'): peak = max(peak, float(line.split()[1])/1024)
            except FileNotFoundError:
                pass
            if time.monotonic() >= deadline: reason = 'time_budget_exhausted'
            if memory_mb and peak > memory_mb: reason = 'memory_budget_exceeded'
            if reason:
                try: os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError: pass
                break
            if time.monotonic()-last_heartbeat>=1:
                state['consumed_seconds']=before+time.monotonic()-started
                _json(state_path,state)
                last_heartbeat=time.monotonic()
            time.sleep(min(.05, max(0, deadline-time.monotonic())))
        process.wait()
    state.pop('running', None)
    return {'returncode': process.returncode, 'rejection': reason, 'sampled_peak_rss_mb': peak, 'log': str(log)}


def _calibrate_locked(fixed, moving, config=None, *, output, seconds=None, fixed_labels=None,
              moving_labels=None, resume=False, profile=None, _begin=None, _evaluation=None):
    """Return a report and reusable settings using a bounded native candidate plan.

    Calibration requires optional SimpleITK. Output and inputs are immutable per run;
    subprocess deadlines include initialization, optimization and quality evaluation.
    Setup/cleanup I/O can overrun the total budget and is reported separately.
    """
    import fcntl
    import numpy as np
    import SimpleITK as sitk
    from . import _mplus, _config_dict, _image
    begin = time.monotonic() if _begin is None else _begin
    root = Path(output).resolve()
    root.mkdir(parents=True, exist_ok=True)
    original_configuration=_config_dict(config)
    explicit_guidance=_explicit_primary_guidance(original_configuration)
    c = _automatic_configuration(original_configuration,profile)
    initialization = c.get('registration', {}).get('initialization', 'legacy')
    strategy = initialization if isinstance(initialization, str) else initialization.get('strategy', 'legacy')
    if c.get('inputs', {}).get('initial_landmarks') and strategy != 'legacy':
        raise ValueError('Calibration initializer probes do not support initial_landmarks; '
                         'use an expert configuration with registration.initialization.strategy="legacy".')
    if fixed_labels is None and moving_labels is None:
        fixed_labels=c.get('inputs',{}).get('fixed_labels') or None
        moving_labels=c.get('inputs',{}).get('moving_labels') or None
    options = c.pop('calibration', {})
    for key, minimum, maximum in (('maximum_candidates', 1, 3), ('maximum_refinements', 0, 1)):
        if key in options and (type(options[key]) is not int or not minimum <= options[key] <= maximum):
            raise ValueError(f'{key} must be an integer in [{minimum}, {maximum}]')
    budget = float(seconds if seconds is not None else options.get('budget_seconds', 60))
    if not math.isfinite(budget) or budget <= 0: raise ValueError('seconds must be finite and positive')
    native_limits=c.get('registration',{}).get('budget') or {}
    if native_limits.get('enabled') and native_limits.get('maximum_seconds',0)>0:
        budget=min(budget,float(native_limits['maximum_seconds']))

    if (fixed_labels is None) != (moving_labels is None): raise ValueError('corresponding labels required')
    def signature(value):
        if value is None: return None
        if isinstance(value,(str,os.PathLike)):
            path=str(Path(value).resolve())
            return {'path':path,'sha256':_hash(path)}
        image=_image(value)
        return {'sha256':hashlib.sha256(memoryview(np.ascontiguousarray(image.array))).hexdigest(),
                'shape':list(image.array.shape),'spacing':list(image.spacing),
                'origin':list(image.origin),'direction':list(image.direction)}
    assets={}
    def scan(value):
        if isinstance(value,dict):
            for key,item in value.items():
                if key in ('initial_transform','initial_landmarks','weight_image','label_image','fixed','moving','fixed_mask','moving_mask','spatial_weights','backward_weights','fixed_labels','moving_labels') and isinstance(item,str) and item and Path(item).is_file():
                    assets[str(Path(item).resolve())]=_hash(item)
                else: scan(item)
        elif isinstance(value,list):
            for item in value: scan(item)
    scan(c)
    request = {'config': c, 'budget': budget, 'options': options, 'fingerprint': _fingerprint(),
               'source_inputs':[signature(v) for v in (fixed,moving,fixed_labels,moving_labels)],'assets':assets,
               'evaluation': {k: signature(v) if k != 'labels' else v for k,v in (_evaluation or {}).items()}}
    state_path, plan_path = root/'status.json', root/'plan.json'
    if plan_path.exists():
        if not resume: raise ValueError('output already contains a plan; use resume=True')
        plan = json.loads(plan_path.read_text())
        if plan['request'] != request: raise ValueError('immutable calibration request/build changed')
        state = json.loads(state_path.read_text())
        running = state.get('running')
        if state.get('status') in ('completed','no_acceptable_configuration'):
            initialization=state.get('initialization') or {}
            artifacts=([initialization['transform']]+list(initialization.get('guidance',{}).values())) if initialization.get('transform') else []
            if state.get('selected_transform'):artifacts.append(state['selected_transform'])
            for name in ('selected_backward_transform', 'selected_inverse_transform'):
                if state.get(name):artifacts.append(state[name])
            if state.get('selected_config_sha256'):artifacts.append({'path':state['selected_config'],'sha256':state['selected_config_sha256']})
            for artifact in artifacts:
                if _hash(artifact['path'])!=artifact['sha256']:raise ValueError('immutable selected/initialization artifact changed')
            return state
        if running:
            cmd = Path(f"/proc/{running['pid']}/cmdline")
            if cmd.exists() and running['job'].encode() in cmd.read_bytes(): raise RuntimeError('calibration worker is still running')
            state['interrupted']=state.pop('running')
            state['consumed_seconds']=min(budget,state.get('consumed_seconds',0)+1)
    else:
        hardware = json.loads(_mplus.calibration_hardware(int(c.get('gpu', {}).get('device', 0))))
        hardware['has_rois'] = fixed_labels is not None
        native_plan = json.loads(_mplus.calibration_plan(json.dumps(dict(c,calibration=options)), budget,
            float(options.get('memory_limit_mb', 0)), int(options.get('maximum_candidates', 2)),
            int(options.get('maximum_refinements', 1)), json.dumps(hardware),
            bool(options.get('consider_optimizers',False)),bool(options.get('consider_balancing',False)),
            bool(options.get('consider_sampling',False)),bool(options.get('consider_stopping',False))))
        inputs = {'asset_'+str(i):{'path':path,'sha256':digest} for i,(path,digest) in enumerate(assets.items())}
        for key, value in [('fixed',fixed),('moving',moving),('fixed_labels',fixed_labels),('moving_labels',moving_labels)]:
            if value is None: continue
            image = sitk.ReadImage(str(value)) if isinstance(value,(str,os.PathLike)) else _image(value).to_sitk()
            path = root/(key+'.nii.gz')
            sitk.WriteImage(image, str(path))
            inputs[key] = {'path':str(path), 'sha256':_hash(path)}
        for candidate in native_plan['candidates']:
            for phase in ('screen','refine'):
                generated=candidate[phase]
                generated['outputs']={}
                generated.setdefault('inputs',{}).update({key:inputs[key]['path'] for key in ('fixed','moving','fixed_labels','moving_labels') if key in inputs})
        for key, value in (_evaluation or {}).items():
            if key != 'labels':
                inputs[key] = {'path': str(Path(value).resolve()), 'sha256': _hash(value)}
        initialization=native_plan['candidates'][0]['screen']['registration'].get('initialization',{})
        initialization=initialization if isinstance(initialization,str) else initialization.get('strategy','legacy')
        if fixed_labels is not None and initialization=='legacy':
            labels = sitk.GetArrayFromImage(sitk.ReadImage(inputs['fixed_labels']['path']))
            moving_roi = sitk.GetArrayFromImage(sitk.ReadImage(inputs['moving_labels']['path']))
            tissue_ids = sorted(set(np.unique(labels).tolist()+np.unique(moving_roi).tolist())-{0})
            if not tissue_ids: raise ValueError('corresponding ROIs contain no nonzero labels')
            for candidate in native_plan['candidates']:
                for phase in ('screen','refine'):
                    _roi_criteria(candidate[phase],tissue_ids)
        plan = {'request':request, 'native':native_plan, 'inputs':inputs,'initialization_required':initialization!='legacy','explicit_primary_guidance':explicit_guidance,
                'roi_policy':'owner criteria if supplied; otherwise explicit permissive screening heuristics, not clinical cutoffs'}
        _json(plan_path,plan)
        state = {'status':'running','consumed_seconds':0,'jobs':[]}
    deadline = begin + max(0, budget-state['consumed_seconds'])
    old_consumed = state['consumed_seconds']
    runtime_inputs=copy.deepcopy(plan['inputs'])
    initialization_report=None
    if plan.get('initialization_required'):
        init_root=root/'initialization';init_root.mkdir(exist_ok=True)
        result_path=init_root/'result.json';job_path=init_root/'job.json'
        configuration=copy.deepcopy(plan['native']['candidates'][0]['screen'])
        job={'workflow':'initialization','config':configuration,'inputs':plan['inputs'],'result':str(result_path),'fingerprint':request['fingerprint']}
        if job_path.exists() and json.loads(job_path.read_text())!=job:raise ValueError('immutable initialization request changed')
        _json(job_path,job)
        execution=state.get('initialization_execution')
        if result_path.exists():
            initialization_report=json.loads(result_path.read_text())
            if initialization_report.get('fingerprint')!=request['fingerprint']:raise ValueError('initializer fingerprint changed')
            execution=execution or {'returncode':0,'rejection':None,'recovered_completed_initializer':True}
        elif not execution:
            state['consumed_seconds']=old_consumed+time.monotonic()-begin
            if result_path.with_suffix('.h5').exists():execution={'returncode':None,'rejection':'orphan initializer transform retained; probe not repeated'}
            elif time.monotonic()>=deadline:execution={'returncode':None,'rejection':'time budget exhausted before initializer'}
            else:execution=_execute(job_path,deadline,plan['native']['memory_limit_mb'],state,state_path)
            if result_path.exists():initialization_report=json.loads(result_path.read_text())
        state['initialization_execution']=execution
        state['initialization']=initialization_report
        state['consumed_seconds']=old_consumed+time.monotonic()-begin
        _json(state_path,state)
        failure=execution.get('rejection') or (None if execution.get('returncode')==0 and initialization_report else 'initialization did not complete')
        if not failure:
            artifacts=[initialization_report['transform']]+list(initialization_report['guidance'].values())
            for item in artifacts:
                if _hash(item['path'])!=item['sha256']:raise ValueError('immutable initializer artifact changed')
            if initialization_report['initialization']['guidance_usable']:
                runtime_inputs.update(initialization_report['guidance'])
            else:
                if plan['explicit_primary_guidance']:failure='unusable ROIs required by explicit metric/quality criteria'
                runtime_inputs.pop('fixed_labels',None);runtime_inputs.pop('moving_labels',None)
            runtime_inputs['asset_initializer']=initialization_report['transform']
        if failure:
            state.update(status='no_acceptable_configuration',selected_job=None,rejection=failure,budget_seconds=budget)
            _json(state_path,state);_json(root/'quality_report.json',state);return state
    completed = {j['name']:j for j in state['jobs']}
    def validate_saved_transform(result):
        artifact = result.get('transform')
        if (not artifact or not Path(artifact['path']).is_file() or
                _hash(artifact['path']) != artifact['sha256']):
            raise ValueError('immutable accepted registration transform changed or missing')
        for name in ('backward_transform', 'inverse_transform'):
            if name in result and _hash(result[name]['path']) != result[name]['sha256']:
                raise ValueError('immutable accepted directional transform changed')

    def run(name, configuration):
        if name in completed:
            if completed[name].get('acceptable'):
                validate_saved_transform(completed[name])
            return completed[name]
        job_dir = root/name
        job_dir.mkdir(exist_ok=True)
        result_path,job_path = job_dir/'result.json',job_dir/'job.json'
        if time.monotonic() >= deadline and not result_path.exists() and not result_path.with_suffix('.h5').exists(): return None
        configuration=copy.deepcopy(configuration)
        if initialization_report:
            configuration.setdefault('inputs',{})['initial_transform']=initialization_report['transform']['path']
            configuration['registration']['initialization']=dict(configuration['registration'].get('initialization',{}), strategy='legacy')  # frozen global initializer reused; ROI seed depends on subsequent linear map
            for key in ('fixed_labels','moving_labels'):
                if key in runtime_inputs:configuration['inputs'][key]=runtime_inputs[key]['path']
                else:configuration['inputs'].pop(key,None)
            if initialization_report['initialization']['guidance_usable']:
                labels=sitk.GetArrayFromImage(sitk.ReadImage(runtime_inputs['fixed_labels']['path']))
                tissue_ids=sorted(set(np.unique(labels).tolist())-{0})
                _roi_criteria(configuration,tissue_ids,preserve=configuration['registration']['deformation_quality'].get('rollback',False))
        job = {'config':configuration,'inputs':runtime_inputs,'result':str(result_path),'fingerprint':request['fingerprint'],'initialization':initialization_report}
        if _evaluation: job['evaluation_labels'] = _evaluation['labels']
        if job_path.exists() and json.loads(job_path.read_text()) != job: raise ValueError('immutable job config changed')
        _json(job_path,job)
        state['consumed_seconds']=old_consumed+time.monotonic()-begin
        if name in ('cuda_probe_screen','hybrid_probe_screen') and not completed.get('requested_screen',{}).get('acceptable'):
            execution={'returncode':None,'rejection':'CPU reference failed quality; CUDA probe not launched','sampled_peak_rss_mb':0,'log':None,'skipped':True}
        elif result_path.exists():
            recovered=json.loads(result_path.read_text())
            if recovered.get('fingerprint')!=request['fingerprint']: raise ValueError('saved job result fingerprint changed')
            execution={'returncode':0,'rejection':None,'sampled_peak_rss_mb':recovered.get('peak_rss_mb',0),'log':str(job_path.with_suffix('.log')),'recovered_completed_worker':True}
            interrupted=state.get('interrupted',{})
            if interrupted.get('job')==str(job_path) and 'finished_wall_utc' in recovered:
                used=interrupted.get('consumed_before_job',0)+recovered['finished_wall_utc']-interrupted.get('started_wall_utc',recovered['finished_wall_utc'])
                if used>budget:execution['rejection']='time_budget_exhausted_before_recovery'
        elif result_path.with_suffix('.h5').exists():
            execution={'returncode':None,'rejection':'saved_transform_without_complete_report; retained without repeating registration','sampled_peak_rss_mb':0,'log':str(job_path.with_suffix('.log'))}
        else:
            execution = _execute(job_path,deadline,plan['native']['memory_limit_mb'],state,state_path)
        result = json.loads(result_path.read_text()) if result_path.exists() else {'acceptable':False}
        result.update(name=name,config=configuration,execution=execution)
        if execution['returncode'] != 0 or execution['rejection']: result['acceptable']=False
        if result.get('acceptable'):
            artifact = result_path.with_suffix('.h5')
            if not artifact.is_file():
                result['acceptable'] = False
                result['rejection'] = 'missing_registration_transform'
            else:
                saved = {'path': str(artifact), 'sha256': _hash(artifact)}
                if result.get('transform') and result['transform'] != saved:
                    raise ValueError('immutable accepted registration transform changed or missing')
                result['transform'] = saved
        if name in ('cuda_probe_screen','hybrid_probe_screen'):
            reference=completed.get('requested_screen')
            if not result.get('gpu_objective_executed', False):
                result['acceptable']=False
                result['automatic_backend_rejection']='no measured GPU objective execution'
            elif not reference or not reference.get('acceptable') or 'mapping_probe_mm' not in reference or 'mapping_probe_mm' not in result:
                result['acceptable']=False
                result['automatic_backend_rejection']='missing acceptable CPU reference/probes'
            else:
                discrepancy=float(np.linalg.norm(np.array(result['mapping_probe_mm'])-np.array(reference['mapping_probe_mm']),axis=1).max())
                if 'backward_mapping_probe_mm' in reference or 'backward_mapping_probe_mm' in result:
                    if 'backward_mapping_probe_mm' not in reference or 'backward_mapping_probe_mm' not in result:
                        discrepancy=math.inf
                    else:
                        discrepancy=max(discrepancy,float(np.linalg.norm(np.array(result['backward_mapping_probe_mm'])-np.array(reference['backward_mapping_probe_mm']),axis=1).max()))
                if not math.isfinite(discrepancy):
                    result['acceptable']=False
                    result['automatic_backend_rejection']='missing paired mapping probes'
                result['cpu_cuda_mapping_max_mm']=discrepancy if math.isfinite(discrepancy) else None
                if discrepancy>1e-5 or result.get('elapsed_seconds',math.inf)>=.95*reference.get('elapsed_seconds',0):
                    result['acceptable']=False
                    result['automatic_backend_rejection']='trajectory parity or measured same-workload speed criterion failed'
        result['time_fraction'] = result.get('elapsed_seconds',0)/budget
        result['memory_fraction'] = max(result.get('peak_rss_mb',0),execution['sampled_peak_rss_mb'])/max(1,plan['native']['memory_limit_mb'])
        result['score'] = float(_mplus.calibration_score(json.dumps(result))) if result['acceptable'] else None
        state['jobs'].append(result)
        state['consumed_seconds'] = old_consumed+time.monotonic()-begin
        _json(state_path,state)
        completed[name]=result
        return result
    for candidate in plan['native']['candidates']:
        run(candidate['name']+'_screen',candidate['screen'])
    acceptable = [j for j in state['jobs'] if j['acceptable'] and j['name'].endswith('_screen')]
    if acceptable and plan['native']['maximum_refinements'] and time.monotonic()<deadline:
        best = max(acceptable,key=lambda j:(bool(j.get('returned_deformable')),j['score']))
        candidate = next(c for c in plan['native']['candidates'] if c['name']+'_screen'==best['name'])
        run(candidate['name']+'_refine',candidate['refine'])
    acceptable = [j for j in state['jobs'] if j['acceptable']]
    selected = max(acceptable,key=lambda j:(bool(j.get('returned_deformable')),j['score'])) if acceptable else None
    state.update(status='completed' if selected else 'no_acceptable_configuration',
                 consumed_seconds=old_consumed+time.monotonic()-begin,
                 selected_job=selected['name'] if selected else None,
                 selected_result_kind=('accepted_deformable_stage' if selected.get('returned_deformable') else 'fallback_or_linear_only') if selected else 'none',
                 budget_seconds=budget,setup_cleanup_overrun_seconds=max(0,time.monotonic()-deadline))
    budget_records=[]
    initializer_budget=(state.get('initialization') or {}).get('initialization',{}).get('execution_budget')
    if initializer_budget:budget_records.append(initializer_budget)
    for job in state['jobs']:
        observation=job.get('pair_report',{}).get('execution_budget')
        if observation:budget_records.append(observation)
    state['execution_budget_usage']={'reported_attempts':sum(r.get('attempts',0) for r in budget_records),
        'reported_metric_calls':sum(r.get('metric_calls',0) for r in budget_records),
        'unreported_workers':len(state['jobs'])+bool(plan.get('initialization_required'))-len(budget_records),
        'reservation_policy':plan['native'].get('execution_budget_policy',{}),
        'interpretation':'reported totals are lower bounds when workers failed without reports; fixed reservations bound all workers including failed attempts'}
    if selected:
        validate_saved_transform(selected)
        settings=copy.deepcopy(selected['config'])
        settings['registration']['deformation_quality']['reject']=True
        _json(root/'selected_config.json',settings)
        state['selected_config']=str(root/'selected_config.json')
        state['selected_config_sha256']=_hash(root/'selected_config.json')
        state['selected_transform'] = selected['transform']
        for name in ('backward_transform', 'inverse_transform'):
            if selected.get(name):state['selected_'+name] = selected[name]
        state['selection_scope']='best acceptable bounded probe, not a global optimum; subsequent full registration time is separate'
    _json(state_path,state)
    _json(root/'quality_report.json',state)
    return state


def calibrate(fixed, moving, config=None, *, output, seconds=None, fixed_labels=None,
              moving_labels=None, resume=False, profile=None, _evaluation=None):
    """Time-budgeted, resumable native registration calibration; see module help."""
    begin=time.monotonic()
    if os.name != 'posix':
        raise RuntimeError('Calibration requires POSIX process control; on Windows use WSL with a Linux Mplus installation.')
    import fcntl
    root=Path(output).resolve()
    root.mkdir(parents=True,exist_ok=True)
    with (root/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        return _calibrate_locked(fixed,moving,config,output=root,seconds=seconds,
            fixed_labels=fixed_labels,moving_labels=moving_labels,resume=resume,profile=profile,_begin=begin,_evaluation=_evaluation)


def main():
    if len(sys.argv)>1 and sys.argv[1]=='dataset':
        from .dataset import calibrate_dataset
        parser=argparse.ArgumentParser(description='Finite dataset profile selection; held-out assessment never tunes the profile')
        parser.add_argument('manifest');parser.add_argument('--output',required=True);parser.add_argument('--resume',action='store_true')
        args=parser.parse_args(sys.argv[2:]);report=calibrate_dataset(args.manifest,output=args.output,resume=args.resume)
        print(json.dumps({'status':report['status'],'selected_profile':report['selected_profile'],'held_out_complete':report['held_out_complete']}))
        if report['status']!='completed':raise SystemExit(2)
        return
    if len(sys.argv)>2 and sys.argv[1]=='--worker':
        _worker(sys.argv[2]);return
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('fixed');p.add_argument('moving');p.add_argument('--config');p.add_argument('--output',required=True)
    p.add_argument('--profile',choices=['fast','balanced','accurate']);p.add_argument('--seconds',type=float);p.add_argument('--fixed-labels');p.add_argument('--moving-labels');p.add_argument('--resume',action='store_true')
    a=p.parse_args()
    report=calibrate(a.fixed,a.moving,a.config,output=a.output,seconds=a.seconds,
                     fixed_labels=a.fixed_labels,moving_labels=a.moving_labels,resume=a.resume,profile=a.profile)
    print(json.dumps({'status':report['status'],'selected_config':report.get('selected_config'),
                      'selected_transform':report.get('selected_transform'),'consumed_seconds':report['consumed_seconds']}))
    if not report.get('selected_config'): raise SystemExit(2)

if __name__=='__main__':main()
