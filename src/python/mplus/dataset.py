"""Finite dataset orchestration over the existing single-pair calibrator/worker.

No discovery or registration implementation lives here. Held-out cases run once
after profile selection and never influence it. Larger runs are owner-executed.
"""
import copy
import json
import math
from pathlib import Path
import re
import time


def read_manifest(value):
    """Validate explicit splits and finite budgets before scheduling any work."""
    base = Path(value).resolve().parent if isinstance(value, (str, Path)) else Path.cwd()
    data = json.loads(Path(value).read_text()) if isinstance(value, (str, Path)) else copy.deepcopy(value)
    allowed = {'schema', 'cases', 'profiles', 'budget'}
    if set(data) - allowed or data.get('schema') != 'mplus.dataset.v1':
        raise ValueError('Expected mplus.dataset.v1 with cases, profiles and budget')
    cases, profiles = data.get('cases', []), data.get('profiles', [])
    if not 1 <= len(cases) <= 16 or not 1 <= len(profiles) <= 3:
        raise ValueError('Use 1..16 explicit cases and 1..3 finite profiles')
    names = set()
    groups = {'calibration': set(), 'held_out': set()}
    fields = {'fixed', 'moving', 'fixed_labels', 'moving_labels',
              'evaluation_fixed_labels', 'evaluation_moving_labels'}
    for case in cases:
        if set(case) - fields - {'id', 'split', 'subject', 'evaluation_labels'}:
            raise ValueError('Unknown case field')
        identifier = case.get('id', '')
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}', identifier) or identifier in names:
            raise ValueError('Case IDs must be unique safe names')
        names.add(identifier)
        if case.get('split') not in groups:
            raise ValueError('Each case needs split calibration or held_out')
        groups[case['split']].add(str(case.get('subject', identifier)))
        if not case.get('fixed') or not case.get('moving'):
            raise ValueError('Each case needs fixed and moving files')
        for a, b in [('fixed_labels', 'moving_labels'), ('evaluation_fixed_labels', 'evaluation_moving_labels')]:
            if bool(case.get(a)) != bool(case.get(b)):
                raise ValueError('Paired corresponding label files required')
        labels = case.get('evaluation_labels', [])
        if bool(labels) != bool(case.get('evaluation_fixed_labels')) or not isinstance(labels, list) or any(type(v) is not int or not 1 <= v <= 32767 for v in labels) or len(set(labels)) != len(labels):
            raise ValueError('Evaluation masks require explicit unique positive int16 evaluation_labels')
        for key in fields:
            if case.get(key):
                case[key] = str((base / case[key]).resolve())
    if not groups['calibration'] or groups['calibration'] & groups['held_out']:
        raise ValueError('Calibration cases required; subject groups must not cross held-out split')
    if len({tuple(case.get('evaluation_labels', [])) for case in cases}) > 1:
        raise ValueError('Comparable dataset scores require the same explicit evaluation label IDs for every case, or no evaluation masks')
    identifiers = set()
    for profile in profiles:
        name = profile.get('name', '')
        if set(profile) != {'name', 'config'} or not isinstance(profile['config'], dict):
            raise ValueError('Each profile needs name and native config object')
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,63}', name) or name in identifiers:
            raise ValueError('Profile names must be unique safe names')
        identifiers.add(name)
        if any(profile['config'].get('inputs', {}).values()) or profile['config'].get('channels'):
            raise ValueError('Reusable dataset profiles cannot embed case inputs or image channels')
    budget = data.setdefault('budget', {})
    if set(budget) - {'seconds', 'per_job_seconds', 'memory_mb', 'maximum_attempts', 'maximum_evaluations'}:
        raise ValueError('Unknown dataset budget')
    for key, default in [('seconds', 120), ('per_job_seconds', 30), ('memory_mb', 1024),
                         ('maximum_attempts', 256), ('maximum_evaluations', 10000)]:
        v = budget.setdefault(key, default)
        if isinstance(v, bool) or not isinstance(v, (float, int)) or not math.isfinite(v) or v <= 0:
            raise ValueError('Dataset budgets must be finite and positive')
        if key.startswith('maximum_') and (not isinstance(v, int) or v > 1000000):
            raise ValueError('Dataset counts must be bounded integers')
    return data


def _portable(config, original):
    value = copy.deepcopy(config)
    value.pop('inputs', None)
    value.pop('outputs', None)
    registration = value.setdefault('registration', {})
    registration['initialization'] = copy.deepcopy(original.get('registration', {}).get('initialization', {'strategy': 'auto'}))
    registration['debug'] = {'enabled': False}
    if value.get('backend') == 'cpu':
        value.pop('gpu', None)
    registration.pop('budget', None)  # Global dataset reservations bind each job.
    for stage in value.get('stages', []) + value.get('backward_stages', []):
        prior = stage.get('regularization', {})
        if prior.get('weight_image'):
            raise ValueError('Dataset profiles cannot publish case-specific prior weight images')
        prior.pop('label_image', None)
    return value


def _for_case(config, case, attempts, evaluations):
    value = copy.deepcopy(config)
    limits = value.setdefault('registration', {}).setdefault('budget', {})
    limits.update(enabled=True,
        maximum_attempts=min(attempts, limits.get('maximum_attempts') or attempts),
        maximum_evaluations=min(evaluations, limits.get('maximum_evaluations') or evaluations))
    for key, label in [('stages', 'fixed_labels'), ('backward_stages', 'moving_labels')]:
        for stage in value.get(key, []):
            prior = stage.get('regularization', {})
            if prior.get('label_weights'):
                if not case.get(label):
                    raise ValueError('Tissue priors need corresponding case labels in their own domain')
                prior['label_image'] = case[label]
    return value


def _aggregate(records, expected):
    valid = [r for r in records if r and r.get('acceptable')]
    scores = [r.get('score') for r in valid if isinstance(r.get('score'), (int, float))]
    return {'cases': expected, 'accepted': len(valid), 'failed_or_missing': expected-len(valid),
            'accepted_deformable': sum(bool(r.get('returned_deformable')) for r in valid),
            'score': sum(scores)/len(scores) if len(scores) == expected else None,
            'seconds': sum(r.get('elapsed_seconds', 0) for r in records if r),
            'maximum_rss_mb': max([r.get('peak_rss_mb', 0) for r in records if r] or [0]),
            'per_case': records}


def _evaluation(case):
    if not case.get('evaluation_labels'):
        return None
    value = {key: case[key] for key in ('evaluation_fixed_labels', 'evaluation_moving_labels')}
    value['labels'] = case['evaluation_labels']
    return value


def _independent_score(result, case):
    if not result or not case.get('evaluation_labels'):
        return result
    result = copy.deepcopy(result)
    tissues = result.get('independent_roi_quality', {}).get('tissues', {})
    measurements = [tissues.get(str(label), {}) for label in case['evaluation_labels']]
    if result.get('backward_transform'):
        reverse = result.get('independent_backward_roi_quality', {}).get('tissues', {})
        measurements += [reverse.get(str(label), {}) for label in case['evaluation_labels']]
    if not all(t.get('defined') for t in measurements):
        result.update(acceptable=False, score=None, rejection='Undefined independent evaluation ROI measurement')
    else:
        result['score'] = sum(t['dice']-.005*t['assd_mm']-.001*t['hd95_mm'] for t in measurements)/len(measurements)
        result['score_scope'] = 'Equal-label independent evaluation ROI score on calibration split; held-out never selects'
    return result


def calibrate_dataset(manifest, *, output, resume=False):
    """Select a finite reusable profile on calibration cases; assess held-out once."""
    import os
    if os.name != "posix":
        raise RuntimeError("Dataset calibration requires Linux or WSL process control")
    import fcntl
    from . import calibration as engine
    root = Path(output).resolve()
    root.mkdir(parents=True, exist_ok=True)
    with (root / '.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return _run_locked(read_manifest(manifest), root, resume, engine)


def _run_locked(manifest, root, resume, engine):
    begin = time.monotonic()
    assets = {path: engine._hash(path) for case in manifest['cases'] for key, path in case.items()
              if key not in ('id', 'split', 'subject', 'evaluation_labels')}
    train = [c for c in manifest['cases'] if c['split'] == 'calibration']
    held = [c for c in manifest['cases'] if c['split'] == 'held_out']
    # Reject exact case leakage even when different IDs were supplied.
    signatures = {}
    for case in manifest['cases']:
        if case.get('evaluation_labels') and case.get('fixed_labels') and all(assets[case['evaluation_'+key]] == assets[case[key]] for key in ('fixed_labels', 'moving_labels')):
            raise ValueError('Evaluation ROIs duplicate guiding ROIs; they are not independent evaluation evidence')
        signature = (assets[case['fixed']], assets[case['moving']])
        if signature in signatures and signatures[signature] != case['split']:
            raise ValueError('Identical image pair occurs across held-out split')
        signatures[signature] = case['split']
    request = {'manifest': manifest, 'assets': assets, 'fingerprint': engine._fingerprint()}
    plan, status = root/'plan.json', root/'status.json'
    if plan.exists():
        if not resume or json.loads(plan.read_text()) != request:
            raise ValueError('Immutable dataset request/build changed; use a new output')
        state = json.loads(status.read_text())
        if state.get('selected_profile_sha256'):
            if state['selected_profile_sha256'] != engine._hash(root/'selected_profile.json'):
                raise ValueError('Selected profile changed')
        for record in state['jobs'].values():
            for artifact in record.get('artifacts', []):
                if engine._hash(artifact['path']) != artifact['sha256']:
                    raise ValueError('Saved dataset artifact changed')
            if record['state'] == 'started':
                record.update(state='interrupted', result=None,
                    error='Interrupted dataset call retained; not repeated. Inspect child artifacts.')
        if state['status'] in ('completed', 'no_acceptable_profile', 'budget_exhausted'):
            return state
    else:
        engine._json(plan, request)
        state = {'status': 'running', 'consumed_seconds': 0, 'jobs': {}}
        engine._json(status, state)
    slots = len(train)*len(manifest['profiles']) + len(held)
    attempts = manifest['budget']['maximum_attempts']//slots
    evaluations = manifest['budget']['maximum_evaluations']//slots
    if attempts < 3 or evaluations < 3:
        raise ValueError('Dataset budget too small for fixed initializer/probe/refinement quotas')
    quota = min(manifest['budget']['per_job_seconds'], manifest['budget']['seconds']/slots)
    prior_seconds = state['consumed_seconds']
    deadline = begin + max(0, manifest['budget']['seconds']-prior_seconds)
    portable = {}
    initializers = state.setdefault('initializers', {})
    def save():
        state['consumed_seconds'] = prior_seconds+time.monotonic()-begin
        engine._json(status, state)
    for profile in manifest['profiles']:
        for case in train:
            name = profile['name']+'_'+case['id']
            if name in state['jobs'] or time.monotonic() >= deadline:
                continue
            directory = root/name
            configuration = _for_case(profile['config'], case, attempts, evaluations)
            configuration.setdefault('calibration', {}).update(maximum_candidates=1, maximum_refinements=1,
                memory_limit_mb=manifest['budget']['memory_mb'])
            init_key = json.dumps({'case': case['id'], 'settings': configuration.get('registration', {}).get('initialization', {})}, sort_keys=True)
            guidance = {key: case.get(key) for key in ('fixed_labels', 'moving_labels')}
            cached = initializers.get(init_key)
            if cached:
                for artifact in [cached['transform']] + list(cached.get('guidance', {}).values()):
                    if engine._hash(artifact['path']) != artifact['sha256']:
                        raise ValueError('Reusable initializer changed')
                configuration.setdefault('inputs', {})['initial_transform'] = cached['transform']['path']
                initialization = configuration.setdefault('registration', {}).get('initialization', {})
                initialization = {'strategy': initialization} if isinstance(initialization, str) else dict(initialization)
                configuration['registration']['initialization'] = dict(initialization, strategy='legacy')
                guidance.update({key: value['path'] for key, value in cached.get('guidance', {}).items()})
            # A fixed quota is never silently extended on resume.
            job = {'state': 'started', 'case': case['id'], 'profile': profile['name']}
            state['jobs'][name] = job
            save()
            try:
                result = engine.calibrate(case['fixed'], case['moving'], configuration,
                    fixed_labels=guidance.get('fixed_labels'), moving_labels=guidance.get('moving_labels'),
                    output=directory, seconds=min(quota, max(.001, deadline-time.monotonic())), resume=False,
                    _evaluation=_evaluation(case))
                selected = next((j for j in result.get('jobs', []) if j['name'] == result.get('selected_job')), None)
                selected = _independent_score(selected, case)
                job.update(state='completed', result=selected, artifacts=[])
                if selected:
                    job['artifacts'] += [selected[key] for key in ('transform','backward_transform','inverse_transform') if selected.get(key)]
                    candidate = _portable(selected['config'], profile['config'])
                    path = root/(profile['name']+'_profile.json')
                    previous = json.loads(path.read_text()) if path.exists() else candidate
                    if previous != candidate:
                        job['result'] = dict(selected, acceptable=False,
                            rejection='Different resolved profile/phase across cases; not comparable')
                    else:
                        portable[profile['name']] = candidate
                        engine._json(path, candidate)
                        job['artifacts'].append({'path': str(path), 'sha256': engine._hash(path)})
                initialization = result.get('initialization')
                if initialization and initialization.get('transform'):
                    initializers[init_key] = initialization
            except (ValueError, RuntimeError) as error:
                job.update(state='failed', error=str(error), result=None)
            save()
    summaries = {}
    for profile in manifest['profiles']:
        name = profile['name']
        summaries[name] = _aggregate([state['jobs'].get(name+'_'+c['id'], {}).get('result') for c in train], len(train))
        path = root/(name+'_profile.json')
        if path.exists():
            portable[name] = json.loads(path.read_text())
    eligible = [name for name, r in summaries.items() if r['accepted'] == len(train) and r['score'] is not None and name in portable]
    winner = max(eligible, key=lambda n:(summaries[n]['accepted_deformable'], summaries[n]['score'], -summaries[n]['seconds'])) if eligible else None
    state.update(profile_results=summaries, selected_profile=winner,
        held_out_selection=False, grouping_scope='Explicit subject groups only; otherwise distinct case IDs are not proof of independent subjects',
        resource_policy={'reserved_jobs': slots, 'attempts_per_job': attempts, 'metric_calls_per_job': evaluations,
                         'seconds_per_job': quota, 'memory_mb': manifest['budget']['memory_mb'],
                         'enforcement': 'existing native worker budgets/watchdog; setup/cleanup overrun reported; unused quotas not redistributed'})
    if winner:
        engine._json(root/'selected_profile.json', portable[winner])
        state['selected_profile_sha256'] = engine._hash(root/'selected_profile.json')
        for case in held:
            name = 'held_out_'+case['id']
            if name in state['jobs'] or time.monotonic() >= deadline:
                continue
            directory = root/name
            directory.mkdir(exist_ok=True)
            inputs = {k:{'path':v, 'sha256':assets[v]} for k,v in case.items() if k not in ('id','split','subject','evaluation_labels')}
            config = _for_case(portable[winner], case, attempts, evaluations)
            config['registration']['budget']['maximum_seconds'] = min(quota, max(.001, deadline-time.monotonic()))
            job = {'config': config, 'inputs': inputs, 'fingerprint': request['fingerprint'], 'result': str(directory/'result.json')}
            if case.get('evaluation_labels'): job['evaluation_labels'] = case['evaluation_labels']
            jobpath = directory/'job.json'
            engine._json(jobpath, job)
            state['jobs'][name] = {'state': 'started', 'case': case['id'], 'profile': winner}
            save()
            observation = engine._execute(jobpath, min(deadline, time.monotonic()+quota), manifest['budget']['memory_mb'], state, status)
            result = json.loads((directory/'result.json').read_text()) if (directory/'result.json').exists() else None
            result = _independent_score(result, case)
            accepted = observation['returncode'] == 0 and not observation['rejection'] and result and result.get('acceptable')
            if result:
                result['acceptable'] = bool(accepted)
            state['jobs'][name].update(state='completed' if accepted else 'failed', result=result, execution=observation,
                artifacts=[result[key] for key in ('transform','backward_transform','inverse_transform') if result and result.get(key)])
            save()
    state['held_out_results'] = _aggregate([state['jobs'].get('held_out_'+c['id'], {}).get('result') for c in held], len(held))
    state['held_out_complete'] = all('held_out_'+c['id'] in state['jobs'] and state['jobs']['held_out_'+c['id']]['state'] != 'started' for c in held)
    state['status'] = ('completed' if state['held_out_complete'] else 'budget_exhausted') if winner else 'no_acceptable_profile'
    state['setup_cleanup_overrun_seconds'] = max(0, time.monotonic()-deadline)
    save()
    engine._json(root/'quality_report.json', state)
    return state
