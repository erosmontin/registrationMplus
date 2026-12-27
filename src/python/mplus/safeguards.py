"""Convenience configuration helpers; validation and execution stay native."""
from copy import deepcopy


def roi_surface_stage(*, name='roi_surface', label_ids=None, grid_spacing_mm=30,
                      on_missing='error', **settings):
    """Build an optional CPU ROI-surface stage returning one B-spline map.

    Corresponding positive ROI IDs identify pieces; surface point matches are
    estimated independently per piece. ``label_ids=None`` requires matching
    nonempty label sets. ``on_missing='skip'`` keeps the upstream map when ROIs
    are absent. Other failures are not hidden by that policy. Settings use the
    native ``roi_surface`` keys/units. Native resolution validates all options.

    Add to an explicit stage list with enabled/reject/rollback quality checks,
    then follow with image-based B-spline refinement. This requires rebuilding
    the native extension and supports independent forward registration only.
    """
    surface = deepcopy(settings)
    surface['on_missing'] = on_missing
    if label_ids is not None:
        surface['labels'] = list(label_ids)
    return {'name': name, 'transform': 'bspline', 'method': 'roi_surface',
            'grid': {'spacing_mm': grid_spacing_mm}, 'roi_surface': surface}


def configure_sequence(sequence, config=None, *, iterations=None, labels=False):
    """Build a manually chosen sequence with unique names and composed corrections.

    Items are transform names or ordinary stage dictionaries. Repeated linear
    stages retain the full upstream map, including scale/shear. ``scale`` means
    positive independent x/y/z scaling about the configured fixed-image centre;
    similarity already includes uniform scale. Explicit stage options take
    precedence. Native compatibility validation remains authoritative.

    This selects no stages automatically and runs no registration. B-spline/SVF
    stages keep their own initializer semantics. SVF must remain a single final
    stage, and linear stages after a deformation remain unsupported.
    """
    from . import _merge, resolve_config
    if not isinstance(sequence, (list, tuple)) or not sequence:
        raise ValueError('sequence must be a nonempty list of transform names or stage dicts')
    if iterations is not None and (isinstance(iterations, bool) or not isinstance(iterations, int) or iterations < 0):
        raise ValueError('iterations must be a nonnegative integer')
    request = _merge(config, None, None, None)
    stages = []
    for index, entry in enumerate(sequence):
        stage = {'transform': entry} if isinstance(entry, str) else deepcopy(entry)
        if not isinstance(stage, dict) or not isinstance(stage.get('transform'), str):
            raise ValueError('each sequence item needs a transform name')
        kind = stage['transform']
        stage.setdefault('name', f'stage_{index+1:02d}_{kind}')
        if kind in ('rigid', 'similarity', 'affine', 'scale'):
            stage.setdefault('linear_handoff', 'compose')
        if iterations is not None and stage.get('method', 'image') == 'image':
            stage.setdefault('optimizer', {}).setdefault('iterations', iterations)
        stages.append(stage)
    request['stages'] = stages
    return resolve_config(request, labels=labels)


def configure_safeguards(config=None, *, stopping=None, stage_indices=None,
                         checkpoint_scope=None, continue_after_rejection=None,
                         tissues=None, preserve_roi_quality=None, labels=False):
    """Return validated settings without registering images or changing ``config``.

    ``stopping`` is a dict with ``mode`` (``off``, ``monitor`` or ``motion``), and
    optional native ``minimum_iterations``, ``patience``, ``motion_mm``, ``probes``
    and ``maximum_records``. Native defaults fill omitted values. By default it
    applies to every forward/backward stage; ``stage_indices=[0, 2]`` selects the
    same indices in both explicit plans. Unsupported early-stop modes raise.

    ``checkpoint_scope='stage_pairs'`` enables independent bidirectional rollback.
    It requires a current native extension. Explicit backward plans must have
    matching unique stage names. ``pipeline`` preserves whole-pipeline rollback.
    Supplying a scope, tissues or a recovery option enables QC/reject/rollback.
    Tissue thresholds are supplied explicitly; this helper invents none. Pass
    ``labels=True`` for in-memory ROIs or retain paired file paths in ``inputs``.
    """
    from . import resolve_config

    result = resolve_config(config, labels=labels)
    if checkpoint_scope == 'stage_pairs' and 'checkpoint_scope' not in result['registration']['deformation_quality']:
        raise RuntimeError('stage_pairs requires rebuilding the current native Mplus Python extension')
    plans = [result['stages']]
    if result.get('backward_stages'):
        plans.append(result['backward_stages'])
    if stage_indices is not None:
        if not isinstance(stage_indices, (list, tuple)) or not stage_indices:
            raise ValueError('stage_indices must be a nonempty list of integer indices')
        if any(isinstance(i, bool) or not isinstance(i, int) or i < 0 for i in stage_indices):
            raise ValueError('stage_indices must contain nonnegative integers')
        if len(set(stage_indices)) != len(stage_indices):
            raise ValueError('stage_indices must be unique')
        if any(i >= len(plan) for plan in plans for i in stage_indices):
            raise ValueError('stage index is outside the forward/backward plan')
        if stopping is None:
            raise ValueError('stage_indices applies to stopping; supply stopping settings')
    if stopping is not None:
        if not isinstance(stopping, dict):
            raise ValueError('stopping must be a dict with mode off, monitor or motion')
        options = deepcopy(stopping)
        mode = options.pop('mode', None)
        if mode not in ('off', 'monitor', 'motion'):
            raise ValueError('stopping mode must be off, monitor or motion')
        allowed = {'minimum_iterations', 'patience', 'motion_mm', 'probes', 'maximum_records'}
        if options.keys() - allowed:
            raise ValueError('unknown stopping options: ' + ', '.join(sorted(options.keys() - allowed)))
        for key in ('minimum_iterations', 'patience', 'probes', 'maximum_records'):
            if key in options and (isinstance(options[key], bool) or not isinstance(options[key], int)):
                raise ValueError(key + ' must be an integer')
        for plan in plans:
            for index in range(len(plan)) if stage_indices is None else stage_indices:
                plan[index]['convergence'].update(options, enabled=mode != 'off', early_stop=mode == 'motion')
    changed_quality = any(value is not None for value in
                          (checkpoint_scope, continue_after_rejection, tissues, preserve_roi_quality))
    if changed_quality:
        quality = result['registration']['deformation_quality']
        quality.update(enabled=True, reject=True, rollback=True)
        if checkpoint_scope is not None:
            quality['checkpoint_scope'] = checkpoint_scope
            if checkpoint_scope == 'stage_pairs':
                result['registration']['bidirectional'] = True
        for key, value in (('continue_after_rejection', continue_after_rejection),
                           ('preserve_roi_quality', preserve_roi_quality)):
            if value is not None:
                if not isinstance(value, bool):
                    raise ValueError(key + ' must be a boolean')
                quality[key] = value
        if tissues is not None:
            quality['tissues'] = deepcopy(tissues)
    return resolve_config(result, labels=labels)


def explain_config(config=None, *, labels=False):
    """Validate through the native resolver and explain scope/stopping as plain data.

    Reads no images and runs no registration. This describes requested settings;
    actual backend placement and quality are known only after execution.
    """
    from . import resolve_config

    resolved = resolve_config(config, labels=labels)
    registration = resolved['registration']
    quality = registration['deformation_quality']
    joint = registration['symmetric']
    direction = 'symmetric' if joint else 'bidirectional' if registration['bidirectional'] else 'forward'
    stages = []
    for plan_name, plan in (('forward', resolved['stages']), ('backward', resolved.get('backward_stages', []))):
        for index, stage in enumerate(plan):
            nonlinear = stage['transform'] in ('bspline', 'svf')
            if stage.get('method') == 'roi_surface':
                stages.append({'direction': plan_name, 'index': index, 'name': stage['name'],
                               'transform': 'bspline', 'method': 'roi_surface',
                               'optimizer': 'per-label rigid ICP and coefficient fit',
                               'execution': 'cpu', 'surface_settings': deepcopy(stage['roi_surface']),
                               'monitoring_scope': 'stage_boundaries', 'stopping': 'bounded_surface_iterations'})
                continue
            optimizer = stage['optimizer']
            kind = optimizer['type']
            accepted_events = not joint and stage['transform'] != 'svf' and (
                kind == 'rsgd' or nonlinear and kind == 'lbfgsb')
            convergence = stage['convergence']
            mode = ('motion' if convergence['early_stop'] else 'monitor') if convergence['enabled'] else 'off'
            stages.append({'direction': plan_name, 'index': index, 'name': stage['name'],
                           'transform': stage['transform'], 'optimizer': kind,
                           'linear_handoff': stage.get('linear_handoff'),
                           'optimizer_settings': deepcopy(optimizer), 'stopping': mode,
                           'monitoring_scope': 'accepted_steps' if accepted_events else 'level_boundaries',
                           'convergence': deepcopy(convergence)})
    return {'config': resolved, 'direction': direction, 'stages': stages,
            'backward_reuses_forward_stages': direction != 'forward' and not resolved.get('backward_stages'),
            'rollback_enabled': quality['rollback'],
            'checkpoint_scope': quality.get('checkpoint_scope', 'pipeline'),
            'effective_checkpoint_scope': ('stage_pairs' if direction == 'bidirectional' and quality.get('checkpoint_scope') == 'stage_pairs'
                                           else 'pipeline_pair' if direction != 'forward' else 'stages'),
            'notes': ['Iteration/evaluation caps do not establish convergence or anatomical acceptance.',
                      'Motion stopping is heuristic; anatomical checks still apply.',
                      'Dice-change stopping and Lyapunov/attractor stopping are not implemented.',
                      'Backend placement is requested; inspect execution reports for actual CPU/GPU use.']}
