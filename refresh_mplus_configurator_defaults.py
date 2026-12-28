#!/usr/bin/env python3
"""Refresh the configurator's displayed native defaults from a built mplus binary.

The page is standalone. New features still need a UI review and compatibility
checks; this updates the known templates, it discovers native feature names, defaults and scopes.
"""
import argparse
import json
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
def catalog(exe):
    return json.loads(subprocess.run([str(exe), 'capabilities'], capture_output=True, text=True, check=True).stdout)


def optimizer_names(capabilities, scope):
    return [item['name'] for item in capabilities['optimizers'] if item[scope]]


def collect_templates(exe):
    """Resolve the same templates used by the form without running registration."""
    capabilities = catalog(exe)
    capabilities.pop("cuda_built", None)
    templates = {"capabilities": capabilities}
    cache = ROOT/'workspace/cache'
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='mplus-ui-defaults-', dir=cache) as tmp:
        cfgpath = Path(tmp) / 'config.json'
        def resolve(stage):
            request = {'schema': 'mplus.config', 'version': 1, 'stages': [stage]}
            if stage.get('method') == 'roi_surface':
                request.update(inputs={'fixed_labels': '<fixed ROI>', 'moving_labels': '<moving ROI>'},
                    registration={'deformation_quality': {'enabled': True, 'reject': True, 'rollback': True}})
            cfgpath.write_text(json.dumps(request))
            result = subprocess.run([str(exe), 'config', '-c', str(cfgpath)], capture_output=True, text=True, check=True)
            return json.loads(result.stdout)
        for transform in capabilities['transforms']:
            result = resolve({'transform': transform})
            templates[transform] = result['stages'][0]
            if transform == 'rigid':
                templates['global'] = {k: v for k, v in result.items() if k != 'stages'}
        for transform, names in {'rigid': optimizer_names(capabilities, 'linear'),
                                 'bspline': optimizer_names(capabilities, 'nonrigid')}.items():
            for name in names:
                templates[transform + '_' + name] = resolve({'transform': transform, 'optimizer': {'type': name}})['stages'][0]['optimizer']
        templates['roi_surface'] = resolve({'transform': 'bspline', 'method': 'roi_surface'})['stages'][0]
        for metric in [m['name'] for m in capabilities['metrics'] if m['physical_term']]:
            term = {'weight': 1}
            if metric == 'landmark':
                term.update(fixed_points_mm=[[0, 0, 0]], moving_points_mm=[[0, 0, 0]])
            value = resolve({'transform': 'rigid', 'metric': {'mi': {'weight': 0}, metric: term}})['stages'][0]['metric'][metric]
            value.update(weight=0)
            if metric == 'landmark':
                value.update(fixed_points_mm=[], moving_points_mm=[])
            templates[metric] = value
    templates['global']['channels'] = []
    templates['global']['backward_stages'] = []
    templates['global']['registration']['deformation_quality']['tissues'] = {}
    templates['global']['inputs']['initial_landmarks'] = None
    return templates


def read_templates(page):
    match = re.search(r'const nativeDefaults=(.*?);\n', page, re.DOTALL)
    if not match:
        raise ValueError('Could not locate the nativeDefaults section in the HTML.')
    return json.loads(match.group(1))


def differences(expected, actual, path=''):
    """Return fields that drifted, including added/removed native options."""
    if isinstance(expected, dict) and isinstance(actual, dict):
        changed = []
        for key in sorted(expected.keys() | actual.keys()):
            field = path + '.' + key if path else key
            if key not in expected or key not in actual:
                changed.append(field)
            else:
                changed.extend(differences(expected[key], actual[key], field))
        return changed
    if isinstance(expected, list) and isinstance(actual, list):
        if len(expected) != len(actual):
            return [path]
        return [field for index, (left, right) in enumerate(zip(expected, actual))
                for field in differences(left, right, f'{path}[{index}]')]
    return [] if expected == actual else [path]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mplus', type=Path, default=ROOT / 'workspace/builds/final-cpu/bin/mplus')
    parser.add_argument('--html', type=Path, default=ROOT / 'mplus_configurator.html')
    parser.add_argument('--check', action='store_true', help='Check for stale defaults without modifying the page')
    parser.add_argument('--report', type=Path, help='Write a machine-readable comparison report')
    args = parser.parse_args()
    exe = args.mplus.resolve()
    templates = collect_templates(exe)
    path = args.html.resolve()
    page = path.read_text()
    changed = differences(templates, read_templates(page))
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps({'mplus': str(exe), 'html': str(path),
            'status': 'stale' if changed else 'current', 'differences': changed}, indent=2) + '\n')
    if args.check:
        if changed:
            print('Configurator defaults differ from the native resolver:\n' + '\n'.join(changed))
            raise SystemExit(1)
        print(f'Configurator defaults match {exe}.')
        return
    pattern = r'(const nativeDefaults=).*?(;\n)'
    page, count = re.subn(pattern, lambda m: m[1] + json.dumps(templates, separators=(',', ':')) + m[2], page, count=1, flags=re.DOTALL)
    if count != 1:
        raise SystemExit('Could not locate the nativeDefaults section in the HTML; no changes written.')
    path.write_text(page)
    print(f'Refreshed known native defaults in {path} from {exe}. Review the UI for new features separately.')


if __name__ == '__main__':
    main()
