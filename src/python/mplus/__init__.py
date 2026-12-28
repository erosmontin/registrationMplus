"""Mplus multi-metric image registration (native nanobind API).

Images are NumPy arrays indexed ``[z, y, x]`` with physical geometry in ITK ``x, y, z`` order,
or ``SimpleITK.Image`` objects. Transforms map fixed to moving points (ITK convention), so
``warp(moving, transform, fixed)`` resamples the moving image onto the fixed grid.

>>> import mplus
>>> result = mplus.register(fixed, moving, preset="similarity+bspline")
>>> registered = mplus.warp(moving, result.transform, fixed)
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from typing import Optional

from enum import Enum

class DerivativeComposition(str, Enum):
    WEIGHTED_SUM = "weighted_sum"
    NORMALIZED_DIRECTION = "normalized_direction"

import numpy as np

from ._mplus import CONFIG_SCHEMA, CONFIG_VERSION, ConfigError, Transform, __version__, preset_names
from . import _mplus
from .safeguards import configure_recovery, configure_anatomical, configure_safeguards, configure_sequence, explain_config, roi_surface_stage

__all__ = ["configure_anatomical", "configure_recovery", "roi_surface_stage", "configure_safeguards", "configure_sequence", "explain_config", "DerivativeComposition", "VectorField", "integrate_velocity", "Image", "Result", "Transform", "ConfigError", "register", "resolve_config", "warp", "warp_labels",
           "jacobian_determinants", "round_trip_errors", "invert_transform", "displacement_field", "displacement_transform", "read_transform", "to_sitk_transform", "preset_names", "__version__", "calibrate", "hardware_info"]

_IDENTITY = (1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
_LABEL_DTYPE = np.int16


@dataclass
class Image:
    """A 3-D array ``[z, y, x]`` with spacing, origin and row-major direction in x, y, z order."""

    array: np.ndarray
    spacing: tuple = (1.0, 1.0, 1.0)
    origin: tuple = (0.0, 0.0, 0.0)
    direction: tuple = _IDENTITY

    def __post_init__(self):
        self.array = np.asarray(self.array)
        if self.array.ndim != 3:
            raise ValueError(f"expected a 3-D [z, y, x] array, got shape {self.array.shape}")
        self.spacing = tuple(float(v) for v in self.spacing)
        self.origin = tuple(float(v) for v in self.origin)
        self.direction = tuple(float(v) for v in np.asarray(self.direction, dtype=float).ravel())
        if len(self.spacing) != 3 or len(self.origin) != 3 or len(self.direction) != 9:
            raise ValueError("spacing and origin need 3 values and direction 9 values")

    @property
    def geometry(self):
        return (self.spacing, self.origin, self.direction)

    @classmethod
    def from_sitk(cls, image) -> "Image":
        import SimpleITK as sitk

        if image.GetDimension() != 3 or image.GetNumberOfComponentsPerPixel() != 1:
            raise ValueError("expected a scalar 3-D SimpleITK image")
        return cls(sitk.GetArrayFromImage(image), image.GetSpacing(), image.GetOrigin(), image.GetDirection())

    def to_sitk(self):
        import SimpleITK as sitk

        image = sitk.GetImageFromArray(self.array)
        image.SetSpacing(self.spacing)
        image.SetOrigin(self.origin)
        image.SetDirection(self.direction)
        return image


@dataclass
class VectorField:
    """Physical vector image: array[z,y,x,xyz], world components in millimeters."""
    array: np.ndarray
    spacing: tuple = (1.0, 1.0, 1.0)
    origin: tuple = (0.0, 0.0, 0.0)
    direction: tuple = _IDENTITY

    def __post_init__(self):
        self.array = np.ascontiguousarray(self.array, dtype=np.float64)
        if self.array.ndim != 4 or self.array.shape[-1] != 3:
            raise ValueError("expected vector array[z,y,x,3]")
        geometry = Image(np.empty((1, 1, 1)), self.spacing, self.origin, self.direction)
        self.spacing, self.origin, self.direction = geometry.geometry

    @property
    def geometry(self):
        return self.spacing, self.origin, self.direction

    def to_sitk(self):
        import SimpleITK as sitk
        image = sitk.GetImageFromArray(self.array, isVector=True)
        image.SetSpacing(self.spacing)
        image.SetOrigin(self.origin)
        image.SetDirection(self.direction)
        return image


def integrate_velocity(velocity: VectorField, squaring_steps=6, minimum_jacobian=1e-6):
    """Integrate +/- unit-time velocity; return forward, inverse and sampled topology.

    Uses trilinear interpolation and constant vector continuation during integration.
    Returned fields have finite support; no inverse accuracy guarantee outside it.
    """
    if not isinstance(velocity, VectorField):
        raise TypeError("velocity must be a VectorField")
    return _mplus.integrate_velocity(velocity.array, velocity.geometry, squaring_steps, minimum_jacobian)


@dataclass
class Result:
    transform: Transform
    reports: list = field(default_factory=list)  # one dict per stage level (history)
    config: dict = field(default_factory=dict)  # resolved configuration
    fits: list = field(default_factory=list)  # B-spline initialisation fits
    backward_transform: Optional[Transform] = None
    inverse_transform: Optional[Transform] = None
    pair_report: dict = field(default_factory=dict)
    velocity_field: Optional[VectorField] = None
    backward_velocity_field: Optional[VectorField] = None

    @property
    def forward_transform(self):
        return self.transform


def _image(value) -> Image:
    if isinstance(value, (str, os.PathLike)):
        import SimpleITK as sitk
        return Image.from_sitk(sitk.ReadImage(str(value)))
    if isinstance(value, Image):
        return value
    if isinstance(value, np.ndarray):
        return Image(value)
    if hasattr(value, "GetSpacing") and hasattr(value, "GetDirection"):
        return Image.from_sitk(value)
    if hasattr(value, "getImage"):
        return Image.from_sitk(value.getImage())
    raise TypeError(f"expected mplus.Image, numpy.ndarray or SimpleITK.Image, got {type(value).__name__}")


def _intensity(image: Image) -> np.ndarray:
    return np.ascontiguousarray(image.array, dtype=np.float32)


def _labels(image: Image) -> np.ndarray:
    a = np.asarray(image.array)
    if not np.issubdtype(a.dtype, np.integer):
        if not np.array_equal(a, np.round(a)):
            raise ValueError("label arrays must contain integer values")
    info = np.iinfo(_LABEL_DTYPE)
    if a.size and (a.min() < info.min or a.max() > info.max):
        raise ValueError(f"label values must be within [{info.min}, {info.max}]")
    return np.ascontiguousarray(a, dtype=_LABEL_DTYPE)


def _config_dict(config) -> dict:
    if config is None:
        return {}
    if isinstance(config, dict):
        return json.loads(json.dumps(config))  # deep copy; never mutate the caller's dict
    if isinstance(config, (str, os.PathLike)):
        with open(config) as f:
            return json.load(f)
    raise TypeError("config must be a dict, a JSON file path or None")


def _merge(config, preset, threads, seed) -> dict:
    """Precedence: defaults < preset < config < keyword arguments (as in the CLI)."""
    c = _config_dict(config)
    if preset is not None:
        if "stages" in c:
            raise ConfigError("preset conflicts with the stages defined in the config")
        c["preset"] = preset
    if threads is not None:
        c["threads"] = int(threads)
    if seed is not None:
        c["seed"] = int(seed)
    return c


def resolve_config(config=None, *, preset: Optional[str] = None, threads: Optional[int] = None,
                   seed: Optional[int] = None, labels: bool = False) -> dict:
    """Validate and fill defaults, preserving paired ROI file references.

    No image files are read. ``labels=True`` instead validates an in-memory ROI
    request, as before; the returned configuration then has no ROI file paths.
    """
    request = _merge(config, preset, threads, seed)
    inputs = request.get('inputs', {})
    paths = {key: inputs.get(key) for key in ('fixed_labels', 'moving_labels')}
    file_labels = not labels and any(paths.values())
    if file_labels and not all(paths.values()):
        raise ValueError('configuration requires paired label paths')
    resolved = json.loads(_mplus.resolve_config(json.dumps(request), labels or file_labels))
    if file_labels:
        resolved['inputs'].update(paths)
    return resolved


def register(fixed, moving, config=None, *, preset: Optional[str] = None, threads: Optional[int] = None,
             seed: Optional[int] = None, fixed_labels=None, moving_labels=None,
             initial: Optional[Transform] = None, landmarks=None,
             regularization_weights=None, regularization_labels=None,
             backward_regularization_weights=None, backward_regularization_labels=None, channels=None) -> Result:
    """Register ``moving`` to ``fixed``; the returned transform maps fixed to moving points.

    ``config`` is an ``mplus.config`` v1 dict or JSON file (as used by ``mplus register -c``);
    Primary images come from the arguments. Paired ROI paths in ``inputs`` are
    loaded when neither ROI argument is supplied. Initial transform/landmark and
    channel/prior paths are honored; output paths are not written automatically.

    ``initial`` is any fixed-to-moving transform (linear, B-spline, composite or
    :func:`displacement_transform`). ``landmarks`` is a pair ``(fixed_points, moving_points)`` of
    (N, 3) physical x, y, z mm arrays. B-spline stages use them according to their
    ``initializer``: ``residual`` (default), ``refine`` or ``approximate``.

    ``regularization_weights`` and ``regularization_labels`` are optional scalar images
    in fixed physical space, with independent geometry. Configure bending/rigidity and
    label strengths in each B-spline stage's ``regularization`` object. Both strengths
    default to zero. Alternatively use ``weight_image`` / ``label_image`` file paths
    in that object; do not supply both a path and an array for the same prior.
    """
    f, m = _image(fixed), _image(moving)
    c = _merge(config, preset, threads, seed)
    # Reusable calibration configurations reference their normalized guidance.
    # Explicit label arrays retain precedence; path loading needs optional SimpleITK.
    paths=c.get('inputs',{})
    loaded_label_paths={}
    if fixed_labels is None and moving_labels is None and (paths.get('fixed_labels') or paths.get('moving_labels')):
        import SimpleITK as sitk
        if not paths.get('fixed_labels') or not paths.get('moving_labels'):raise ValueError('configuration requires paired label paths')
        loaded_label_paths={key:os.path.abspath(os.fspath(paths[key])) for key in ('fixed_labels','moving_labels')}
        fixed_labels=sitk.ReadImage(loaded_label_paths['fixed_labels']);moving_labels=sitk.ReadImage(loaded_label_paths['moving_labels'])
    if (fixed_labels is None) != (moving_labels is None):
        raise ValueError("fixed_labels and moving_labels must be given together")
    if c.get('registration', {}).get('debug', {}).get('enabled'):
        provenance=c['registration']['debug'].setdefault('inputs',{})
        for key,value in loaded_label_paths.items():provenance.setdefault(key,value)
        for key,value in (('fixed',fixed),('moving',moving),('fixed_labels',fixed_labels),('moving_labels',moving_labels)):
            if isinstance(value,(str,os.PathLike)):
                provenance.setdefault(key,os.path.abspath(os.fspath(value)))
    c.pop("outputs", None)
    inputs = {k: v for k, v in c.pop("inputs", {}).items() if k in ("initial_transform", "initial_landmarks") and v}
    if inputs:
        c["inputs"] = inputs
    kwargs = {}
    channel_provenance = []
    if channels is not None:
        import hashlib
        specs = {entry['name']: entry for entry in c.pop('channels', [])}
        arrays = []
        fields = ('fixed', 'moving', 'fixed_mask', 'moving_mask', 'spatial_weights', 'backward_weights', 'fixed_labels', 'moving_labels')
        for source in channels:
            source = dict(source)
            name = source['name']
            spec = dict(specs.get(name, {}))
            data = {'name': name}
            for key, value in source.items():
                if key not in fields or value is None or isinstance(value, (str, os.PathLike)):
                    if value is not None: spec[key] = str(value) if isinstance(value, os.PathLike) else value
                    continue
                if spec.get(key): raise ValueError(f'channel {name}: {key} supplied as both path and array')
                image = _image(value)
                array = _labels(image) if key.endswith('labels') else _intensity(image)
                data[key] = (array, image.geometry)
                channel_provenance.append({'channel': name, 'input': key, 'shape': list(array.shape),
                    'spacing': list(image.spacing), 'origin': list(image.origin), 'direction': list(image.direction),
                    'sha256': hashlib.sha256(memoryview(array)).hexdigest()})
                spec[key] = ''
            specs[name] = spec
            arrays.append(data)
        c['channels'] = list(specs.values())
        kwargs['channel_arrays'] = arrays
    if fixed_labels is not None:
        fl, ml = _image(fixed_labels), _image(moving_labels)
        kwargs.update(fixed_labels=_labels(fl), fixed_labels_geometry=fl.geometry,
                      moving_labels=_labels(ml), moving_labels_geometry=ml.geometry)
    if regularization_weights is not None:
        rw = _image(regularization_weights)
        kwargs.update(regularization_weights=_intensity(rw), regularization_weights_geometry=rw.geometry)
    if regularization_labels is not None:
        rl = _image(regularization_labels)
        kwargs.update(regularization_labels=_labels(rl), regularization_labels_geometry=rl.geometry)
    if backward_regularization_weights is not None:
        bw=_image(backward_regularization_weights)
        kwargs.update(backward_regularization_weights=_intensity(bw),backward_regularization_weights_geometry=bw.geometry)
    if backward_regularization_labels is not None:
        bl=_image(backward_regularization_labels)
        kwargs.update(backward_regularization_labels=_labels(bl),backward_regularization_labels_geometry=bl.geometry)
    if landmarks is not None:
        fp, mp = (np.ascontiguousarray(p, dtype=np.float64).reshape(-1, 3) for p in landmarks)
        kwargs.update(fixed_landmarks=fp, moving_landmarks=mp)
    transform, reports, resolved, fits, backward, inverse, pair_report = _mplus.register(_intensity(f), f.geometry, _intensity(m), m.geometry,
                                                         json.dumps(c), initial=initial, return_pair=True, **kwargs)
    def vector(name):
        artifact = pair_report.pop(name, None)
        return None if artifact is None else VectorField(artifact[0], *artifact[1])
    velocity, backward_velocity = vector("_velocity"), vector("_backward_velocity")
    if channel_provenance: pair_report["channel_provenance"] = channel_provenance
    return Result(transform, reports, json.loads(resolved), fits, backward, inverse, pair_report, velocity, backward_velocity)


def warp(image, transform: Transform, reference, interpolation: str = "linear", default_value: float = 0.0) -> Image:
    """Resample ``image`` onto the ``reference`` grid: out(x) = image(T(x)). Returns float32."""
    src, ref = _image(image), _image(reference)
    out = transform.warp(_intensity(src), src.geometry, ref.array.shape, ref.geometry, interpolation, default_value)
    return Image(out, ref.spacing, ref.origin, ref.direction)


def warp_labels(labels, transform: Transform, reference) -> Image:
    """Nearest-neighbour label resampling onto the ``reference`` grid (int16, background 0)."""
    src, ref = _image(labels), _image(reference)
    out = transform.warp_labels(_labels(src), src.geometry, ref.array.shape, ref.geometry)
    return Image(out, ref.spacing, ref.origin, ref.direction)


def displacement_field(transform: Transform, reference) -> np.ndarray:
    """T(x) - x on the reference grid, shape (z, y, x, 3), vector components x, y, z in mm."""
    ref = _image(reference)
    return transform.displacement(ref.array.shape, ref.geometry)


def displacement_transform(displacement, reference) -> Transform:
    """Transform from a dense field u(x) = T(x) - x, shape (z, y, x, 3), on the ``reference`` grid."""
    ref = _image(reference)
    u = np.ascontiguousarray(displacement, dtype=np.float64)
    if u.shape != tuple(ref.array.shape[:3]) + (3,):
        raise ValueError(f"displacement shape {u.shape} does not match reference {ref.array.shape[:3]} + (3,)")
    return Transform.from_displacement(u, ref.geometry)


def read_transform(path) -> Transform:
    return Transform.read(os.fspath(path))


def to_sitk_transform(transform: Transform):
    """Equivalent SimpleITK transform (AffineTransform, BSplineTransform or CompositeTransform)."""
    import SimpleITK as sitk

    parts = []
    for c in transform.components():
        if "matrix" in c:
            parts.append(sitk.AffineTransform(c["matrix"], c["translation"], c["center"]))
        elif c["type"].startswith("BSplineTransform"):
            t = sitk.BSplineTransform(3, 3)
            t.SetFixedParameters(c["fixed_parameters"])
            t.SetParameters(c["parameters"])
            parts.append(t)
        elif c["type"].startswith("DisplacementFieldTransform"):
            t = sitk.DisplacementFieldTransform(3)
            t.SetFixedParameters(c["fixed_parameters"])
            t.SetParameters(c["parameters"])
            parts.append(t)
        else:
            raise ValueError(f"no SimpleITK equivalent for {c['type']}")
    return parts[0] if len(parts) == 1 else sitk.CompositeTransform(parts)


def jacobian_determinants(transform, reference, step_mm=.01):
    """Dense physical Jacobian determinant map; numerical physical difference step in mm."""
    ref=_image(reference)
    return Image(transform.jacobian(ref.array.shape,ref.geometry,step_mm),ref.spacing,ref.origin,ref.direction)


def round_trip_errors(forward, backward, reference):
    """Norm of backward(forward(x))-x in mm. Outside finite fields: NaN."""
    ref=_image(reference)
    return Image(forward.round_trip(backward,ref.array.shape,ref.geometry),ref.spacing,ref.origin,ref.direction)


def invert_transform(transform, source, target, tolerance_mm=1e-5):
    """Return (inverse_or_None, report); analytic or numerically validated target-node inverse.

    Independent backward registration is returned separately by register's result.
    Positive sampled Jacobians are a necessary numerical check, not a global proof.
    """
    src,dst=_image(source),_image(target)
    return transform.inverse(src.array.shape,src.geometry,dst.array.shape,dst.geometry,tolerance_mm)


def calibrate(fixed, moving, config=None, **kwargs):
    """Bounded native calibration; requires output directory and optional SimpleITK."""
    from .calibration import calibrate as run
    return run(fixed, moving, config, **kwargs)


def hardware_info(device=0):
    """Actual CPU/RAM and CUDA availability, without claiming acceleration."""
    return json.loads(_mplus.calibration_hardware(device))


def capabilities():
    """Native feature catalog; resolve_config performs contextual validation."""
    return json.loads(_mplus.capabilities())


def configuration_schema():
    """Generated editor types/defaults. Native preflight remains authoritative."""
    return json.loads(_mplus.configuration_schema())


def inspect_transform(transform, direction='unspecified'):
    return json.loads(transform.inspect(direction))


def regrid_transform(transform, reference, *, grid_mm, tolerance_mm, sampling_mm=0):
    """Fit onto an explicit B-spline grid, rejecting excessive error or sampled folds."""
    ref = _image(reference)
    fitted, report = transform.regrid(ref.array.shape, ref.geometry, grid_mm, tolerance_mm, sampling_mm)
    return fitted, json.loads(report)


def assess_transform(transform, fixed, moving, *, fixed_labels, moving_labels, settings):
    """Shared native anatomical/map QC of an existing map; no optimization."""
    f, m, fl, ml = map(_image, (fixed, moving, fixed_labels, moving_labels))
    return json.loads(_mplus._assess(transform, f.array.shape, f.geometry, m.array.shape, m.geometry,
        json.dumps(settings), _labels(fl), fl.geometry, _labels(ml), ml.geometry))


def auto_register(fixed, moving, **kwargs):
    from .workflow import auto_register as run
    return run(fixed, moving, **kwargs)


def calibrate_dataset(manifest, **kwargs):
    from .dataset import calibrate_dataset as run
    return run(manifest, **kwargs)


__all__ += ['capabilities', 'configuration_schema', 'inspect_transform', 'regrid_transform',
            'assess_transform', 'auto_register', 'calibrate_dataset']
