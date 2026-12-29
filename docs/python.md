# Installation and Python/Pyable

Build requirements: ITK **5.4.8** CMake package, C++17 compiler, CMake, Python
≥3.8, scikit-build-core and nanobind (declared build requirements). Runtime NumPy;
SimpleITK for file inputs/calibration; Pillow for optional GIF animation. No public
pip distribution or GPU wheel availability is assumed. Use an isolated environment
and install this source checkout as in [README](../README.md). The wheel includes
the extension and the native CLI/renderer; Python entry points only exec binaries.
Final isolated packaging acceptance is owner-run.

For a wheel without changing any default installation:

```sh
ITK_DIR=/path/to/ITK-5.4.8-build python -m pip wheel . --no-deps -w workspace/wheels
python -m pip install --no-deps --target workspace/installed workspace/wheels/mplus-*.whl
export PYTHONPATH="$PWD/workspace/installed"
export PATH="$PWD/workspace/installed/bin:$PATH"
python -c 'import mplus; print(mplus.__version__, mplus.__file__)'
mplus --version
```

Install matching Pyable `mplus-integration` source into the same isolated environment
(or build/install its wheel with `--target`). Existing `able` was still Mplus
2.0.0.dev0 / Pyable 3.0.2 when inspected; it is deliberately not promoted here.
Build-tree development uses `PYTHONPATH=workspace/builds/final-cpu/python:PATH_TO_PYABLE`.
Record actual native/wrapper/Pyable paths and source revisions before comparisons.

Development host: `development-host`, Dell Precision 5520, Linux 6.8.0-54, GCC 13.3,
CMake 3.28.3 and able Python 3.10.20. The Quadro M1200 has 4 GiB (SM 5.0,
driver 565.77). These identify the observed machine, not certified performance
on other systems. Exact paths/hashes are in the [final evidence](validation/v21_final_f1f5.json).

## Shared API

```python
import mplus
from pyable import mplus_backend

config = mplus.resolve_config({"preset": "similarity+bspline"})
print(mplus.capabilities(), mplus.configuration_schema())
result = mplus.register(fixed, moving, config,
                        fixed_labels=fixed_roi, moving_labels=moving_roi)
registered = mplus.warp(moving, result.transform, fixed)
# Optional thin Pyable consumer:
# result = mplus_backend.register(fixed, moving, config=config, ...)
```

Inputs accept scalar SimpleITK images, `mplus.Image`, NumPy arrays, Imaginable
objects or file paths. NumPy is `[z,y,x]`; geometry uses spacing/origin/direction
in ITK `[x,y,z]` order. Labels must fit int16 and contain integer values. Explicit
positive IDs establish corresponding anatomy; integers do not infer identities.
Paired ROI grids may differ from intensity grids and normalize in native setup.

`Result` exposes transform, backward/inverse when requested, reports, resolved
config, fit reports and `pair_report` (initialization, attempts, QC, budget,
rollback, history). Independent backward registration is distinct from inversion.
Directional prior arrays and channel inputs stay in their own physical domains.
`mplus.configure_anatomical`, `configure_recovery`, `configure_safeguards`,
`configure_sequence` and `roi_surface_stage` build configurations; native preflight
owns support and no Python helper optimizes independently.

`mplus.auto_register(...)`, `mplus.calibrate(...)`, `mplus.calibrate_dataset(...)`
use the same native planner and isolated coordinator. Pyable `mplus_backend`
forwards these helpers, capabilities/schema and transform tools. Automatic output
reuses the exact selected map. [Budgets, manifests and resume](workflows.md).

```python
info = mplus.inspect_transform(result.transform, direction="fixed-to-moving")
fitted, fit = mplus.regrid_transform(result.transform, fixed,
                                     grid_mm=30, tolerance_mm=0.1)
quality = mplus.assess_transform(result.transform, fixed, moving,
    fixed_labels=fixed_roi, moving_labels=moving_roi,
    settings={"enabled": True, "reject": False, "tissues": {"1": {}, "2": {}}})
```

Assessment reuses native QC without optimization. Regridding fits coefficients,
checks independent physical probes and sampled Jacobians, and rejects excessive
error; it does not create an inverse. `to_sitk_transform` preserves supported ITK
maps for resampling. Velocity coefficients and displacement fields are different.

## Native, Windows and Docker

```sh
cmake -S src -B workspace/builds/native -DCMAKE_BUILD_TYPE=Release \
  -DITK_DIR=/path/to/ITK-5.4.8-build -DBUILD_TESTING=OFF
cmake --build workspace/builds/native --target mplus mplus-debug --parallel 2
cmake --install workspace/builds/native --prefix "$PWD/workspace/native-install"
```

Optional CUDA: configure `MPLUS_ENABLE_CUDA=ON` with a compatible CUDA toolkit
and explicit `CMAKE_CUDA_ARCHITECTURES` or supported native detection. Core CPU-only
operation is retained. Do not infer GPU speed from build success or advertise
unsupported placements. See [execution limits](architecture.md).

Windows native builds need matching ITK/MSVC/Python architectures. HTML emits
PowerShell quoting, but native Windows installation has not been validated on this
Linux host. Linux/macOS calibration uses POSIX process control; Windows users need
WSL and a Linux installation for `auto`/`calibrate`. Expert native registration is
separate from that orchestration restriction.

The optional `Dockerfile` now builds ITK5 and the modern native CLI/renderer:
`docker build -t mplus:local .`. This is an owner-run build, not a verified published
image. It does not install the Python calibration coordinator. CI is manual/build-only;
no image publication or default installation promotion is authorized.
