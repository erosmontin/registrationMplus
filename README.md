# Mplus

Physical 3-D image registration with ITK **5.4.8 / C++17**, one native engine,
CPU/selective CUDA/hybrid execution, anatomical initialization, finite recovery
and an offline registration viewer. **v2.1 is a release candidate, not approved
for release.** Useful real-image deformation and final installed packages remain
owner validation gates; a successful exit or rigid fallback is insufficient.

## Install from source in an isolated environment

No published package or prebuilt GPU wheel is assumed. Provide a built/installed
ITK 5.4.8 CMake package and a C++17 compiler. Do not replace an existing environment
until you have reviewed validation results.

```sh
python3 -m venv workspace/venv
. workspace/venv/bin/activate
python -m pip install --upgrade pip
ITK_DIR=/path/to/ITK-5.4.8/lib/cmake/ITK-5.4 python -m pip install '.[calibration,visualization]'
mplus --version
python -c 'import mplus; print(mplus.__version__, mplus.__file__)'
```

The wheel builds the extension **and the same native `mplus` / `mplus-debug`
executables**. Python command shims only launch these binaries. This packaging
change still needs the final isolated-wheel owner check. For Pyable, install its
matching `mplus-integration` source into this environment; it is a thin optional
consumer. [Native, Windows, Docker and installation details](docs/python.md).

## Register

Bounded automatic registration, optionally with corresponding ROIs:

```sh
mplus auto fixed.nii.gz moving.nii.gz --output workspace/runs/auto-01 --seconds 60
mplus auto fixed.nii.gz moving.nii.gz --fixed-labels fixed_roi.nii.gz \
  --moving-labels moving_roi.nii.gz --output workspace/runs/auto-roi-01 --seconds 120
```

Automatic calibration requires Linux/macOS process control; use WSL on Windows.
It reuses the exact selected probe/refinement map, resamples the original moving
image, writes reusable resolved JSON and reports the actual optimization
resolution. `fallback_or_linear_only` is explicitly different from an accepted
deformable stage; neither establishes clinical accuracy. Completed matching jobs
resume with `--resume`, without repeating optimization.

For an explicit native pipeline:

```sh
mplus register fixed.nii.gz moving.nii.gz --preset similarity+bspline \
  -o workspace/runs/registered.nii.gz -t workspace/runs/transform.h5
mplus register -c examples/config/single_pair.json --dry-run
mplus register -c examples/config/single_pair.json --progress
mplus capabilities > workspace/logs/capabilities.json
mplus schema > workspace/logs/config-schema.json
```

Open [the local configurator](mplus_configurator.html) for native defaults,
selects, stage ordering, anatomical safeguards, two-scale objectives and quoted
Linux/PowerShell commands. It creates JSON locally; native preflight validates
complete combinations. [Configuration and directions](docs/configuration.md).

```python
import mplus
from pyable import mplus_backend  # optional
result = mplus.register(fixed, moving, {"preset": "similarity+bspline"})
registered = mplus.warp(moving, result.transform, fixed)
# Same native implementation:
# result = mplus_backend.register(fixed, moving, config=config)
print(result.reports, result.pair_report)
```

Arrays use `[z,y,x]`; geometry and points use physical `[x,y,z]` millimetres.
The registration map goes **fixed points → moving points**. ITK uses it to pull
moving samples onto the fixed output grid. An independently registered backward
map is not automatically an inverse.

## Inspect and debug saved work

```sh
mplus transform inspect workspace/runs/transform.h5 --direction fixed-to-moving
mplus-debug workspace/runs/history --out workspace/runs/frames --annotate --separate-windows
python -m mplus.animate workspace/runs/frames --output workspace/runs/registration.gif
```

Enable optional native history before registration. Rendering is offline, PNG
only, with separate ROI panels, landscape/portrait layouts and parameter plots.
Open [the local viewer](mplus_debug_viewer.html). [History contracts](docs/debug.md).

Current documentation: [configuration](docs/configuration.md),
[architecture/ITK/execution](docs/architecture.md), [Python/install](docs/python.md),
[calibration/transform I/O](docs/workflows.md), [debug](docs/debug.md),
[validation and limitations](docs/validation.md). Development follows
[ROADMAP.md](ROADMAP.md) and [AGENTS.md](AGENTS.md).
[License](LICENSE), [third-party notices](THIRD_PARTY_NOTICES.md),
[citation](CITATION.cff). Segmentation, cartilage analysis, shape modeling and
radiomics belong in downstream applications.

Optional external initialization: [Polaffini interoperability](docs/polaffini.md).
