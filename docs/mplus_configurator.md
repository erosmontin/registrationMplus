# Mplus registration configurator

Open `mplus_configurator.html` in a browser on Linux or Windows. The page runs locally and generates an `mplus.config` JSON file; it does not run registration or check that input files exist. Import an existing JSON file before editing it. Preset-only configurations and fields not shown in the form are preserved when imported. Changing a stage's transform explicitly replaces that stage; changing optimizers asks before discarding incompatible optimizer-specific options.

The form includes stage transforms and optimizers, pyramid levels, all metrics in the current native build, direction and inverse settings, initialization, quality safeguards, history, calibration, regularization and channels. Expand **More stage settings** for metric-specific and optimizer settings and **Registration modes & advanced configuration** for global controls. Backward stage arrays, channel metric definitions, tissue maps and point arrays can be entered as JSON. The native parser is the source of truth: always download the configuration and run the displayed `mplus register -c ... --dry-run` with the same build that will do the registration. Dry-run does not prove numerical convergence or quality.

For symmetric registration, the current native implementation accepts a single multiresolution B-spline or SVF stage in each direction. Independent bidirectional registration supports staged workflows; an independently optimized backward map is not necessarily the inverse of the forward map. ANTS neighborhood correlation and joint-histogram MI require RSGD. Labels used for initialization or optimization are not independent accuracy measurements.

For visual debugging, the **Debug images and registration history** panel enables checkpoint recording and creates Linux/Windows commands for the separate `mplus-debug` renderer and optional GIF animation. It can select an image axis and slice, choose a 2 × 3 landscape or 3 × 2 portrait panel layout, compare fixed and warped ROIs in separate overlap and contour panels, and optionally export full 3D warps and fields. Open `mplus_debug_viewer.html` and choose the rendered frames folder to browse and play its images locally. The ROI and image inputs must match the recorded history. Renderer options are page-local and do not modify the registration JSON; use a fresh history and frames directory for each run. Executable paths are also page-local: use the executable-path controls if the commands are not on PATH. In this workspace, from the registrationSuite directory, the current binaries are `./build-v21-cpu-gate/bin/mplus` and `./build-v21-cpu-gate/bin/mplus-debug`. New renderer flags require rebuilding `mplus-debug`, independently of the Python wheel. See `docs/offline_debug.md` for interpretation, resource limits and playback details.

The Python panel generates a Nanobind example that reads the same JSON, loads input images and labels, and saves requested supported outputs from the returned objects. Python has in-memory inputs for channels, transforms, landmarks and prior maps in addition to the path-based JSON settings. See `src/python/mplus/__init__.py` and `docs/image_channels.md`. The generated example needs the current Nanobind package, which can differ from the native CLI binary. Check which package is imported:

```sh
python -c "import mplus, inspect; print(mplus.__file__); print(inspect.signature(mplus.register))"
```

At the time this page was updated, the `able` environment's installed package on the development machine was older than the v2.1 build and did not expose backward result fields; a current build was available under `build-v21-gpu/python`. Select or install a matching package before using newer features. See `docs/installation_v21.md` for build/install instructions. Do not assume that different CLI and Python builds have identical features.

## Updating native default values

The standalone page embeds defaults captured from the local native resolver. After building a newer executable, update the known templates with:

```sh
python3 refresh_mplus_configurator_defaults.py --mplus /absolute/path/to/mplus
```

This updates known default values and known optimizer and metric templates. It does **not** discover or integrate newly added feature names or compatibility rules. Review the page, `src/core/include/mplus/Config.h`, native tests and Python API when a feature is added, and validate representative generated configurations with that build. The editable JSON remains available for supported settings before a dedicated control is added.
