# Mplus registration configurator

For the separate C/P research analysis, open
[the bone shape command builder](../cp_shape_configurator.html). It produces
frozen study commands and Python API examples; shape-study options do not enter
native registration JSON. See [methods and validation](cp_shape_modelling.md).

An optional **ROI surface alignment → B-spline** stage now has a dedicated
editor, physical units, actual defaults and an explicit missing-ROI policy.
It requires a rebuilt native engine and matching Python extension; optimized
integration validation remains pending. See [surface-stage scope and owner
validation](roi_surface_stage.md). It uses CPU processing with native rollback,
and does not accept image optimizer/metric controls on that stage.

Open `mplus_configurator.html` in a browser on Linux or Windows. The page runs locally and generates an `mplus.config` JSON file; it does not run registration or check that input files exist. Import an existing JSON file before editing it. Preset-only configurations and fields not shown in the form are preserved when imported. Changing a stage's transform explicitly replaces that stage; changing optimizers asks before discarding incompatible optimizer-specific options.

The form includes stage transforms and optimizers, pyramid levels, all metrics in the current native build, direction and inverse settings, initialization, quality safeguards, history, calibration, regularization and channels. Expand **More stage settings** for metric-specific and optimizer settings and **Registration modes & advanced configuration** for global controls. Backward stage arrays, channel metric definitions, tissue maps and point arrays can be entered as JSON. The native parser is the source of truth: always download the configuration and run the displayed `mplus register -c ... --dry-run` with the same build that will do the registration. Dry-run does not prove numerical convergence or quality.

For symmetric registration, the current native implementation accepts a single multiresolution B-spline or SVF stage in each direction. Independent bidirectional registration supports staged workflows; an independently optimized backward map is not necessarily the inverse of the forward map. ANTS neighborhood correlation and joint-histogram MI require RSGD. Labels used for initialization or optimization are not independent accuracy measurements.

For visual debugging, the **Debug images and registration history** panel enables checkpoint recording and creates Linux/Windows commands for the separate `mplus-debug` renderer and optional GIF animation. It can select an image axis and slice, choose a 2 × 3 landscape or 3 × 2 portrait panel layout, compare fixed and warped ROIs in separate overlap and contour panels, and optionally export full 3D warps and fields. Open `mplus_debug_viewer.html` and choose the rendered frames folder to browse and play its images locally. The ROI and image inputs must match the recorded history. Renderer options are page-local and do not modify the registration JSON; use a fresh history and frames directory for each run. Executable paths are also page-local: use the executable-path controls if the commands are not on PATH. In this workspace, from the registrationSuite directory, the current binaries are `./build-v21-cpu-gate/bin/mplus` and `./build-v21-cpu-gate/bin/mplus-debug`. New renderer flags require rebuilding `mplus-debug`, independently of the Python wheel. See `docs/offline_debug.md` for interpretation, resource limits and playback details.

The Python panel generates a Nanobind example that reads the same JSON, loads input images and labels, and saves requested supported outputs from the returned objects. Python has in-memory inputs for channels, transforms, landmarks and prior maps in addition to the path-based JSON settings. See `src/python/mplus/__init__.py` and `docs/image_channels.md`. The generated example needs the current Nanobind package, which can differ from the native CLI binary. Check which package is imported:

```sh
python -c "import mplus, inspect; print(mplus.__file__); print(inspect.signature(mplus.register))"
```

The default `able` environment contains an older installed Mplus package. The current isolated CPU package and its audit commands are documented in [the release completion review](pre_release_completion.md); the older `build-v21-gpu/python` extension also requires rebuilding before current-feature use. Select or install a matching package before using newer features. See `docs/installation_v21.md` for build/install instructions. Do not assume that different CLI and Python builds have identical features.

## Safeguard and stopping workflow

The visible **Acceptance and fallback plan** panel explains what is restored and
exposes independent bidirectional stage-pair checkpoints. Each stage now has a
visible **Stopping and monitoring** section for native gradient criteria and
off/report-only/motion modes, with physical units and patience. Current-source
native changes require rebuilding the CLI and Python extension; paired rollback
acceptance is pending the [owner handoff](stage_safeguard_execution.md). Python
users can use `mplus.configure_safeguards` and `mplus.explain_config` to produce and
inspect the same resolved JSON without registration.

The [optimizer and sequence expansion](optimizer_and_sequence_expansion.md) adds
linear optimizer choices, positive per-axis scale, explicit compose/replace handoff
and Python `configure_sequence`. Repeated stages receive unique names when added
or duplicated in the form. New native runtime acceptance remains pending; these
choices require rebuilding the matching CLI and Python package.

## Updating native default values

The standalone page embeds defaults captured from the local native resolver. After building a newer executable, update the known templates with:

```sh
python3 refresh_mplus_configurator_defaults.py --mplus /absolute/path/to/mplus
```

This updates known default values and known optimizer and metric templates. It does **not** discover or integrate newly added feature names or compatibility rules. Review the page, `src/core/include/mplus/Config.h`, native tests and Python API when a feature is added, and validate representative generated configurations with that build. The editable JSON remains available for supported settings before a dedicated control is added.

## Calibration workflow

The **Choose registration settings automatically** panel downloads a separate
`mplus_calibration.json` and produces a matching command and Python example.
Automatic mode uses native named profiles in place of the stages in the editor;
expert mode compares the current stages. Input paths, backend, initialization and
owner quality thresholds are retained. Time and RAM limits are explicit. The
ordinary registration JSON remains available separately.

Calibration currently uses Linux process control. Windows users must run it inside
WSL with Linux paths and a matching Linux package. The page does not imply native
Windows calibration support. Inspect `quality_report.json`: no acceptable candidate
is a valid failed outcome. Reuse `selected_transform` to avoid rerunning registration;
selected JSON retains the actual winning probe resolution and its asset references.

Only parameters used by each physical metric are displayed in its options. Huber
and Charbonnier use `delta` in intensity units; `epsilon` is a stability floor for
LNCC/MIND. Other imported JSON fields are retained for review, even when not shown.

Check snapshot drift without rewriting the page:

```sh
python3 refresh_mplus_configurator_defaults.py --mplus /path/to/mplus --check
python3 audit_mplus_interfaces.py --mplus /path/to/mplus
```

Run the second command with the Python package intended for release. It compares
native and Python resolved settings and rejection behavior, plus the HTML default
snapshot. It performs no registrations. See [the current completion
checklist](pre_release_completion.md) for evidence and package selection.
