# Installing the unpublished v2.1 candidate

The frozen v2.0 branch is unchanged. This checkout reports `2.1.0.dev0`; no merge,
tag, registry upload or public release is authorized. Tested locally: Linux x86-64,
GCC13.3, C++17, ITK5.4.8, Python3.10, Nanobind3.1 and CUDA12.6/Quadro M1200(sm50).
Version requirements in package metadata are not a tested compatibility matrix.
Use a separate prefix/environment from v2.0. Existing container recipes are historical.

## Native CPU installation

Provide an existing ITK5.4.8 CMake package with image/transform IO. CMake3.16+ and a
C++17 compiler are required. OpenMP is optional. Boost program_options is only
needed when building historical CLIs with `MPLUS_BUILD_LEGACY=ON`.

```sh
cd /data/PROJECTS/registrationSuite
cmake -S src -B build-v21-install -DCMAKE_BUILD_TYPE=Release \
  -DITK_DIR=/data/SRC/itk/ITK-5.4.8-build \
  -DMPLUS_BUILD_LEGACY=OFF -DMPLUS_BUILD_PYTHON=OFF \
  -DMPLUS_ENABLE_CUDA=OFF -DBUILD_TESTING=OFF
cmake --build build-v21-install -j1
cmake --install build-v21-install --prefix "$HOME/.local/mplus-v21"
export PATH="$HOME/.local/mplus-v21/bin:$PATH"
mplus --version
mplus register fixed.nii.gz moving.nii.gz --config settings.json
```

C++ consumers use `find_package(Mplus 2 CONFIG REQUIRED)` and `Mplus::core`, with
`CMAKE_PREFIX_PATH` pointing to the prefix and a compatible `ITK_DIR`. Installed
headers and CMake exports were staged locally; the owner all-target CPU/CUDA regression handoff also passed its separate-consumer
and legacy installation checks. A partial build cannot install
unbuilt historical executables: build all targets before a full legacy installation.

## Python and Pyable

The native ITK development package is required; the PyPI `itk` module is not its
replacement. Use an already provisioned virtual environment or create one first.

```sh
python -m pip install scikit-build-core nanobind numpy SimpleITK Pillow
cd /data/PROJECTS/registrationSuite
ITK_DIR=/data/SRC/itk/ITK-5.4.8-build CMAKE_BUILD_PARALLEL_LEVEL=1 \
  python -m pip install --no-build-isolation '.[calibration,visualization]'
python -m pip install /data/PERSONALPROJECTS/myPackages/pyable
python -c 'import mplus; print(mplus.__version__, mplus.hardware_info())'
export MPLUS_PYTHON="$(command -v python)"
```

Pyable retains its normal dependencies, including its existing pynico dependency;
Mplus is optional and must be installed locally until an approved release exists.
Installing `pyable[mplus]` alone does not make this unpublished candidate available
on a public index. Local wheels are platform-specific; preserve compatible ITK,
C++/OpenMP/CUDA runtime libraries. No manylinux, Windows or macOS certification.

```python
from pyable import Imaginable
fixed = Imaginable('fixed.nii.gz')
moving = Imaginable('moving.nii.gz')
settings = {'backend': 'cpu', 'stages': [{'transform': 'bspline',
    'metric': {'mi': {'weight': 1}}}]}
warped, transform, result = moving.registerTo(
    fixed, backend='mplus', config=settings, return_result=True)
print(result.pair_report)
# Additional physical channels: channels=[{'name':'T2','fixed':fixed_t2,
# 'moving':moving_t2,'metric':{'mi':{'weight':1}}}]
# Explicit, potentially expensive owner workflow:
# report = moving.calibrateTo(fixed, config=settings,
#     output='runs/calibration-001', seconds=120,
#     labels=moving_roi, other_labels=fixed_roi)
```

Use `python -m mplus.animate debug/run-001 --output debug/run-001.gif` for snapshots.
See [calibration](calibration.md), [channels](image_channels.md),
[metrics](physical_metrics.md) and [debug](adaptive_debug.md).

## Optional CUDA

Use CMake3.18+ with explicit architectures (3.24+ for the default `native` option).
Add `-DMPLUS_ENABLE_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=50` for the tested laptop
build. Select architectures matching deployment hardware rather than copying50
on modern systems. Python builds accept the same settings through scikit-build's
`CMAKE_ARGS`. CUDA12.6 is the only locally tested toolkit here; the compiler and
toolkit must still support the requested architecture. Other toolkits/devices are
untested, not certified. Runtime capability/free-VRAM reports do not prove support.

Change `backend` to `cuda`, `hybrid` or `auto`; configure `gpu.device` and
`gpu.memory_limit_mb` when needed. Reports identify actual component placement.
CPU-only builds remain supported. Auto remains conservative without workload speed
and parity evidence; experimental NGF is excluded. Optimizers, new physical metrics,
SVF integration/adjoints and inverse consistency remain CPU components. Per-context
caps do not reserve whole-process RAM/VRAM. See [hybrid execution](hybrid_execution.md).

Development tests may set `-DMPLUS_PYABLE_SOURCE=/path/to/current/pyable` to test this
checkout rather than an unrelated installed Pyable version. Owner full builds, CTest and isolated wheel installation passed for the recorded
Linux environment; see the completed candidate owner review.


## Standalone offline visualization

The modern shared registration path records lightweight native history; render it
separately after registration. Build/install the native executable without Pyable:

```sh
cmake --build build-v21-cpu-gate --target mplus-debug -j1
cmake --install build-v21-cpu-gate --prefix "$HOME/.local" --component visualization
"$HOME/.local/bin/mplus-debug" history-001 --out frames-001 --annotate
python -m mplus.animate frames-001 --output registration.gif
```

Use your configured build directory. The Python-only wheel does not include
`mplus-debug`; install this native component separately. GIF generation uses optional
Pillow. See [history/provenance/settings](offline_debug.md). The historical full-build
and wheel evidence above predates this continuation: affected native/module/Pyable
checks pass locally, while the final package/full-suite gate remains owner-run.
