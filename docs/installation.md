# v2 candidate installation

Supported and locally checked baseline: Linux x86-64, ITK **5.4.8**, GCC 13.3,
C++17, CMake, OpenMP, Python 3.10, NumPy, SimpleITK 2.5.5 and Nanobind 3.1.
Python metadata permits older versions; that is not evidence of a tested matrix.
Keep the ITK4/1.3 reference in a separate build and installation prefix.
Version remains `2.0.0.dev0`; no release or registry upload is authorized.

## Native library and command line

Supply an existing ITK 5.4.8 CMake package built with the required image/transform
IO modules. Boost program_options is required for the historical CLIs; turn
`MPLUS_BUILD_LEGACY=OFF` to omit those binaries. OpenMP is optional; an installed
CMake package requests it only when the producing build used it.

```bash
cmake -S src -B build-v2 -DCMAKE_BUILD_TYPE=Release \
  -DITK_DIR=/path/to/ITK-5.4.8-build \
  -DMPLUS_BUILD_LEGACY=ON -DMPLUS_BUILD_PYTHON=ON \
  -DPython_EXECUTABLE="$(command -v python)" -DMPLUS_ENABLE_CUDA=OFF
cmake --build build-v2 -j 3
ctest --test-dir build-v2 --output-on-failure
cmake --install build-v2 --prefix /path/to/mplus-v2
/path/to/mplus-v2/bin/mplus --help
```

Downstream C++ projects use `find_package(Mplus 2 CONFIG REQUIRED)` and link
`Mplus::core`; set `CMAKE_PREFIX_PATH` to the installation prefix and `ITK_DIR`
to the compatible dependency. CTest includes an actual separate consumer build.
Installed headers still require ITK and the compiler's OpenMP runtime where used.

## Local Python wheels

Build tools are explicit; use a virtual environment. ITK is a native build
prerequisite, not the PyPI `itk` module. The Mplus wheel contains the Python
wrapper and Nanobind extension; install the native command line separately.

```bash
python -m pip install scikit-build-core nanobind numpy SimpleITK
ITK_DIR=/path/to/ITK-5.4.8-build CMAKE_BUILD_PARALLEL_LEVEL=2 \
  python -m pip wheel --no-build-isolation --no-deps -w /path/to/wheels .
python -m pip install /path/to/wheels/mplus-2.0.0.dev0-*.whl
python -c 'import mplus; print(mplus.__version__, mplus.preset_names())'
```

These are local, platform-specific wheels, not certified manylinux/macOS/Windows
artifacts. Inspect `ldd` on the extension and preserve compatible native runtime
libraries; shared ITK builds can require their library paths at import time.
No auditwheel repair or cross-platform portability claim is made.
Source distributions exclude the historical tracked image datasets; Pyable
source distributions include only its package and build/readme/license metadata.
Do not redistribute example MRI files as part of either package.

From the Pyable checkout:

```bash
python -m pip install hatchling
python -m pip wheel --no-build-isolation --no-deps -w /path/to/wheels .
python -m pip install /path/to/wheels/pyable-3.1.2-*.whl
```

Normal Pyable dependencies remain required (including its existing Git dependency
on pynico); `--no-deps` is for an already provisioned environment. Mplus stays
optional. Install the local Mplus wheel first, then optionally request
`pyable[mplus]`. No claim is made that the unpublished Mplus candidate can be
resolved from a public index. `moving.registerTo(fixed, backend="mplus")` returns
the existing two-tuple; add `return_result=True` for reports and paired artifacts.

## CUDA and containers

For the frozen v2.0 candidate, `MPLUS_ENABLE_CUDA=ON` builds the optional seeded label-distance transform kernel.
It does **not** move the registration optimizer, all metrics, bending/rigidity,
symmetric registration, resampling or SVF integration onto the GPU. SVF rejects
CUDA. This candidate gate checks CPU only; CUDA compilation, device compatibility,
VRAM and patient performance remain unverified. Keep this backend experimental.

The existing Docker/Singularity recipes and release-triggered Docker workflow
are historical ITK4 artifacts, not v2 installation instructions. Do not publish
them as v2 images. No container, GPU or hosted CI run was executed for this gate.
The local source/wheel checks below are the release evidence, not that workflow.

On `v2.1-dev`, the shared CUDA context and cubic B-spline MSE pipeline add optional
GPU transformation evaluation, interpolation and sparse derivatives. See
[CUDA B-spline installation and limitations](cuda_bspline.md) for CUDA12.6,
architecture50 (Quadro M1200), `cpu`/`cuda`/`auto`, device/memory selection and
actual execution reports. [MI/NMI CUDA](cuda_mattes.md) uses the same build and
backend controls, with sparse histogram derivatives and documented restrictions.
CPU-only builds remain supported. The frozen v2.0
artifacts are preserved; no v2.1 GPU wheel/container is published by this gate.

Project and inherited attributions are complete in [LICENSE](../LICENSE) and
[the dependency inventory](../THIRD_PARTY_NOTICES.md). Verbatim upstream notices
are included in source archives, `mplus/licenses` inside wheels and
`share/licenses/Mplus` in native installations. Owner release approval is still
required; no platform portability or automatic publication is implied.

## Isolated installation for this local candidate

Do not alter the environment used by an outstanding benchmark. With an existing
provisioned Python environment, create a separate environment that can see its
existing dependencies, then install the two local wheels without index access:

```bash
python -m venv --system-site-packages /path/to/review-venv
/path/to/review-venv/bin/python -m pip install --ignore-installed --no-index --no-deps \
  /path/to/final-wheels/mplus-2.0.0.dev0-*.whl \
  /path/to/final-wheels/pyable-3.1.2-*.whl
```

`--system-site-packages` reuses dependencies of that Python interpreter.
`--ignore-installed` forces the requested local candidate into this new environment
even when an inherited package has the same version. It does not alter the parent
environment when used with this new virtual environment's interpreter. In a
clean environment, install the normal dependencies first using the source-build
instructions above. Do not assume `pyable[mplus]` can obtain an unpublished wheel.

```python
import SimpleITK as sitk
from pyable.imaginable import Imaginable
fixed = Imaginable(image=sitk.ReadImage("fixed.nii.gz"))
moving = Imaginable(image=sitk.ReadImage("moving.nii.gz"))
registered, transform, result = moving.registerTo(
    fixed, backend="mplus", config={"preset": "similarity+bspline"},
    return_result=True)
sitk.WriteImage(registered.getImage(), "registered.nii.gz")
sitk.WriteTransform(transform, "forward.h5")
print(result.reports)
```

The transform maps fixed physical points to moving physical points. The image is
resampled onto the fixed grid. Omitting `return_result=True` preserves the existing
two-tuple. Advanced priors and output choices remain explicit in versioned JSON.

The historical Docker publication job now skips `v2.*`/`2.*` release tags.
It remains available for historical releases; no uncertified v2 container is
automatically published by that recipe. No hosted workflow was run here.
