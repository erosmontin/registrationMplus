# Mplus attribution and dependency notices

Mplus project contributions: Copyright 2023–2026 Eros Montin and contributors,
MIT license, [LICENSE](LICENSE). Attribution follows `contributors.txt` and the
repository history beginning in 2023; this replaces unfilled template fields.
It does not replace copyrights or licenses on inherited source files.

| Component | Notice and distribution scope |
|---|---|
| ITK5.4.8 | Apache2.0; retain ITK LICENSE/NOTICE and vendored dependency notices |
| Legacy NGF/ITK-derived files | Preserve original ISC/Insight Consortium file headers; historical ITK3.20.1 BSD copyright and VTK/VXL notices included |
| nlohmann JSON | Niels Lohmann MIT notice, retained in vendored source and notices |
| Nanobind3.1 | Wenzel Jakob BSD3-clause notice, included for the linked Python extension |
| Boost | BSL1.0 and package-specific attributions; retained historical CLI dependency notices; no current Boost CLI dependency |
| GCC libstdc++/libgomp | GCC runtime notices and runtime library exception; not a blanket license for Mplus |
| glibc/platform loader | System runtime, separately installed; system redistribution terms apply if bundled |

Verbatim upstream/package notices and their origins are in
`src/third_party/licenses/`. ITK's third-party notices cover, among others,
image/transform IO dependencies. They are supplied in source archives, under
`mplus/licenses` in Python wheels, and under `share/licenses/Mplus` in native
installations. The legacy BSD notice was obtained from the official ITK3.20.1
archive, rather than relicensing inherited NGF code as MIT or Apache.

NumPy and optional SimpleITK, and Pyable's Python dependencies, remain separately
installed packages; preserve their own notices when redistributing an environment.
The locally prepared benchmark runtime is a private engineering snapshot, not a
portable binary distribution. Published platform wheels/containers would need
an artifact-specific linkage/redistribution check; none is published here.

Maintainer attribution is complete for this local candidate. Owner approval of
the release and any broader redistribution remains required. No statement here
asserts copyright ownership of third-party code or relicenses it.

The CPU candidate does not bundle the NVIDIA SDK or CUDA runtime. A future CUDA
binary distribution would also require the applicable NVIDIA notices/terms and
its own device/linkage validation; this inventory does not certify such an artifact.

The optional v2.1 animation utility uses separately installed Pillow (its own
HPND/Pillow notices apply). LNCC, native MIND and robust/landmark terms are original
implementations of the explicitly documented objectives, with methodological
citations in `docs/architecture.md` and `docs/validation/documentation_history.json`; no third-party metric source was copied.
Shared channels and calibration reuse existing ITK/Mplus paths rather than adding
another registration library. The CUDA development build may link NVIDIA runtime
libraries; its private owner-run snapshot is not an approved binary distribution.

Optional external Polaffini (upstream Apache 2.0) is separately installed and is
not bundled or linked. Its pinned source, dependencies, representation contract
and methodological citations are documented in `docs/polaffini.md`. Preserve its
upstream license when redistributing a separate environment. Mplus licenses and
existing notices are unchanged.
