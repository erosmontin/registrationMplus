# Focused ITK reuse decisions for the active R1–R5 continuation

Checked installed ITK 5.4.8 headers and the current ITK 6.0.0 documentation;
runtime remains ITK 5.4.8/C++17. No scientific dependency installation or migration.
This supplements the existing numerical evidence rather than restarting its audit.

| Primitive / improvement | Decision |
| --- | --- |
| Rigid ROI/global alignment | Reuse existing ITK contours, PointsLocator and LandmarkBasedTransformInitializer; keep explicit physical correspondences and proper rotations. |
| B-spline fitting | Keep the existing sparse coefficient least-squares fitter. ITK DisplacementFieldToBSplineImageFilter/ScatteredData filters produce their documented field/lattice representations; replacing the accepted damped coefficient fit is not representation-preserving. No duplicate fitter. |
| Scalar convergence | Reuse Function::WindowConvergenceMonitoringFunction for accepted-value trend diagnostics. Refill only the bounded current window; guard all-zero energy. Its normalized fitted slope differs from explicit range/variance rules and is labeled separately. Reset per level/stage/direction; no extra objective calls. |
| Transform/history storage | Reuse ITK TransformFactoryBase and native ITK/HDF5 writer/reader; queue owned native parameter/fixed-parameter hierarchies. Serialize Mplus transform I/O with one lock; no mutable optimizer or image references cross the writer boundary. Default stays synchronous. |
| Overlap / support | Reuse original-domain mapped coverage QC and anatomical candidates as preflight information. Known ITK/CUDA insufficient-support diagnostics can enter the existing bounded denser-sampling recovery; unrelated exceptions propagate. Fixed objective support remains fixed per attempt. |
| Physical scales / steps | Keep existing physical-displacement scales and native optimizer controls. RegistrationParameterScalesFromPhysicalShift expects the v4 metric contract; directly substituting it into the legacy composite objective would require an incompatible adapter. Reject a retry step multiplier for optimizers that do not expose it, including LBFGSB. No universal step size or speculative optimizer rewrite. |
| Safe crops | Defer automatic cropping: full-domain transform support, expected-motion/interpolation margins and original-grid QC must be preserved. In the existing small two-structure fixture, spline support plus the permitted motion consumes the available crop margin. No measured remaining crop bottleneck or validated patient outside-domain policy warrants a new automatic crop before this gate. RegionOfInterestImageFilter is the maintained candidate when a compatible case is established. |
| Multistart | Reuse finite geometry/paired-centroid/proper-rigid/distance/surface proposals and common QC. Additional random rotations are not warranted without a demonstrated remaining initialization failure; no sweep. |
| Robust intensity preparation | Defer new automatic clipping/matching: modality/channel choices alter objectives and weight/gradient scales; no matching recovery evidence. Existing explicit image preparation remains available. |
| Soft anatomical weights | Reuse supported channel/mask/spatial-weight interfaces and directional geometry. Weighted legacy histogram restrictions remain explicit; do not silently select an unsupported provider or exclude required QC. |
| Block matching / BBR | No compatible demonstrated blocker requiring a new dependency; retain ROI-surface/landmark initialization. Optional post-release references only. |

Upstream references checked: [ITK 6 window monitor](https://docs.itk.org/projects/doxygen/en/latest/itkWindowConvergenceMonitoringFunction_8h_source.html),
[physical-shift scales](https://docs.itk.org/projects/doxygen/en/latest/classitk_1_1RegistrationParameterScalesFromPhysicalShift.html),
[physical ROI extraction](https://docs.itk.org/projects/doxygen/en/latest/classitk_1_1RegionOfInterestImageFilter.html),
[displacement-to-B-spline filtering](https://docs.itk.org/projects/doxygen/en/stable/classitk_1_1DisplacementFieldToBSplineImageFilter.html).
ITK's license/attribution remains in the existing third-party notices.
