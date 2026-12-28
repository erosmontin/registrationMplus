// nanobind bindings of the Mplus registration core (mplus._mplus).
//
// Images cross the boundary as C-contiguous NumPy arrays indexed [z, y, x] with separate
// physical geometry (spacing, origin, direction) in ITK x, y, z order. Arrays are copied into
// ITK images, so no NumPy buffer is referenced after a call returns. Transforms map fixed to
// moving points (ITK convention).
#include "mplus/Config.h"
#include "mplus/Calibration.h"
#include "mplus/Outputs.h"
#include "mplus/ConfigSchema.h"
#include "mplus/TransformTools.h"
#include "mplus/Registration.h"

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/vector.h>

#include <algorithm>
#include <cstring>

namespace nb = nanobind;
using namespace nb::literals;

namespace
{
using ImageType = itk::Image<float, 3>;
using RegistrationType = mplus::PairRegistration<ImageType>;
using LabelImageType = RegistrationType::LabelImageType;
using LabelPixel = LabelImageType::PixelType;
using Geometry = std::tuple<std::array<double, 3>, std::array<double, 3>, std::array<double, 9>>;
using Shape = std::array<std::size_t, 3>; // z, y, x

template <typename T>
using InArray = nb::ndarray<const T, nb::ndim<3>, nb::c_contig, nb::device::cpu>;
template <typename T>
using OutArray = nb::ndarray<nb::numpy, T>;

template <typename TImage>
void SetGeometry(TImage * image, const Geometry & g)
{
  const auto & [spacing, origin, direction] = g;
  typename TImage::SpacingType sp;
  typename TImage::PointType o;
  typename TImage::DirectionType d;
  for (unsigned int i = 0; i < 3; ++i)
  {
    if (!(spacing[i] > 0.0))
      throw std::invalid_argument("spacing must be positive");
    sp[i] = spacing[i], o[i] = origin[i];
    for (unsigned int j = 0; j < 3; ++j)
      d[i][j] = direction[3 * i + j];
  }
  if (std::abs(vnl_determinant(d.GetVnlMatrix().as_matrix())) < 1e-6)
    throw std::invalid_argument("direction matrix is singular");
  image->SetSpacing(sp);
  image->SetOrigin(o);
  image->SetDirection(d);
}

template <typename TImage>
typename TImage::Pointer Allocate(const Shape & shape, const Geometry & g)
{
  auto image = TImage::New();
  typename TImage::SizeType size{ { shape[2], shape[1], shape[0] } };
  if (size[0] == 0 || size[1] == 0 || size[2] == 0)
    throw std::invalid_argument("image must not be empty");
  image->SetRegions(size);
  SetGeometry(image.GetPointer(), g);
  image->Allocate();
  return image;
}

template <typename TImage>
typename TImage::Pointer ToItk(const InArray<typename TImage::PixelType> & a, const Geometry & g)
{
  auto image = Allocate<TImage>({ a.shape(0), a.shape(1), a.shape(2) }, g);
  std::memcpy(image->GetBufferPointer(), a.data(), a.size() * sizeof(typename TImage::PixelType));
  return image;
}

template <typename TImage>
OutArray<typename TImage::PixelType> ToNumpy(const TImage * image)
{
  using T = typename TImage::PixelType;
  const auto size = image->GetBufferedRegion().GetSize();
  const std::size_t n = image->GetBufferedRegion().GetNumberOfPixels();
  T * data = new T[n];
  std::memcpy(data, image->GetBufferPointer(), n * sizeof(T));
  nb::capsule owner(data, [](void * p) noexcept { delete[] static_cast<T *>(p); });
  return OutArray<T>(data, { size[2], size[1], size[0] }, owner);
}

nb::tuple VectorArtifact(const mplus::DoubleField * image)
{
  const auto size=image->GetLargestPossibleRegion().GetSize();const auto n=image->GetLargestPossibleRegion().GetNumberOfPixels();
  auto * data=new double[3*n];for(std::size_t i=0;i<n;++i)for(int c=0;c<3;++c)data[3*i+c]=image->GetBufferPointer()[i][c];
  nb::capsule owner(data,[](void * p) noexcept {delete[] static_cast<double *>(p);});
  std::array<double,3> spacing,origin;std::array<double,9> direction;
  for(int a=0;a<3;++a){spacing[a]=image->GetSpacing()[a];origin[a]=image->GetOrigin()[a];for(int b=0;b<3;++b)direction[3*a+b]=image->GetDirection()[a][b];}
  return nb::make_tuple(OutArray<double>(data,{size[2],size[1],size[0],std::size_t(3)},owner),Geometry{spacing,origin,direction});
}

// Reference grid without pixel data (only geometry and size are used by resampling).
ImageType::Pointer Reference(const Shape & shape, const Geometry & g)
{
  auto image = ImageType::New();
  ImageType::SizeType size{ { shape[2], shape[1], shape[0] } };
  image->SetRegions(size);
  SetGeometry(image.GetPointer(), g);
  return image;
}

mplus::Interpolation ParseInterpolation(const std::string & name)
{
  return mplus::detail::OneOf<mplus::Interpolation>("interpolation", name,
                                                    { { "linear", mplus::Interpolation::Linear },
                                                      { "bspline", mplus::Interpolation::BSpline },
                                                      { "nearest", mplus::Interpolation::NearestNeighbor } });
}

struct Transform
{
  mplus::TransformType::Pointer t;

  static Transform Read(const std::string & path) { return { mplus::ReadInitialTransform(path) }; }

  // Dense fixed -> moving displacement field u(x) = T(x) - x, shape (z, y, x, 3), components x, y, z (mm).
  static Transform FromDisplacement(nb::ndarray<const double, nb::shape<-1, -1, -1, 3>, nb::c_contig, nb::device::cpu> u,
                                    const Geometry & g)
  {
    using FieldType = mplus::DisplacementFieldTransformType::DisplacementFieldType;
    auto field = Allocate<FieldType>({ u.shape(0), u.shape(1), u.shape(2) }, g);
    auto * dst = field->GetBufferPointer();
    const double * src = u.data();
    for (std::size_t i = 0, n = field->GetBufferedRegion().GetNumberOfPixels(); i < n; ++i)
      for (unsigned int j = 0; j < 3; ++j)
        dst[i][j] = src[3 * i + j];
    auto t = mplus::DisplacementFieldTransformType::New();
    t->SetDisplacementField(field);
    return { t.GetPointer() };
  }
  Transform Compose(const Transform & inner) const { return {mplus::Compose(t,inner.t).GetPointer()}; }
  OutArray<double> Jacobian(const Shape & shape,const Geometry & geometry,double step) const
  { return ToNumpy(mplus::JacobianDeterminants(t,Reference(shape,geometry),step).GetPointer()); }
  OutArray<double> RoundTrip(const Transform & reverse,const Shape & shape,const Geometry & geometry) const
  { return ToNumpy(mplus::RoundTrip(t,reverse.t,Reference(shape,geometry)).errorMM.GetPointer()); }
  nb::tuple Inverse(const Shape & sourceShape,const Geometry & sourceGeometry,const Shape & targetShape,const Geometry & targetGeometry,double tolerance) const
  {
    mplus::InversionSettings settings;settings.toleranceMM=tolerance;
    const auto r=mplus::InvertTransform(t,Reference(sourceShape,sourceGeometry),Reference(targetShape,targetGeometry),settings);
    nb::dict report; report["method"]=r.report.method;report["status"]=r.report.status;
    report["failed"]=r.report.failed;report["max_residual_mm"]=r.report.maxResidualMM;
    return nb::make_tuple(r.transform ? nb::cast(Transform{r.transform}) : nb::none(),report);
  }
  void Write(const std::string & path) const { mplus::WriteTransform(path, t); }

  OutArray<double> TransformPoints(nb::ndarray<const double, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu> p) const
  {
    const std::size_t n = p.shape(0);
    double * out = new double[3 * n];
    nb::capsule owner(out, [](void * q) noexcept { delete[] static_cast<double *>(q); });
    for (std::size_t i = 0; i < n; ++i)
    {
      mplus::TransformType::InputPointType x;
      for (unsigned int j = 0; j < 3; ++j)
        x[j] = p(i, j);
      const auto y = t->TransformPoint(x);
      for (unsigned int j = 0; j < 3; ++j)
        out[3 * i + j] = y[j];
    }
    return OutArray<double>(out, { n, 3 }, owner);
  }

  // Flattened components in ITK composite order (the last component is applied first).
  nb::list Components() const
  {
    std::vector<const itk::TransformBase *> parts;
    if (const auto * c = dynamic_cast<const itk::CompositeTransform<double, 3> *>(t.GetPointer()))
      for (unsigned int i = 0; i < c->GetNumberOfTransforms(); ++i)
        parts.push_back(c->GetNthTransform(i).GetPointer());
    else
      parts.push_back(t.GetPointer());
    nb::list out;
    for (const auto * part : parts)
    {
      nb::dict d;
      d["type"] = std::string(part->GetNameOfClass());
      const auto & p = part->GetParameters();
      const auto & f = part->GetFixedParameters();
      d["parameters"] = std::vector<double>(p.begin(), p.end());
      d["fixed_parameters"] = std::vector<double>(f.begin(), f.end());
      if (const auto * l = dynamic_cast<const mplus::LinearTransform *>(part))
      {
        std::array<double, 9> m;
        for (unsigned int i = 0; i < 3; ++i)
          for (unsigned int j = 0; j < 3; ++j)
            m[3 * i + j] = l->GetMatrix()[i][j];
        d["matrix"] = m;
        d["translation"] = std::array<double, 3>{ l->GetTranslation()[0], l->GetTranslation()[1], l->GetTranslation()[2] };
        d["center"] = std::array<double, 3>{ l->GetCenter()[0], l->GetCenter()[1], l->GetCenter()[2] };
      }
      out.append(d);
    }
    return out;
  }

  OutArray<float> Warp(InArray<float> image, const Geometry & g, const Shape & shape, const Geometry & rg,
                       const std::string & interpolation, double defaultValue) const
  {
    const auto moving = ToItk<ImageType>(image, g);
    const auto reference = Reference(shape, rg);
    const auto kind = ParseInterpolation(interpolation);
    ImageType::Pointer out;
    {
      nb::gil_scoped_release release;
      out = mplus::WarpImage<ImageType>(moving, t, reference, kind, defaultValue);
    }
    return ToNumpy(out.GetPointer());
  }

  OutArray<LabelPixel> WarpLabels(InArray<LabelPixel> labels, const Geometry & g, const Shape & shape,
                                  const Geometry & rg) const
  {
    const auto moving = ToItk<LabelImageType>(labels, g);
    const auto reference = Reference(shape, rg);
    LabelImageType::Pointer out;
    {
      nb::gil_scoped_release release;
      out = mplus::WarpLabels<LabelImageType>(moving, t, reference);
    }
    return ToNumpy(out.GetPointer());
  }

  // u(x) = T(x) - x on the reference grid, shape (z, y, x, 3), components in x, y, z (mm).
  OutArray<double> Displacement(const Shape & shape, const Geometry & rg) const
  {
    const auto reference = Reference(shape, rg);
    mplus::DisplacementFieldType::Pointer field;
    {
      nb::gil_scoped_release release;
      field = mplus::DisplacementField(t, reference);
    }
    const std::size_t n = field->GetBufferedRegion().GetNumberOfPixels();
    double * out = new double[3 * n];
    nb::capsule owner(out, [](void * q) noexcept { delete[] static_cast<double *>(q); });
    const auto * src = field->GetBufferPointer();
    for (std::size_t i = 0; i < n; ++i)
      for (unsigned int j = 0; j < 3; ++j)
        out[3 * i + j] = src[i][j];
    return OutArray<double>(out, { shape[0], shape[1], shape[2], 3 }, owner);
  }
};

// Parses and validates a JSON config; label inputs are arrays, so file paths are not required.
mplus::Config Resolve(const std::string & json, bool hasLabels)
{
  mplus::Config config = mplus::ParseConfig(mplus::Json::parse(json));
  if (hasLabels)
    config.inputs.fixedLabels = config.inputs.movingLabels = "<array>";
  else if (!config.inputs.fixedLabels.empty() || !config.inputs.movingLabels.empty())
    throw mplus::ConfigError("inputs: label files are not read by the Python API; pass label arrays");
  mplus::ResolveConfig(config);
  if (hasLabels)
    config.inputs.fixedLabels.clear(), config.inputs.movingLabels.clear();
  return config;
}

std::string ResolveConfig(const std::string & json, bool hasLabels)
{
  return mplus::ConfigJson(Resolve(json, hasLabels)).dump();
}

nb::tuple Register(InArray<float> fixed, const Geometry & fg, InArray<float> moving, const Geometry & mg,
                   const std::string & json, std::optional<InArray<LabelPixel>> fixedLabels,
                   std::optional<Geometry> flg, std::optional<InArray<LabelPixel>> movingLabels,
                   std::optional<Geometry> mlg, const Transform * initial,
                   std::optional<nb::ndarray<const double, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu>> fixedPoints,
                   std::optional<nb::ndarray<const double, nb::shape<-1, 3>, nb::c_contig, nb::device::cpu>> movingPoints,
                   std::optional<InArray<float>> regularizationWeights, std::optional<Geometry> rwg,
                   std::optional<InArray<LabelPixel>> regularizationLabels, std::optional<Geometry> rlg,
                   bool returnPair, std::optional<InArray<float>> backwardWeights,std::optional<Geometry> bwg,
                   std::optional<InArray<LabelPixel>> backwardLabels,std::optional<Geometry> blg,nb::object channelArrays)
{
  if (fixedLabels.has_value() != movingLabels.has_value())
    throw std::invalid_argument("fixed_labels and moving_labels must be given together");
  mplus::Config config = Resolve(json, fixedLabels.has_value());
  if(!channelArrays.is_none())for(auto item:nb::cast<nb::list>(channelArrays))
  {
    auto data=nb::cast<nb::dict>(item);auto name=nb::cast<std::string>(data["name"]);auto found=std::find_if(config.registration.channels.begin(),config.registration.channels.end(),[&](const auto & c){return c.name==name;});if(found==config.registration.channels.end())throw std::invalid_argument("channel array has no matching config name");
    const auto load=[&](const char * key,mplus::ImageChannel::Image::ConstPointer & target){if(data.contains(key)){auto value=nb::cast<nb::tuple>(data[key]);target=ToItk<ImageType>(nb::cast<InArray<float>>(value[0]),nb::cast<Geometry>(value[1]));}};
    load("fixed",found->fixed);load("moving",found->moving);load("fixed_mask",found->fixedMask);load("moving_mask",found->movingMask);load("spatial_weights",found->weights);load("backward_weights",found->backwardWeights);
    const auto labels=[&](const char * key,mplus::ImageChannel::Labels::ConstPointer & target){if(data.contains(key)){auto value=nb::cast<nb::tuple>(data[key]);target=ToItk<LabelImageType>(nb::cast<InArray<LabelPixel>>(value[0]),nb::cast<Geometry>(value[1]));}};labels("fixed_labels",found->fixedLabels);labels("moving_labels",found->movingLabels);
  }

  RegistrationType registration;
  for(const auto & input:std::map<std::string,std::string>{{"fixed",config.inputs.fixed},{"moving",config.inputs.moving},{"fixed_labels",config.inputs.fixedLabels},{"moving_labels",config.inputs.movingLabels}})if(!input.second.empty()&&std::filesystem::is_regular_file(input.second))config.registration.debug.inputPaths.emplace(input.first,input.second);
  if(config.registration.debug.enabled)config.registration.debug.configuration=mplus::ConfigJson(config);
  registration.SetPairSettings(config.registration);
  const auto f = ToItk<ImageType>(fixed, fg);
  const auto m = ToItk<ImageType>(moving, mg);
  registration.SetFixedImage(f);
  registration.SetMovingImage(m);
  LabelImageType::Pointer fl, ml;
  if (fixedLabels)
  {
    fl = ToItk<LabelImageType>(*fixedLabels, flg.value_or(fg));
    ml = ToItk<LabelImageType>(*movingLabels, mlg.value_or(mg));
    registration.SetFixedLabels(fl);
    registration.SetMovingLabels(ml);
  }
  mplus::BSplineRegularizer::WeightImage::Pointer rw;
  mplus::BSplineRegularizer::LabelImage::Pointer rl;
  if (regularizationWeights)
  {
    rw = ToItk<mplus::BSplineRegularizer::WeightImage>(*regularizationWeights, rwg.value_or(fg));
    registration.SetRegularizationWeights(rw);
  }
  if (regularizationLabels)
  {
    rl = ToItk<mplus::BSplineRegularizer::LabelImage>(*regularizationLabels, rlg.value_or(fg));
    registration.SetRegularizationLabels(rl);
  }
  mplus::BSplineRegularizer::WeightImage::Pointer bw;
  mplus::BSplineRegularizer::LabelImage::Pointer bl;
  if(backwardWeights) { bw=ToItk<mplus::BSplineRegularizer::WeightImage>(*backwardWeights,bwg.value_or(mg));registration.SetBackwardRegularizationWeights(bw); }
  if(backwardLabels) { bl=ToItk<mplus::BSplineRegularizer::LabelImage>(*backwardLabels,blg.value_or(mg));registration.SetBackwardRegularizationLabels(bl); }
  mplus::TransformType::Pointer init = initial ? initial->t : nullptr;
  if (!init && !config.inputs.initialTransform.empty())
    init = mplus::ReadInitialTransform(config.inputs.initialTransform);
  if (init)
    registration.SetInitialTransform(init);
  if (fixedPoints.has_value() != movingPoints.has_value())
    throw std::invalid_argument("fixed and moving landmarks must be given together");
  std::vector<mplus::PointType> fp, mp;
  if (fixedPoints)
  {
    if (fixedPoints->shape(0) != movingPoints->shape(0))
      throw std::invalid_argument("fixed and moving landmark counts differ");
    for (std::size_t i = 0; i < fixedPoints->shape(0); ++i)
    {
      fp.emplace_back(), mp.emplace_back();
      for (unsigned int j = 0; j < 3; ++j)
        fp.back()[j] = (*fixedPoints)(i, j), mp.back()[j] = (*movingPoints)(i, j);
    }
  }
  else if (!config.inputs.initialLandmarks.empty())
    mplus::ReadLandmarks(config.inputs.initialLandmarks, fp, mp);
  if (!fp.empty())
  {
    if (init)
      throw std::invalid_argument("give an initial transform or landmarks, not both");
    registration.SetInitialLandmarks(fp, mp);
  }
  for (const auto & stage : config.stages)
    registration.AddStage(stage);

  RegistrationType::Result result;
  {
    nb::gil_scoped_release release;
    result = registration.Run();
  }
  nb::list reports;
  for (const auto & r : result.reports)
  {
    nb::dict d;
    d["stage"] = r.stage;
    d["level"] = r.level;
    d["spacing"] = std::array<double, 3>{ r.spacing[0], r.spacing[1], r.spacing[2] };
    d["size"] = std::array<std::size_t, 3>{ r.size[0], r.size[1], r.size[2] };
    d["iterations"] = r.iterations;d["iteration_count_available"]=r.iterationCountAvailable;
    d["evaluations"] = r.evaluations;
    d["value"] = r.value;d["objective_at_returned_parameters"]=r.objectiveAtReturnedParameters;
    d["stop"] = r.stopCondition;
    d["checkpoint_rejected"]=r.checkpointRejected;
    d["velocity_cached_bytes"]=r.velocityCachedBytes;
    d["seconds"] = r.seconds;
    d["execution"] = r.execution;
    if(!r.roiSurface.empty())d["roi_surface"]=nb::module_::import_("json").attr("loads")(r.roiSurface.dump());
    const auto & cs=r.cudaStatistics;
    nb::dict cuda;
    cuda["device"]=cs.device;cuda["device_name"]=cs.deviceName;
    cuda["peak_owned_bytes"]=cs.peakOwnedBytes;cuda["allocations"]=cs.allocations;
    cuda["evaluations"]=cs.evaluations;cuda["uploaded_bytes"]=cs.uploadedBytes;cuda["downloaded_bytes"]=cs.downloadedBytes;
    cuda["upload_ms"]=cs.uploadMS;cuda["compute_ms"]=cs.computeMS;cuda["download_ms"]=cs.downloadMS;
    cuda["compute_capability"]=std::array<int,2>{cs.computeMajor,cs.computeMinor};
    cuda["total_device_bytes"]=cs.totalDeviceBytes;cuda["free_device_bytes_at_initialization"]=cs.freeDeviceBytesAtInitialization;
    cuda["runtime_version"]=cs.runtimeVersion;cuda["driver_version"]=cs.driverVersion;
    d["cuda"]=cuda;d["sampling"]=r.sampling;if(!r.convergence.empty())d["convergence"]=nb::module_::import_("json").attr("loads")(r.convergence.dump());
    if(!r.composition.weights.empty())d["composition"]=nb::module_::import_("json").attr("loads")(mplus::CompositionJson(r.composition).dump());
    if(!r.metricDiagnostics.empty())
    {
      nb::dict terms;
      for(const auto & item:r.metricDiagnostics){nb::dict term;term["weighted_value"]=item.second[0];term["raw_gradient_norm"]=item.second[1];term["effective_gradient_norm"]=item.second[2];terms[nb::str(item.first.c_str())]=term;}
      nb::dict diagnostics;diagnostics["scope"]="last_joint_value_gradient_evaluation";
      diagnostics["at_returned_parameters"]=r.diagnosticsAtReturnedParameters;diagnostics["terms"]=terms;d["metric_diagnostics"]=diagnostics;
    }
    d["regularizer_cached_bytes"]=r.regularizerCachedBytes;
    d["regularization_cuda"]=nb::module_::import_("json").attr("loads")(mplus::CudaStatisticsJson(r.regularizationCudaStatistics).dump());
    d["knot_spacing_mm"] = std::array<double,3>{r.knotSpacingMM[0],r.knotSpacingMM[1],r.knotSpacingMM[2]};
    d["mesh_size"] = std::array<std::size_t,3>{r.meshSize[0],r.meshSize[1],r.meshSize[2]};
    d["coefficient_size"] = std::array<std::size_t,3>{r.coefficientSize[0],r.coefficientSize[1],r.coefficientSize[2]};
    d["regularization_value"] = r.regularizationValue;
    d["regularization_samples"] = r.regularizationSamples;
    reports.append(d);
  }
  nb::list fits;
  for (const auto & [stage, fit] : result.fits)
  {
    nb::dict d;
    d["stage"] = stage;
    d["samples"] = fit.samples;
    d["iterations"] = fit.iterations;
    d["rms_mm"] = fit.rmsErrorMM;
    d["max_mm"] = fit.maxErrorMM;
    fits.append(d);
  }
  if(!returnPair) return nb::make_tuple(Transform{ result.transform.GetPointer() }, reports, mplus::ConfigJson(config).dump(), fits);
  nb::dict extra;
  nb::list quality;for(const auto & r:result.quality)quality.append(nb::module_::import_("json").attr("loads")(mplus::QualityJson(r).dump()));
  extra["deformation_quality"]=quality;nb::list returnedQuality;for(const auto & r:result.returnedQuality)returnedQuality.append(nb::module_::import_("json").attr("loads")(mplus::QualityJson(r).dump()));extra["returned_deformation_quality"]=returnedQuality;
  extra["fallbacks"]=result.fallbacks;extra["initialization"]=nb::module_::import_("json").attr("loads")(result.initialization.dump());
  extra["attempts"]=nb::module_::import_("json").attr("loads")(result.attempts.dump());
  extra["execution_budget"]=nb::module_::import_("json").attr("loads")(result.executionBudget.dump());
  extra["point_mapping_convention"]="forward: fixed/reference to moving physical mm; backward: moving to fixed; ITK resampling uses the output-to-input map";
  extra["backward_kind"]=result.backwardKind;
  nb::list backwardReports;
  for(const auto & r:result.backwardReports)
  {
    nb::dict d;d["stage"]=r.stage;d["level"]=r.level;d["iterations"]=r.iterations;d["iteration_count_available"]=r.iterationCountAvailable;
    d["evaluations"]=r.evaluations;d["value"]=r.value;d["objective_at_returned_parameters"]=r.objectiveAtReturnedParameters;d["stop"]=r.stopCondition;d["checkpoint_rejected"]=r.checkpointRejected;d["seconds"]=r.seconds;
    d["execution"]=r.execution;
    if(!r.roiSurface.empty())d["roi_surface"]=nb::module_::import_("json").attr("loads")(r.roiSurface.dump());
    d["regularizer_cached_bytes"]=r.regularizerCachedBytes;d["velocity_cached_bytes"]=r.velocityCachedBytes;
    const auto & cs=r.cudaStatistics;nb::dict cuda;
    cuda["device"]=cs.device;cuda["device_name"]=cs.deviceName;
    cuda["peak_owned_bytes"]=cs.peakOwnedBytes;cuda["allocations"]=cs.allocations;cuda["evaluations"]=cs.evaluations;
    cuda["uploaded_bytes"]=cs.uploadedBytes;cuda["downloaded_bytes"]=cs.downloadedBytes;
    cuda["upload_ms"]=cs.uploadMS;cuda["compute_ms"]=cs.computeMS;cuda["download_ms"]=cs.downloadMS;
    cuda["compute_capability"]=std::array<int,2>{cs.computeMajor,cs.computeMinor};
    cuda["total_device_bytes"]=cs.totalDeviceBytes;cuda["free_device_bytes_at_initialization"]=cs.freeDeviceBytesAtInitialization;
    cuda["runtime_version"]=cs.runtimeVersion;cuda["driver_version"]=cs.driverVersion;
    d["cuda"]=cuda;d["sampling"]=r.sampling;if(!r.convergence.empty())d["convergence"]=nb::module_::import_("json").attr("loads")(r.convergence.dump());
    if(!r.composition.weights.empty())d["composition"]=nb::module_::import_("json").attr("loads")(mplus::CompositionJson(r.composition).dump());
    if(!r.metricDiagnostics.empty())
    {
      nb::dict terms;
      for(const auto & item:r.metricDiagnostics){nb::dict term;term["weighted_value"]=item.second[0];term["raw_gradient_norm"]=item.second[1];term["effective_gradient_norm"]=item.second[2];terms[nb::str(item.first.c_str())]=term;}
      nb::dict diagnostics;diagnostics["scope"]="last_joint_value_gradient_evaluation";
      diagnostics["at_returned_parameters"]=r.diagnosticsAtReturnedParameters;diagnostics["terms"]=terms;d["metric_diagnostics"]=diagnostics;
    }
    d["regularizer_cached_bytes"]=r.regularizerCachedBytes;
    d["regularization_cuda"]=nb::module_::import_("json").attr("loads")(mplus::CudaStatisticsJson(r.regularizationCudaStatistics).dump());
    backwardReports.append(d);
  }
  extra["backward_reports"]=backwardReports;
  nb::list consistency;
  for(const auto & r:result.consistency)
  {
    nb::dict d;d["energy"]=r.energy;d["fixed_rms_mm"]=r.fixedRMSMM;d["moving_rms_mm"]=r.movingRMSMM;
    d["fixed_max_mm"]=r.fixedMaxMM;d["moving_max_mm"]=r.movingMaxMM;
    d["fixed_samples"]=r.fixedSamples;d["moving_samples"]=r.movingSamples;consistency.append(d);
  }
  extra["consistency"]=consistency;
  if(result.velocity)extra["_velocity"]=VectorArtifact(result.velocity);
  if(result.backwardVelocity)extra["_backward_velocity"]=VectorArtifact(result.backwardVelocity);
  nb::list flows;
  for(const auto & f:result.flows)
  {
    nb::dict d;d["forward_min_jacobian"]=f.forwardTopology.minimum;d["forward_max_jacobian"]=f.forwardTopology.maximum;d["forward_topology_samples"]=f.forwardTopology.samples;
    d["negative_min_jacobian"]=f.inverseTopology.minimum;d["negative_max_jacobian"]=f.inverseTopology.maximum;d["negative_topology_samples"]=f.inverseTopology.samples;
    d["inverse_fixed_rms_mm"]=f.roundTrip.fixedRMSMM;d["inverse_moving_rms_mm"]=f.roundTrip.movingRMSMM;d["inverse_fixed_max_mm"]=f.roundTrip.fixedMaxMM;d["inverse_moving_max_mm"]=f.roundTrip.movingMaxMM;flows.append(d);
  }
  extra["flows"]=flows;
  if(result.velocity)extra["inverse_max_round_trip_mm"]=std::max(result.flows.front().roundTrip.fixedMaxMM,result.flows.front().roundTrip.movingMaxMM);
  extra["inverse_method"]=result.inversion.method;extra["inverse_status"]=result.inversion.status;
  extra["inverse_failed_nodes"]=result.inversion.failed;extra["inverse_max_residual_mm"]=result.inversion.maxResidualMM;
  return nb::make_tuple(Transform{result.transform.GetPointer()},reports,mplus::ConfigJson(config).dump(),fits,
      result.backward ? nb::cast(Transform{result.backward}) : nb::none(),
      result.inverse ? nb::cast(Transform{result.inverse}) : nb::none(),extra);
}
} // namespace

NB_MODULE(_mplus, m)
{
  m.def("capabilities", [](){return mplus::CapabilitiesJson().dump();});
  m.def("configuration_schema", [](){return mplus::ConfigurationSchema().dump();});
  m.def("_assess",[](const Transform & transform,const Shape & shape,const Geometry & geometry,const Shape & movingShape,const Geometry & movingGeometry,const std::string & settings,InArray<LabelPixel> fixedLabels,const Geometry & fixedGeometry,InArray<LabelPixel> movingLabels,const Geometry & labelsGeometry){
    auto f=ToItk<LabelImageType>(fixedLabels,fixedGeometry),m=ToItk<LabelImageType>(movingLabels,labelsGeometry);
    const auto criteria=mplus::ParseQuality(mplus::Json::parse(settings),"quality");
    return mplus::QualityJson(mplus::EvaluateDeformationQuality(transform.t,Reference(shape,geometry),criteria,f,"fixed-to-moving",m,Reference(movingShape,movingGeometry))).dump();
  },"transform"_a,"shape"_a,"geometry"_a,"moving_shape"_a,"moving_geometry"_a,"settings"_a,"fixed_labels"_a,"fixed_labels_geometry"_a,"moving_labels"_a,"moving_labels_geometry"_a);

  m.doc() = "Native Mplus registration core";
  m.attr("__version__") = "2.1.0.dev0";
  m.attr("CONFIG_SCHEMA") = mplus::kConfigSchema;
  m.attr("CONFIG_VERSION") = mplus::kConfigVersion;
  nb::exception<mplus::ConfigError>(m, "ConfigError", PyExc_ValueError);

  nb::class_<Transform>(m, "Transform", "Fixed-to-moving ITK transform (possibly composite).")
    .def_static("read", &Transform::Read, "path"_a, "Transform file or displacement field image.")
    .def_static("from_displacement", &Transform::FromDisplacement, "displacement"_a, "geometry"_a,
                "Displacement field transform from u(x) = T(x) - x, shape (z, y, x, 3), x, y, z mm.")
    .def("write", &Transform::Write, "path"_a)
    .def("inspect",[](const Transform & transform,const std::string & direction){return mplus::InspectTransform(transform.t,direction).dump();},"direction"_a="unspecified")
    .def("regrid",[](const Transform & transform,const Shape & shape,const Geometry & geometry,double grid,double tolerance,double sampling){const auto fitted=mplus::RegridTransform(transform.t,Reference(shape,geometry),grid,tolerance,sampling);return nb::make_tuple(Transform{fitted.transform.GetPointer()},fitted.report.dump());},"shape"_a,"geometry"_a,"grid_mm"_a,"tolerance_mm"_a,"sampling_mm"_a=0)
    .def("compose", &Transform::Compose,"inner"_a)
    .def("jacobian", &Transform::Jacobian,"shape"_a,"geometry"_a,"step_mm"_a=.01)
    .def("round_trip", &Transform::RoundTrip,"reverse"_a,"shape"_a,"geometry"_a)
    .def("inverse", &Transform::Inverse,"source_shape"_a,"source_geometry"_a,"target_shape"_a,"target_geometry"_a,"tolerance_mm"_a=1e-5)
    .def("transform_points", &Transform::TransformPoints, "points"_a, "Map (N, 3) fixed points (x, y, z mm).")
    .def("components", &Transform::Components)
    .def("warp", &Transform::Warp, "image"_a, "geometry"_a, "reference_shape"_a, "reference_geometry"_a,
         "interpolation"_a = "linear", "default_value"_a = 0.0)
    .def("warp_labels", &Transform::WarpLabels, "labels"_a, "geometry"_a, "reference_shape"_a, "reference_geometry"_a)
    .def("displacement", &Transform::Displacement, "reference_shape"_a, "reference_geometry"_a)
    .def_prop_ro("name", [](const Transform & t) { return std::string(t.t->GetNameOfClass()); })
    .def("__repr__", [](const Transform & t) { return "<mplus.Transform " + std::string(t.t->GetNameOfClass()) + ">"; });

  m.def("calibration_defaults",[](const std::string & profile){return mplus::ConfigJson(mplus::AutomaticCalibrationConfig(profile)).dump();},"profile"_a="balanced");
  m.def("_initialize",[](InArray<float> fixed,const Geometry & fg,InArray<float> moving,const Geometry & mg,const std::string & json,std::optional<InArray<LabelPixel>> fixedLabels,std::optional<Geometry> flg,std::optional<InArray<LabelPixel>> movingLabels,std::optional<Geometry> mlg){
    if(fixedLabels.has_value()!=movingLabels.has_value())throw std::invalid_argument("paired initialization ROIs required");auto config=Resolve(json,fixedLabels.has_value());auto f=ToItk<ImageType>(fixed,fg),m=ToItk<ImageType>(moving,mg);LabelImageType::Pointer fl,ml;if(fixedLabels){fl=ToItk<LabelImageType>(*fixedLabels,flg.value_or(fg));ml=ToItk<LabelImageType>(*movingLabels,mlg.value_or(mg));}
    auto settings=config.registration.initialization;if(settings.strategy=="legacy")throw std::invalid_argument("initializer probe requires auto, roi or image strategy");
    mplus::ExecutionBudgetScope budgetScope(config.registration.budget);if(mplus::activeExecutionBudget)mplus::activeExecutionBudget->Attempt();
    auto result=mplus::SelectAnatomicalInitializer(f.GetPointer(),m.GetPointer(),fl.GetPointer(),ml.GetPointer(),settings);
    if(budgetScope.owner)result.report["execution_budget"]=mplus::activeExecutionBudget->Report();nb::object a=nb::none(),b=nb::none();if(result.guidanceUsable){a=nb::cast(ToNumpy(result.fixedLabels.GetPointer()));b=nb::cast(ToNumpy(result.movingLabels.GetPointer()));}return nb::make_tuple(Transform{result.transform.GetPointer()},result.report.dump(),a,b);
  },"fixed"_a,"fixed_geometry"_a,"moving"_a,"moving_geometry"_a,"config"_a,"fixed_labels"_a=nb::none(),"fixed_labels_geometry"_a=nb::none(),"moving_labels"_a=nb::none(),"moving_labels_geometry"_a=nb::none());
  m.def("optimizer_failed",&mplus::OptimizerFailed,"stop"_a);
  m.def("preset_names", &mplus::PresetNames);
  m.def("calibration_hardware",[](int device){return mplus::CalibrationHardware(device).dump();},"device"_a=0);
  m.def("calibration_plan",[](const std::string & config,double seconds,double memory,unsigned candidates,unsigned refinements,const std::string & resources,bool optimizers,bool balancing,bool sampling,bool stopping){mplus::CalibrationOptions options;options.considerOptimizers=optimizers;options.considerBalancing=balancing;options.considerSampling=sampling;options.considerStopping=stopping;options.budgetSeconds=seconds;options.memoryLimitMB=memory;options.maximumCandidates=candidates;options.maximumRefinements=refinements;return mplus::CalibrationPlan(Resolve(config,mplus::Json::parse(resources).value("has_rois",false)),options,mplus::Json::parse(resources)).dump();},"config"_a,"seconds"_a,"memory"_a,"candidates"_a,"refinements"_a,"resources"_a,"consider_optimizers"_a=false,"consider_balancing"_a=false,"consider_sampling"_a=false,"consider_stopping"_a=false);
  m.def("calibration_score",[](const std::string & report){return mplus::CalibrationScore(mplus::Json::parse(report));});
  m.def("integrate_velocity",[](nb::ndarray<const double, nb::shape<-1,-1,-1,3>,nb::c_contig,nb::device::cpu> u,const Geometry & geometry,unsigned int steps,double minimum)
  {
    const auto ref=Reference({u.shape(0),u.shape(1),u.shape(2)},geometry);const auto grid=mplus::FlowGrid::Padded(ref,0);
    mplus::FieldParameters velocity(u.size());for(std::size_t i=0;i<u.size();++i){if(!std::isfinite(u.data()[i]))throw std::invalid_argument("velocity must be finite");velocity[i]=u.data()[i];}
    mplus::FlowTrace f,b;f.Integrate(grid,velocity,steps);b.Integrate(grid,velocity,steps,-1);
    auto ft=mplus::FieldTransform::New(),bt=mplus::FieldTransform::New();ft->SetDisplacementField(grid.Image(f.Displacement()));bt->SetDisplacementField(grid.Image(b.Displacement()));
    auto dense=mplus::DenseFlowTransform::New();dense->Configure(grid);dense->SetParameters(f.Displacement());const auto fj=mplus::CheckTopology(dense,ref,minimum);dense->SetParameters(b.Displacement());const auto bj=mplus::CheckTopology(dense,ref,minimum);
    nb::dict report;report["forward_min_jacobian"]=fj.minimum;report["inverse_min_jacobian"]=bj.minimum;report["samples"]=fj.samples;
    return nb::make_tuple(Transform{ft.GetPointer()},Transform{bt.GetPointer()},report);
  },"velocity"_a,"geometry"_a,"squaring_steps"_a=6,"minimum_jacobian"_a=1e-6);
  m.def("resolve_config", &ResolveConfig, "json"_a, "has_labels"_a = false);
  m.def("register", &Register, "fixed"_a, "fixed_geometry"_a, "moving"_a, "moving_geometry"_a, "config"_a,
        "fixed_labels"_a = nb::none(), "fixed_labels_geometry"_a = nb::none(), "moving_labels"_a = nb::none(),
        "moving_labels_geometry"_a = nb::none(), "initial"_a = nb::none(), "fixed_landmarks"_a = nb::none(),
        "moving_landmarks"_a = nb::none(), "regularization_weights"_a = nb::none(),
        "regularization_weights_geometry"_a = nb::none(), "regularization_labels"_a = nb::none(),
        "regularization_labels_geometry"_a = nb::none(), "return_pair"_a=false,
        "backward_regularization_weights"_a=nb::none(),"backward_regularization_weights_geometry"_a=nb::none(),
        "backward_regularization_labels"_a=nb::none(),"backward_regularization_labels_geometry"_a=nb::none(),"channel_arrays"_a=nb::none());
}
