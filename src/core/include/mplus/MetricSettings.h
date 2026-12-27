#pragma once
#include "mplus/DerivativeComposition.h"
#include "mplus/MetricBalancing.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>
#include "cuda/Execution.h"
#include "mplus/PhysicalMetrics.h"
#include "mplus/SoftDice.h"
#include <type_traits>

namespace mplus
{

// Weight of the objective value, weight of its derivative and sampling fraction of fixed voxels.
struct MetricTerm
{
  double weight = 0.0;
  double derivative = 0.0;
  double sampling = 0.1;
};

struct LabelSettings
{
  double kappa = 0.0;
  double kappaDerivative = 0.0;
  // Fraction of fixed voxels (<= 1) or absolute sample count (> 1), as in the CLIs.
  double sampling = 0.1;
  double distanceMax = 20.0;
  bool narrowBand = false;
  double bandWidth = 5.0;
  bool huber = false;
  double huberDelta = 0.25;
  std::map<short, double> kappaWeights;
  std::map<short, double> kappaDerivativeWeights;
};

// Settings of the itk::Mplus composite metric. Defaults follow the linear CLIs.
struct MetricSettings
{
  MetricTerm mi{ 1.0, 1.0, 0.1 };
  MetricTerm ngf;
  MetricTerm mse;
  MetricTerm gd;
  MetricTerm nc;
  MetricTerm nmi;
  LabelSettings label;
  std::vector<PhysicalMetricSettings> physical;
  SoftDiceSettings dice; // needs paired label maps

  // Fixed sampler of the MI/NMI terms: random (legacy), stratified or gradient.
  enum class Sampler { Random = 0, Stratified = 1, Gradient = 2, Anatomical = 3 };
  Sampler sampler = Sampler::Random;
  // Floor on MI/NMI samples per level (capped at the level's voxel count); 0 keeps the
  // plain fraction. Coarse levels otherwise get fewer samples than histogram bins.
  unsigned int minimumSamples = 0;
  double samplerGradientFraction = 0.5,samplerBoundaryFraction=0,samplerResidualFraction=0;
  std::size_t samplerMemoryLimit=256*1024*1024;
  // Label distance maps on the GPU (set from Config::backend == "cuda").
  bool cuda = false;
  bool cudaAutomatic = false;
  bool cudaHybrid = false;
  // Explicit placement in hybrid mode; otherwise selected from backend policy.
  std::map<std::string,std::string> backends;
  bool diagnostics = false;
  bool consistentSpatialDerivatives=false; // explicit opt-in; retain validated legacy derivatives by default
  MetricBalancing balancing;
  bool consistentWeights = false; // opt in; historical independent weights retained
  void ValidateExecution() const
  {
    if(sampler!=Sampler::Random&&sampler!=Sampler::Stratified&&sampler!=Sampler::Gradient&&sampler!=Sampler::Anatomical)throw std::invalid_argument("unknown fixed sampling policy");
    if(sampler==Sampler::Anatomical){if(!(mi.weight||mi.derivative||nmi.weight||nmi.derivative))throw std::invalid_argument("anatomical sampler requires an active MI/NMI term; other metric policies are unchanged");for(double f:{samplerGradientFraction,samplerBoundaryFraction,samplerResidualFraction})if(!std::isfinite(f)||f<0)throw std::invalid_argument("invalid anatomical sampling fraction");if(samplerGradientFraction+samplerBoundaryFraction+samplerResidualFraction>.95+1e-12||samplerMemoryLimit<16384)throw std::invalid_argument("anatomical sampler needs >=5% uniform fraction and memory budget >=16384 bytes");}
    balancing.Validate();if(balancing.enabled&&derivativeMode!=0)throw std::invalid_argument("fixed balancing requires weighted_sum composition");
    dice.Validate();if(dice.Enabled()&&derivativeMode!=0)throw std::invalid_argument("dice requires derivative_mode 0");
    for(const auto & s:physical){s.Validate();if(s.Enabled()&&derivativeMode!=0)throw std::invalid_argument("physical metrics require derivative_mode 0");if((consistentWeights||balancing.enabled)&&s.weight!=s.derivative)throw std::invalid_argument("consistent weight_mode requires matching physical metric weights");}
    for(const auto & item:backends)
    {
      if(item.first!="mi" && item.first!="nmi" && item.first!="mse" && item.first!="ngf" &&
         item.first!="gd" && item.first!="nc" && item.first!="label" && item.first!="regularization" &&
         item.first!="huber" && item.first!="charbonnier" && item.first!="lncc" && item.first!="mind" && item.first!="landmark" &&
         item.first!="ants_nc" && item.first!="joint_histogram_mi")
        throw std::invalid_argument("metric.backends: unknown component "+item.first);
      if(item.second!="cpu" && item.second!="cuda")
        throw std::invalid_argument("metric.backends: expected cpu or cuda for "+item.first);
      if(item.second=="cuda" && (item.first=="huber"||item.first=="charbonnier"||item.first=="lncc"||item.first=="mind"||item.first=="landmark"||item.first=="ants_nc"||item.first=="joint_histogram_mi"))throw std::invalid_argument("CUDA unsupported for physical metric "+item.first);
      if(!cudaHybrid) throw std::invalid_argument("metric.backends requires backend hybrid");
    }
    if(consistentWeights||balancing.enabled)
    {
      if(derivativeMode!=0)throw std::invalid_argument("consistent weight_mode requires derivative_mode 0");
      for(const auto & t:{mi,ngf,mse,gd,nc,nmi})
        if(t.weight!=t.derivative)throw std::invalid_argument("consistent weight_mode requires matching value/derivative weights");
      if(label.kappa!=label.kappaDerivative || label.kappaWeights!=label.kappaDerivativeWeights)
        throw std::invalid_argument("consistent weight_mode requires matching label value/derivative weights");
    }
  }
  mplus::cuda::Options cudaOptions;

  unsigned int miBins = 64;
  bool mattesV4 = false;
  unsigned int nmiBins = 64;
  bool explicitPDFDerivatives = false;
  double fixedEta = -1.0;  // -1: automatic estimation
  double movingEta = -1.0; // -1: automatic estimation
  bool uniformForegroundEta = false;
  int ngfEvaluator = 0;
  // NGF grid spacing (mm). Never finer than the working image spacing (see Registration).
  std::vector<double> ngfSpacing{ 4.0, 4.0, 4.0 };
  bool ngfPrecompute = false; // optional approximation, see ROADMAP known limitations
  bool ngfReferenceAdjoint = false; // serial reference derivative (validation only)
  bool ngfBSplineGridCache = true;  // cached B-spline grid points (bitwise identical)
  bool normalizeMSE = false;
  bool normalizeGD = false;
  int derivativeMode = 0; // legacy source compatibility; prefer typed accessors below
  void SetDerivativeComposition(DerivativeComposition mode){derivativeMode=static_cast<int>(mode);}
  DerivativeComposition GetDerivativeComposition() const {return static_cast<DerivativeComposition>(derivativeMode);}
  int mainMetric = 0;
  bool computeOverlap = true;
  unsigned int overlapPaddingVoxels = 0;
  double overlapPaddingMM = 0.0;
  bool useBSplineWeightCaching = true;
  bool useFixedImageThreshold = false;
  double fixedImageThreshold = 0.0;
  unsigned int threads = 2;
  unsigned int seed = 42;
};

inline unsigned int SampleCount(double fraction, std::size_t numberOfPixels)
{
  return static_cast<unsigned int>(static_cast<double>(numberOfPixels) * fraction);
}

inline unsigned int HistogramSampleCount(double fraction, unsigned int minimum, std::size_t numberOfPixels)
{
  if (!(fraction > 0.0)) return 0;
  return std::max(SampleCount(fraction, numberOfPixels),
                  static_cast<unsigned int>(std::min<std::size_t>(minimum, numberOfPixels)));
}

// Same semantics as RegCommon::ResolveLabelSampleCount used by the CLIs.
inline unsigned int LabelSampleCount(double raw, std::size_t numberOfPixels)
{
  const std::size_t pixels = std::max<std::size_t>(1, numberOfPixels);
  const auto clamp = [](std::size_t v) {
    return static_cast<unsigned int>(std::min<std::size_t>(v, std::numeric_limits<unsigned int>::max()));
  };
  if (!std::isfinite(raw) || raw <= 0.0)
    return clamp(std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(0.1 * pixels))));
  if (raw <= 1.0)
    return clamp(std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(raw * pixels))));
  return clamp(std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(std::min(raw, double(pixels))))));
}

// Applies the settings to an itk::Mplus metric with the same setter semantics as the CLIs.
// numberOfPixels is the voxel count of the fixed image the fractions refer to.
inline bool CudaRegularizationRequested(const MetricSettings & s)
{
  if(s.cudaHybrid){const auto it=s.backends.find("regularization");return it!=s.backends.end() && it->second=="cuda";}
  return s.cuda && !s.cudaAutomatic;
}

template<class T,class=void> struct HasPhysicalMetrics:std::false_type {};
template<class T> struct HasPhysicalMetrics<T,std::void_t<decltype(std::declval<T &>().SetPhysicalSettings(std::declval<std::vector<PhysicalMetricSettings>>()))>>:std::true_type {};

template <typename TMetric, typename TSpacing>
void ConfigureMetric(TMetric * metric, const MetricSettings & s, std::size_t numberOfPixels,
                     const TSpacing & ngfSpacing)
{
  if (!metric)
    throw std::invalid_argument("ConfigureMetric: null metric");
  s.ValidateExecution();
  if constexpr(HasPhysicalMetrics<TMetric>::value){metric->SetSpatialDerivativeConsistency(s.consistentSpatialDerivatives);metric->SetMetricBalancing(s.balancing);metric->SetPhysicalSettings(s.physical);metric->SetSoftDice(s.dice,s.threads);}
  else if(!s.physical.empty()||s.dice.Enabled())throw std::invalid_argument("physical metrics require shared registration adapter");
  metric->SetHybridExecution(s.cudaHybrid,s.backends);
  metric->SetMetricDiagnostics(s.diagnostics);
  metric->SetUseCachingOfBSplineWeights(s.useBSplineWeightCaching);
  metric->SetUseExplicitPDFDerivatives(s.explicitPDFDerivatives);
  metric->SetUseMattesV4(s.mattesV4);
  metric->SetNumberOfThreads(s.threads);
  metric->SetSamplingSeed(s.seed);
  metric->SetFixedSampler(static_cast<int>(s.sampler));
  metric->SetSamplerGradientFraction(s.samplerGradientFraction);metric->SetSamplerBoundaryFraction(s.samplerBoundaryFraction);metric->SetSamplerResidualFraction(s.samplerResidualFraction);metric->SetSamplerMemoryLimit(s.samplerMemoryLimit);
  metric->SetUseCUDA(s.cuda);
  metric->SetCudaExecutionOptions(s.cudaAutomatic,s.cudaOptions);
  metric->SetDerivativeMode(s.derivativeMode);
  metric->SetMainMetricIndex(s.mainMetric);
  metric->SetComputeOverlap(s.computeOverlap);
  metric->SetOverlapPadding(s.overlapPaddingVoxels);
  metric->SetOverlapPaddingMM(s.overlapPaddingMM);

  metric->SetAlpha(s.mi.weight);
  metric->SetAlphaDerivative(s.mi.derivative);
  metric->SetMANumberOfSamples(HistogramSampleCount(s.mi.sampling, s.minimumSamples, numberOfPixels));
  metric->SetBinNumbers(s.miBins);

  metric->SetFixedEta(s.fixedEta);
  metric->SetMovingEta(s.movingEta);
  metric->SetUniformForegroundEta(s.uniformForegroundEta);
  metric->SetEvaluator(s.ngfEvaluator);
  metric->SetLambda(s.ngf.weight);
  metric->SetLambdaDerivative(s.ngf.derivative);
  metric->SetNGFNumberOfSamples(SampleCount(s.ngf.sampling, numberOfPixels));
  metric->SetNGFSpacing(ngfSpacing);
  metric->SetNGFPrecomputeGradient(s.ngfPrecompute);
  metric->SetNGFReferenceAdjoint(s.ngfReferenceAdjoint);
  metric->SetNGFUseBSplineGridCache(s.ngfBSplineGridCache);
  metric->SetAutoEstimateEta(false); // Each negative coefficient requests its own estimate.

  metric->SetMSENumberOfSamples(SampleCount(s.mse.sampling, numberOfPixels));
  metric->SetNormalizeMSE(s.normalizeMSE);
  metric->SetNu(s.mse.weight);
  metric->SetNuDerivative(s.mse.derivative);

  metric->SetYota(s.nc.weight);
  metric->SetYotaDerivative(s.nc.derivative);
  metric->SetNCNumberOfSamples(SampleCount(s.nc.sampling, numberOfPixels));

  metric->SetNormalizeGD(s.normalizeGD);
  // ITK GD is a positive similarity to maximize; every shared objective minimizes.
  metric->SetRho(-s.gd.weight);
  metric->SetRhoDerivative(-s.gd.derivative);
  metric->SetGDNumberOfSamples(SampleCount(s.gd.sampling, numberOfPixels));

  metric->SetSigma(s.nmi.weight);
  metric->SetSigmaDerivative(s.nmi.derivative);
  metric->SetNMIBinNumbers(s.nmiBins);
  metric->SetNMINumberOfSamples(HistogramSampleCount(s.nmi.sampling, s.minimumSamples, numberOfPixels));

  if (s.useFixedImageThreshold)
    metric->SetFixedImageThreshold(s.fixedImageThreshold);
}

// Label term; call only when both label maps are available.
template <typename TMetric, typename TLabelImage>
void ConfigureLabelMetric(TMetric * metric, const LabelSettings & s, std::size_t numberOfPixels,
                          const TLabelImage * fixedLabels, const TLabelImage * movingLabels)
{
  metric->SetFixedLabelMap(fixedLabels);
  metric->SetMovingLabelMap(movingLabels);
  metric->SetLabelKappa(s.kappa);
  metric->SetLabelKappaDerivative(s.kappaDerivative);
  metric->SetLabelNumberOfSamples(LabelSampleCount(s.sampling, numberOfPixels));
  metric->SetLabelDistanceMax(s.distanceMax);
  metric->SetLabelUseNarrowBand(s.narrowBand);
  metric->SetLabelNarrowBandWidth(s.bandWidth);
  metric->SetLabelUseHuber(s.huber);
  metric->SetLabelHuberDelta(s.huberDelta);
  if (!s.kappaWeights.empty())
    metric->SetLabelKappaWeights(s.kappaWeights);
  if (!s.kappaDerivativeWeights.empty())
    metric->SetLabelKappaDerivativeWeights(s.kappaDerivativeWeights);
  else if (!s.kappaWeights.empty())
    metric->SetLabelKappaDerivativeWeights(s.kappaWeights);
}

} // namespace mplus
