#pragma once

#include "mplus/BSplineInit.h"
#include "mplus/NativeOptimizer.h"
#include "mplus/Regularization.h"
#include "mplus/MetricSettings.h"
#include "mplus/Pyramid.h"
#include "mplus/Transforms.h"
#include "mplus/DebugSnapshots.h"
#include "mplus/Convergence.h"
#include "mplus/ImageChannels.h"

#include "itkMplus.h"

#include "itkCompositeTransform.h"
#include "itkImageRegistrationMethod.h"
#include "itkLBFGSBOptimizer.h"
#include "itkLBFGSOptimizer.h"
#include "itkLinearInterpolateImageFunction.h"
#include "itkNearestNeighborInterpolateImageFunction.h"
#include "itkRegularStepGradientDescentOptimizer.h"
#include "itkResampleImageFilter.h"

#include <chrono>
#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace mplus
{

enum class LinearOptimizer
{
  RSGD, // itk::RegularStepGradientDescentOptimizer (legacy CLIs)
  ConjugateGradient, // maintained ITK/VNL nonlinear conjugate gradient
  LBFGS // itk::LBFGSOptimizer (unbounded quasi-Newton)
};

enum class ParameterScales
{
  Legacy,       // LinearScales: 1 for rotation/scale/matrix, translationScale for translations
  PhysicalShift // PhysicalShiftScales: equal physical displacement per scaled unit
};

// RegularStepGradientDescent settings of the linear CLIs (3DRegSimilarity / 3DRegAffine).
struct LinearOptimizerSettings
{
  LinearOptimizer type = LinearOptimizer::RSGD;
  ParameterScales scales = ParameterScales::Legacy;
  unsigned int iterations = 1000;
  double minimumStep = 0.1;
  double maximumStep = 1.0;
  double relaxation = 0.5;
  double gradientTolerance = 1e-4;
  // The CLIs reuse -G as the translation scale; kept separate here.
  double translationScale = 1e-4;
  // LBFGS only (iterations caps function evaluations; gradientTolerance is the
  // gradient convergence tolerance in scaled units).
  double lineSearchAccuracy = 0.9;
  double defaultStepLength = 1.0;
};

// Mesh and L-BFGS-B settings of 3DRegBsplines.
struct BSplineSettings
{
  NonrigidOptimizer type=NonrigidOptimizer::LBFGSB;
  double lineSearchAccuracy=.9,defaultStepLength=1,minimumStep=.01,maximumStep=1,relaxation=.5;
  double gridSpacingMM = 50.0;
  BSplineGridGeometry geometry = BSplineGridGeometry::Legacy;
  unsigned int borderKnots = 5;
  double marginMM = 0.0;
  double costFunctionConvergenceFactor = 1e7;
  double projectedGradientTolerance = 1e-5;
  unsigned int iterations = 1000;
  unsigned int evaluations = 500;
  unsigned int corrections = 5;
  int bound = 0; // 0 none, 1 lower, 2 both, 3 upper
  double lowerBound = 0.0;
  double upperBound = 0.0;
};

struct SVFSettings
{
  unsigned int squaringSteps=6;
  double paddingMM=4,minimumJacobian=1e-6,inverseToleranceMM=.1;
  void Validate() const
  {
    if(squaringSteps>12 || !std::isfinite(paddingMM) || paddingMM<0 || !std::isfinite(minimumJacobian) || minimumJacobian<=0 || !std::isfinite(inverseToleranceMM) || inverseToleranceMM<=0)
      throw std::invalid_argument("svf: invalid squaring_steps/padding_mm/minimum_jacobian/inverse_tolerance_mm");
  }
};
struct Stage
{
  std::string name;
  TransformKind kind = TransformKind::Similarity;
  MetricSettings metric;
  LinearOptimizerSettings linear;
  BSplineSettings bspline;
  SVFSettings svf;
  RegularizationSettings regularization;
  ConvergenceSettings convergence;
  // Only used by the first linear stage when no initial transform is given.
  Initializer initializer = Initializer::Moments;
  // B-spline stages: how the upstream transforms initialise this stage.
  BSplineInit bsplineInit = BSplineInit::Residual;
  // Coarse to fine. A single {1, 0} level reproduces the CLIs.
  std::vector<Level> levels{ Level{} };
  double defaultPixelValue = 0.0;
};

inline HistoryJson HistoryStageMetadata(const Stage & stage){HistoryJson j={{"family",ToString(stage.kind)},{"optimizer",stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF?(stage.bspline.type==NonrigidOptimizer::LBFGSB?"lbfgsb":stage.bspline.type==NonrigidOptimizer::LBFGS?"lbfgs":"rsgd"):(stage.linear.type==LinearOptimizer::RSGD?"rsgd":stage.linear.type==LinearOptimizer::LBFGS?"lbfgs":"conjugate_gradient")},{"derivative_mode",Name(stage.metric.GetDerivativeComposition())},{"sampling_seed",stage.metric.seed},{"threads",stage.metric.threads},{"regularization",{{"bending",stage.regularization.bending},{"rigidity",stage.regularization.rigidity}}}};for(const auto & term:std::vector<std::pair<std::string,MetricTerm>>{{"mi",stage.metric.mi},{"nmi",stage.metric.nmi},{"ngf",stage.metric.ngf},{"mse",stage.metric.mse},{"nc",stage.metric.nc},{"gd",stage.metric.gd}})if(term.second.weight||term.second.derivative)j["configured_weights"][term.first]={{"value",term.second.weight},{"derivative",term.second.derivative}};for(const auto & term:stage.metric.physical)j["configured_weights"][term.kind]={{"value",term.weight},{"derivative",term.derivative}};return j;}

inline void ValidateOptimizerCompatibility(const Stage & stage,bool joint=false)
{
 stage.convergence.Validate();stage.metric.ValidateExecution();const bool nonlinear=stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF;
 const bool rsgd=nonlinear?stage.bspline.type==NonrigidOptimizer::RSGD:stage.linear.type==LinearOptimizer::RSGD;
 const bool itkApproximate=std::any_of(stage.metric.physical.begin(),stage.metric.physical.end(),[](const auto & metric){return (metric.kind=="ants_nc"||metric.kind=="joint_histogram_mi")&&metric.Enabled();});
 if(itkApproximate&&(!rsgd||stage.kind==TransformKind::SVF))throw std::invalid_argument("ITK ANTS neighborhood correlation and joint-histogram MI use approximate neighborhood/PDF derivatives; use independent non-SVF rsgd (line-search and SVF are unsupported)");
 if(stage.metric.GetDerivativeComposition()==DerivativeComposition::NormalizedDirection&&(!rsgd||joint))throw std::invalid_argument("normalized_direction requires independent rsgd; it is not a scalar-objective derivative");
 if(stage.convergence.earlyStop&&(joint||stage.kind==TransformKind::SVF||(!rsgd&&(!nonlinear||stage.bspline.type!=NonrigidOptimizer::LBFGSB))))throw std::invalid_argument("convergence early_stop requires independent native lbfgsb B-spline or rsgd linear/B-spline; SVF and joint stopping remain unsupported");
 if(nonlinear&&stage.bspline.type!=NonrigidOptimizer::LBFGSB&&stage.bspline.bound)throw std::invalid_argument("nonrigid bounds require lbfgsb");
}

inline void ValidateChannelOptimizerCompatibility(const Stage & stage,const std::vector<ImageChannel> & channels,bool joint=false)
{
 for(const auto & channel:channels){auto component=stage;component.metric=channel.metric;ValidateOptimizerCompatibility(component,joint);if(stage.metric.balancing.enabled&&component.metric.derivativeMode!=0)throw std::invalid_argument("fixed balancing requires weighted_sum in every channel");}
}

struct LevelReport
{
  std::string stage;
  unsigned int level = 0;
  itk::Vector<double, 3> spacing;
  itk::Size<3> size;
  unsigned int iterations = 0;
  unsigned long evaluations = 0; // metric evaluations (value and/or derivative)
  double value = 0.0;
  std::string stopCondition;
  std::size_t velocityCachedBytes=0;
  bool checkpointRejected=false;
  double seconds = 0.0;
  std::string execution;
  std::string sampling;
  HistoryJson convergence=HistoryJson::object();
  cuda::Statistics cudaStatistics,regularizationCudaStatistics;
  std::map<std::string,std::array<double,3>> metricDiagnostics;
  CompositionReport composition;
  bool diagnosticsAtReturnedParameters=false;
  bool objectiveAtReturnedParameters=false;
  std::size_t regularizerCachedBytes=0;
  itk::Vector<double,3> knotSpacingMM{};
  itk::Size<3> meshSize{};
  itk::Size<3> coefficientSize{};
  double regularizationValue = 0.0;
  std::size_t regularizationSamples = 0;
};

// Multistage, multiresolution registration with the itk::Mplus metric.
// Result transform maps fixed to moving points: x_m = L(D(B1(B2(...(x_f))))), where D is a
// non-B-spline initial deformation (e.g. a displacement field) kept by residual stages.
template <typename TImage = itk::Image<float, 3>>
class Registration
{
public:
  using ImageType = TImage;
  using MetricType = RegularizedMetric<ImageType>;
  using LabelImageType = typename MetricType::LabelImageType;
  using CompositeTransformType = itk::CompositeTransform<double, 3>;

  struct Result
  {
    typename CompositeTransformType::Pointer transform;
    LinearTransform::Pointer linear; // null when no linear stage or initial transform
    TransformType::Pointer deformation; // initial non-B-spline deformation, null unless given
    std::vector<BSplineTransform::Pointer> bsplines;
    std::vector<LevelReport> reports;
    std::vector<std::pair<std::string, FitReport>> fits; // B-spline initialisation fits per stage
  };

  void SetFixedImage(const ImageType * image) { m_Fixed = image; }
  void SetMovingImage(const ImageType * image) { m_Moving = image; }
  void SetFixedLabels(const LabelImageType * labels) { m_FixedLabels = labels; }
  void SetMovingLabels(const LabelImageType * labels) { m_MovingLabels = labels; }
  // Any fixed -> moving transform: linear, B-spline, displacement field or a composite of them.
  // Leading linear components become the linear part; the rest is kept as given.
  void SetInitialTransform(const TransformType * transform) { m_Initial = transform; }
  void SetInitialLinearTransform(const LinearTransform * transform) { m_Initial = transform; }
  // Landmark pairs (physical mm, fixed -> moving). They initialise the first stage: a linear
  // stage by itk::LandmarkBasedTransformInitializer, a B-spline stage by a least-squares fit.
  void SetInitialLandmarks(const std::vector<PointType> & fixed, const std::vector<PointType> & moving)
  {
    if (fixed.size() != moving.size())
      throw std::invalid_argument("Registration: fixed and moving landmark counts differ");
    m_FixedLandmarks = fixed;
    m_MovingLandmarks = moving;
  }
  void SetRegularizationWeights(const BSplineRegularizer::WeightImage * image) { m_RegularizationWeights = image; }
  void SetRegularizationLabels(const BSplineRegularizer::LabelImage * image) { m_RegularizationLabels = image; }
  void SetChannels(const std::vector<ImageChannel> & channels){m_Channels=channels;for(auto & c:m_Channels)c.Load();}
  const std::vector<ImageChannel> & GetChannels() const {return m_Channels;}
  void SetDebugObserver(DebugObserver observer) { m_DebugObserver=std::move(observer); }
  DebugObserver GetDebugObserver() const {return m_DebugObserver;}
  void AddStage(const Stage & stage) { m_Stages.push_back(stage); }
  const std::vector<Stage> & GetStages() const { return m_Stages; }

  Result Run() const
  {
    if (!m_Fixed || !m_Moving)
      throw std::invalid_argument("Registration: fixed and moving images are required");
    if (m_Stages.empty())
      throw std::invalid_argument("Registration: no stages");

    for(const auto & stage:m_Stages)if(stage.kind==TransformKind::SVF)throw std::invalid_argument("SVF stages require PairRegistration");
    Result result;
    m_FixedLevels.clear();
    m_FixedLevelLabels.clear();
    if (m_Initial && !m_FixedLandmarks.empty())
      throw std::invalid_argument("Registration: give an initial transform or landmarks, not both");
    if (m_Initial)
      Decompose(m_Initial, result);
    if (!m_FixedLandmarks.empty() && m_Stages.front().kind != TransformKind::BSpline)
      result.linear = LandmarkLinearTransform(m_Stages.front().kind, m_FixedLandmarks, m_MovingLandmarks);
    for (const Stage & stage : m_Stages)
    {
      if (stage.levels.empty())
        throw std::invalid_argument("Registration: stage '" + stage.name + "' has no levels");
      stage.regularization.Validate();
      if (stage.regularization.Enabled() && stage.metric.derivativeMode != 0)
        throw std::invalid_argument("regularization requires derivative_mode=0 (additive objective)");
      if (stage.regularization.Enabled() && stage.kind != TransformKind::BSpline)
        throw std::invalid_argument("regularization is only supported for B-spline stages");
      if(m_DebugObserver)m_DebugObserver(Upstream(result,true),stage.name,0,0,NAN,"stage_start",HistoryStageMetadata(stage));
      if (stage.kind == TransformKind::BSpline)
        RunBSplineStage(stage, result);
      else
        RunLinearStage(stage, result);
      if(m_DebugObserver)m_DebugObserver(Upstream(result,true),stage.name,0,0,NAN,"stage_end",HistoryStageMetadata(stage));
    }

    result.transform = Upstream(result, true);
    m_FixedLevels.clear();
    m_FixedLevelLabels.clear();
    return result;
  }

private:
  using RegistrationType = itk::ImageRegistrationMethod<ImageType, ImageType>;
  using InterpolatorType = itk::LinearInterpolateImageFunction<ImageType, double>;

  // Splits an initial transform into a linear part (the leading linear components, composed)
  // and the remaining deformation (B-splines when all are B-splines, otherwise one transform).
  static void Decompose(const TransformType * initial, Result & result)
  {
    std::vector<TransformType::ConstPointer> parts;
    const std::function<void(const TransformType *)> flatten = [&](const TransformType * t) {
      if (const auto * c = dynamic_cast<const CompositeTransformType *>(t))
        for (unsigned int i = 0; i < c->GetNumberOfTransforms(); ++i)
          flatten(c->GetNthTransformConstPointer(i));
      else
        parts.push_back(t);
    };
    flatten(initial);
    std::size_t i = 0;
    for (; i < parts.size(); ++i)
    {
      const auto * l = dynamic_cast<const LinearTransform *>(parts[i].GetPointer());
      if (!l)
        break;
      if (!result.linear)
      {
        result.linear = MakeLinearTransform(TransformKind::Affine);
        CopyLinearTransform(l, result.linear);
        continue;
      }
      // x_m = L(l(x)): M = M_L M_l, o = M_L o_l + o_L.
      const auto m = result.linear->GetMatrix() * l->GetMatrix();
      const auto o = result.linear->GetMatrix() * l->GetOffset() + result.linear->GetOffset();
      result.linear->SetMatrix(m);
      result.linear->SetOffset(o);
    }
    bool allBSplines = i < parts.size();
    for (std::size_t j = i; j < parts.size(); ++j)
      allBSplines = allBSplines && dynamic_cast<const BSplineTransform *>(parts[j].GetPointer());
    if (allBSplines)
    {
      for (std::size_t j = i; j < parts.size(); ++j)
      {
        BSplineTransform::Pointer b = dynamic_cast<BSplineTransform *>(parts[j]->Clone().GetPointer());
        result.bsplines.push_back(b);
      }
    }
    else if (i + 1 == parts.size())
      result.deformation = parts[i]->Clone();
    else if (i < parts.size())
    {
      auto rest = CompositeTransformType::New();
      for (std::size_t j = i; j < parts.size(); ++j)
        rest->AddTransform(parts[j]->Clone());
      result.deformation = rest.GetPointer();
    }
  }

  // Composite of the transforms found so far: x_m = L(D(B1(...(x_f)))).
  static typename CompositeTransformType::Pointer Upstream(const Result & result, bool includeLinear)
  {
    auto composite = CompositeTransformType::New();
    if (includeLinear && result.linear)
      composite->AddTransform(result.linear);
    if (result.deformation)
      composite->AddTransform(result.deformation);
    for (const auto & b : result.bsplines)
      composite->AddTransform(b);
    return composite;
  }

  template <typename TPixelImage, typename TInterpolator>
  typename TPixelImage::ConstPointer Warp(const TPixelImage * image, const itk::Transform<double, 3, 3> * transform,
                                         double defaultValue) const
  {
    auto resample = itk::ResampleImageFilter<TPixelImage, TPixelImage>::New();
    resample->SetInput(image);
    resample->SetTransform(transform);
    resample->SetInterpolator(TInterpolator::New());
    resample->SetSize(m_Fixed->GetLargestPossibleRegion().GetSize());
    resample->SetOutputOrigin(m_Fixed->GetOrigin());
    resample->SetOutputSpacing(m_Fixed->GetSpacing());
    resample->SetOutputDirection(m_Fixed->GetDirection());
    resample->SetDefaultPixelValue(static_cast<typename TPixelImage::PixelType>(defaultValue));
    resample->Update();
    return resample->GetOutput();
  }

  // The fixed pyramid is invariant across stages; levels are built once per Run.
  using LevelKey = std::pair<unsigned int, double>;
  typename ImageType::ConstPointer FixedLevel(const Level & level) const
  {
    auto & image = m_FixedLevels[{ level.shrinkFactor, level.smoothingSigmaMM }];
    if (!image)
      image = MakeLevelImage<ImageType>(m_Fixed, level);
    return image;
  }
  typename LabelImageType::ConstPointer FixedLevelLabels(const Level & level) const
  {
    auto & labels = m_FixedLevelLabels[{ level.shrinkFactor, level.smoothingSigmaMM }];
    if (!labels)
      labels = MakeLevelLabels<LabelImageType>(m_FixedLabels, level);
    return labels;
  }

  // Runs one level with a fresh metric; returns the optimized parameters through the transform.
  template <typename TOptimizer>
  void RunLevel(const Stage & stage, unsigned int levelIndex, itk::Transform<double, 3, 3> * transform,
                TOptimizer * optimizer, const ImageType * moving, const LabelImageType * movingLabels,
                Result & result) const
  {
    ValidateOptimizerCompatibility(stage);
    ValidateChannelOptimizerCompatibility(stage,m_Channels);
    const Level & level = stage.levels[levelIndex];
    const auto fixed = FixedLevel(level);
    const auto movingLevel = MakeLevelImage<ImageType>(moving, level);
    const std::size_t nPixels = fixed->GetLargestPossibleRegion().GetNumberOfPixels();

    // Coarser levels never evaluate NGF on a grid finer than the level image.
    typename ImageType::SpacingType ngfSpacing;
    if (stage.metric.ngfSpacing.size() != 3)
      throw std::invalid_argument("Registration: ngfSpacing needs 3 values");
    for (unsigned int i = 0; i < 3; ++i)
      ngfSpacing[i] = level.shrinkFactor > 1 ? std::max(stage.metric.ngfSpacing[i], fixed->GetSpacing()[i])
                                             : stage.metric.ngfSpacing[i];

    auto metric = MetricType::New();
    ConfigureMetric(metric.GetPointer(), stage.metric, nPixels, ngfSpacing);
    typename LabelImageType::ConstPointer fixedLabels, movingLabelsLevel;
    if (m_FixedLabels && movingLabels)
    {
      fixedLabels = FixedLevelLabels(level);
      movingLabelsLevel = MakeLevelLabels<LabelImageType>(movingLabels, level);
      ConfigureLabelMetric(metric.GetPointer(), stage.metric.label, nPixels, fixedLabels.GetPointer(),
                           movingLabelsLevel.GetPointer());
    }

    if(!stage.metric.physical.empty()&&stage.kind==TransformKind::BSpline)metric->SetLandmarkUpstream(Upstream(result,true));
    if(stage.kind==TransformKind::BSpline&&std::any_of(stage.metric.physical.begin(),stage.metric.physical.end(),[](const auto & s){return s.Enabled()&&s.kind!="landmark";})){auto total=Upstream(result,true);if(total->GetNumberOfTransforms())metric->SetPhysicalMovingImage(MakeLevelImage<TImage>(m_Moving,level),total);}
    metric->regularizer.SetCudaExecution(CudaRegularizationRequested(stage.metric),stage.metric.cudaAutomatic||stage.metric.cudaHybrid,stage.metric.cudaOptions);
    metric->regularizer.SetThreads(stage.metric.threads);
    if (stage.regularization.Enabled())
      metric->regularizer.Initialize(dynamic_cast<BSplineTransform *>(transform), m_Fixed,
                                    stage.regularization, m_RegularizationWeights, m_RegularizationLabels);

    ConfigureImageChannels(metric.GetPointer(),m_Channels,level,transform,stage.kind==TransformKind::BSpline?Upstream(result,true).GetPointer():nullptr,stage.metric.consistentWeights||stage.metric.balancing.enabled);
    auto registration = RegistrationType::New();
    registration->SetMetric(metric);
    registration->SetOptimizer(optimizer);
    registration->SetInterpolator(InterpolatorType::New());
    registration->SetNumberOfWorkUnits(stage.metric.threads);
    registration->SetTransform(transform);
    registration->SetFixedImage(fixed);
    registration->SetMovingImage(movingLevel);
    registration->SetFixedImageRegion(fixed->GetBufferedRegion());
    registration->SetInitialTransformParameters(transform->GetParameters());

    ConvergenceMonitor monitor(stage.convergence);
    const auto snapshot=[&](const auto & parameters,double value,unsigned iteration,const std::string & event){
      if(!m_DebugObserver)return;
      auto part=transform->Clone();part->SetParameters(parameters);TransformType::Pointer total=part;
      if(stage.kind==TransformKind::BSpline){auto upstream=Upstream(result,true);if(upstream->GetNumberOfTransforms())total=Compose(upstream,part);}
      auto metadata=HistoryStageMetadata(stage);metadata["backend"]=event=="level"?"not initialized":metric->GetExecutionDescription();metadata["iteration_observation"]=event=="iteration"?"accepted native iteration":"boundary; not an accepted iteration";HistoryMetricMetadata(metric.GetPointer(),parameters,metadata);if(stage.convergence.enabled&&!monitor.Last().empty())metadata["convergence"]=monitor.Last();m_DebugObserver(total,stage.name,levelIndex,iteration,value,event,metadata);
    };
    std::vector<PhysicalPoint> probes;
    const auto mapped=[&](const auto & p){auto part=transform->Clone();part->SetParameters(p);TransformType::Pointer total=part;if(stage.kind==TransformKind::BSpline){auto upstream=Upstream(result,true);if(upstream->GetNumberOfTransforms())total=Compose(upstream,part);}return MapConvergenceProbes(total,probes);};
    if(stage.convergence.enabled){probes=ConvergenceProbes(fixed.GetPointer(),stage.convergence.probes);monitor.Initialize(mapped(transform->GetParameters()));}
    AcceptedDebugObserver::Pointer observer;unsigned long debugTag=0;
    unsigned savedMaximum=0;bool stoppedByMotion=false;
    if constexpr(std::is_same_v<TOptimizer,itk::LBFGSBOptimizer>)savedMaximum=optimizer->GetMaximumNumberOfIterations();
    if(m_DebugObserver)snapshot(transform->GetParameters(),std::numeric_limits<double>::quiet_NaN(),0,"level");
    if(m_DebugObserver||stage.convergence.enabled){observer=AcceptedDebugObserver::New();observer->callback=[&](const auto & p,double v,unsigned i){
      HistoryJson diagnostics=HistoryJson::object();if(stage.convergence.enabled&&stage.metric.diagnostics)HistoryMetricMetadata(metric.GetPointer(),p,diagnostics);
      if(stage.convergence.enabled&&monitor.Observe(mapped(p),v,i,diagnostics)){
        if constexpr(std::is_same_v<TOptimizer,itk::LBFGSBOptimizer>){optimizer->SetMaximumNumberOfIterations(0);stoppedByMotion=true;}
        else if constexpr(std::is_same_v<TOptimizer,itk::RegularStepGradientDescentOptimizer>){optimizer->StopOptimization();stoppedByMotion=true;}
      }
      snapshot(p,v,i,"iteration");
    };debugTag=optimizer->AddObserver(itk::IterationEvent(),observer);}
    const auto cleanup=[&](){if(observer)optimizer->RemoveObserver(debugTag);if constexpr(std::is_same_v<TOptimizer,itk::LBFGSBOptimizer>)optimizer->SetMaximumNumberOfIterations(savedMaximum);};
    const auto start = std::chrono::steady_clock::now();
    try{registration->Update();}catch(...){cleanup();throw;}
    cleanup();
    const typename RegistrationType::ParametersType last = registration->GetLastTransformParameters();
    transform->SetParameters(last);

    LevelReport report;
    report.knotSpacingMM.Fill(0.0);
    report.meshSize.Fill(0);
    report.coefficientSize.Fill(0);
    if (const auto * bs = dynamic_cast<const BSplineTransform *>(transform))
    {
      report.meshSize = bs->GetTransformDomainMeshSize();
      report.coefficientSize = bs->GetCoefficientImages()[0]->GetLargestPossibleRegion().GetSize();
      for (unsigned int a=0;a<3;++a)
        report.knotSpacingMM[a] = bs->GetTransformDomainPhysicalDimensions()[a] / report.meshSize[a];
      report.regularizationValue = metric->regularizer.Evaluate(transform->GetParameters());
      report.regularizationSamples = metric->regularizer.Samples();
    }
    report.stage = stage.name.empty() ? ToString(stage.kind) : stage.name;
    report.level = levelIndex;
    report.spacing = fixed->GetSpacing();
    report.size = fixed->GetLargestPossibleRegion().GetSize();
    // vnl_lbfgs reports one iteration per function evaluation.
    if constexpr (std::is_same_v<TOptimizer, itk::LBFGSOptimizer>)
      report.iterations = optimizer->GetOptimizer() ? optimizer->GetOptimizer()->get_num_iterations() : 0;
    else
      report.iterations = optimizer->GetCurrentIteration();
    report.evaluations = metric->GetNumberOfEvaluations();
    report.value = optimizer->GetValue();
    if constexpr(std::is_base_of_v<itk::SingleValuedNonLinearVnlOptimizer,TOptimizer>)report.objectiveAtReturnedParameters=optimizer->GetCachedCurrentPosition()==last&&optimizer->GetCachedValue()==report.value;
    report.stopCondition = optimizer->GetStopConditionDescription();
    if(stoppedByMotion)report.stopCondition+="; optional physical-motion early stop (not anatomical acceptance or objective convergence)";
    if(stage.convergence.enabled){constexpr bool supported=std::is_same_v<TOptimizer,itk::LBFGSBOptimizer>||std::is_same_v<TOptimizer,itk::RegularStepGradientDescentOptimizer>;report.convergence=monitor.Report(supported?"accepted iterations":"level boundaries only; native accepted iterations unavailable");}
    report.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    report.execution=metric->GetExecutionDescription();report.sampling=metric->GetFixedSamplingDescription();
    if(stage.regularization.Enabled()) report.execution+="; "+metric->regularizer.ExecutionDescription();
    report.cudaStatistics=metric->GetCudaStatistics();
    report.regularizationCudaStatistics=metric->regularizer.CudaStatistics();
    report.metricDiagnostics=metric->GetMetricDiagnosticTerms();report.composition=metric->GetCompositionReport();
    report.diagnosticsAtReturnedParameters=metric->GetMetricDiagnosticParameters()==last;
    report.regularizerCachedBytes=metric->regularizer.CachedBytes();
    result.reports.push_back(report);
    if(m_DebugObserver)snapshot(last,report.objectiveAtReturnedParameters?report.value:NAN,report.iterations,"level_end");
  }

  void RunLinearStage(const Stage & stage, Result & result) const
  {
    if (!result.bsplines.empty() || result.deformation)
      throw std::invalid_argument("Registration: linear stage '" + stage.name +
                                  "' after a B-spline stage or deformable initial transform");
    LinearTransform::Pointer transform = MakeLinearTransform(stage.kind);
    if (result.linear)
      CopyLinearTransform(result.linear, transform);
    else
      InitializeLinearTransform(transform.GetPointer(), stage.initializer, m_Fixed.GetPointer(), m_Moving.GetPointer());

    const LinearOptimizerSettings & s = stage.linear;
    const bool lbfgs = s.type == LinearOptimizer::LBFGS;
    const bool lineSearch=s.type!=LinearOptimizer::RSGD;
    if (lineSearch && s.scales == ParameterScales::Legacy)
      throw std::invalid_argument("Registration: lbfgs needs physical_shift scales");
    const auto scales = s.scales == ParameterScales::PhysicalShift
                          ? PhysicalShiftScales(transform.GetPointer(), m_Fixed.GetPointer(), lineSearch ? 1 : 2)
                          : LinearScales(transform, s.translationScale);
    const auto runLevels = [&](auto * optimizer) {
      for (unsigned int l = 0; l < stage.levels.size(); ++l)
        RunLevel(stage, l, transform.GetPointer(), optimizer, m_Moving.GetPointer(), m_MovingLabels.GetPointer(),
                 result);
    };
    if(s.type==LinearOptimizer::ConjugateGradient){auto optimizer=ConfiguredConjugateGradient::New();optimizer->SetScales(scales);optimizer->evaluations=s.iterations;optimizer->gradientTolerance=s.gradientTolerance;runLevels(optimizer.GetPointer());}
    else if (lbfgs)
    {
      auto optimizer = CheckedLBFGSOptimizer::New();
      optimizer->SetScales(scales);
      optimizer->SetMaximumNumberOfFunctionEvaluations(s.iterations);
      optimizer->SetGradientConvergenceTolerance(s.gradientTolerance);
      optimizer->SetLineSearchAccuracy(s.lineSearchAccuracy);
      optimizer->SetDefaultStepLength(s.defaultStepLength);
      runLevels(optimizer.GetPointer());
    }
    else
    {
      auto optimizer = itk::RegularStepGradientDescentOptimizer::New();
      optimizer->SetScales(scales);
      optimizer->SetNumberOfIterations(s.iterations);
      optimizer->SetMinimumStepLength(s.minimumStep);
      optimizer->SetRelaxationFactor(s.relaxation);
      optimizer->SetGradientMagnitudeTolerance(s.gradientTolerance);
      optimizer->SetMaximumStepLength(s.maximumStep);
      runLevels(optimizer.GetPointer());
    }
    result.linear = transform;
  }

  void RunBSplineStage(const Stage & stage, Result & result) const
  {
    const BSplineSettings & b = stage.bspline;
    auto transform = MakeBSplineTransform(m_Fixed.GetPointer(), b.gridSpacingMM, b.borderKnots, b.marginMM, b.geometry);
    const unsigned int n = transform->GetNumberOfParameters();
    const std::string name = stage.name.empty() ? ToString(stage.kind) : stage.name;

    // Absorbed transforms are removed from the result, so they are never applied twice.
    const bool deformable = result.deformation || !result.bsplines.empty();
    const bool absorbLinear = stage.bsplineInit == BSplineInit::Approximate && result.linear;
    if ((stage.bsplineInit != BSplineInit::Residual && deformable) || absorbLinear)
    {
      const auto source = Upstream(result, absorbLinear);
      result.fits.emplace_back(name, FitBSplineToTransform(transform, source, m_Fixed));
      if (absorbLinear)
        result.linear = nullptr;
      result.deformation = nullptr;
      result.bsplines.clear();
    }
    else if (!m_FixedLandmarks.empty() && &stage == &m_Stages.front())
      result.fits.emplace_back(name, FitBSplineToLandmarks(transform, m_FixedLandmarks, m_MovingLandmarks));

    // The penalty applies to this stage. It is invariant under an upstream rigid map,
    // but a nonrigid upstream map would require the full composition chain rule.
    if (stage.regularization.Enabled())
    {
      if (result.deformation || !result.bsplines.empty())
        throw std::invalid_argument("regularization: absorb upstream deformations with initializer=refine/approximate first");
      if (result.linear)
      {
        const auto matrix = result.linear->GetMatrix();
        const auto gram = matrix.GetTranspose() * matrix.GetVnlMatrix();
        for (unsigned int i=0;i<3;++i) for (unsigned int j=0;j<3;++j)
          if (std::abs(gram[i][j] - (i==j ? 1.0 : 0.0)) > 1e-8)
            throw std::invalid_argument("regularization: absorb nonrigid linear upstream with initializer=approximate first");
      }
    }

    // Pre-warp the moving data with the remaining upstream transforms (as 3DRegBsplines -W does).
    typename ImageType::ConstPointer moving = m_Moving;
    typename LabelImageType::ConstPointer movingLabels = m_MovingLabels;
    if (result.linear || result.deformation || !result.bsplines.empty())
    {
      const auto current = Upstream(result, true);
      moving = Warp<ImageType, InterpolatorType>(m_Moving, current, stage.defaultPixelValue);
      if (m_MovingLabels)
        movingLabels = Warp<LabelImageType, itk::NearestNeighborInterpolateImageFunction<LabelImageType, double>>(
          m_MovingLabels, current, 0.0);
    }

    NativeOptimizer driver(b,n);
    driver.Visit([&](auto * optimizer){for(unsigned l=0;l<stage.levels.size();++l)RunLevel(stage,l,transform.GetPointer(),optimizer,moving.GetPointer(),movingLabels.GetPointer(),result);});
    result.bsplines.push_back(transform);
  }

  typename ImageType::ConstPointer m_Fixed;
  typename ImageType::ConstPointer m_Moving;
  typename LabelImageType::ConstPointer m_FixedLabels;
  typename LabelImageType::ConstPointer m_MovingLabels;
  BSplineRegularizer::WeightImage::ConstPointer m_RegularizationWeights;
  BSplineRegularizer::LabelImage::ConstPointer m_RegularizationLabels;
  TransformType::ConstPointer m_Initial;
  std::vector<PointType> m_FixedLandmarks, m_MovingLandmarks;
  std::vector<Stage> m_Stages;
  DebugObserver m_DebugObserver;
  std::vector<ImageChannel> m_Channels;
  mutable std::map<LevelKey, typename ImageType::ConstPointer> m_FixedLevels;
  mutable std::map<LevelKey, typename LabelImageType::ConstPointer> m_FixedLevelLabels;
};

} // namespace mplus
