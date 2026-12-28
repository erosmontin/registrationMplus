#pragma once

#include "mplus/BSplineInit.h"
#include "mplus/ROISurface.h"
#include "mplus/NativeOptimizer.h"
#include "mplus/Progress.h"
#include "mplus/Regularization.h"
#include "mplus/MetricSettings.h"
#include "mplus/Pyramid.h"
#include "mplus/Transforms.h"
#include "mplus/DebugSnapshots.h"
#include "mplus/Convergence.h"
#include "mplus/ImageChannels.h"
#include "mplus/DeformationQuality.h"
#include <optional>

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

enum class ParameterScales
{
  Legacy,       // LinearScales: 1 for rotation/scale/matrix, translationScale for translations
  PhysicalShift // PhysicalShiftScales: equal physical displacement per scaled unit
};

// Native ITK linear optimizer settings.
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
  double learningRate=.01,parameterTolerance=1e-5,valueTolerance=1e-5,simplexDelta=.1;
  double initialRadius=.1,growthFactor=1.05,shrinkFactor=.95,evolutionEpsilon=1e-6;
  double spsaA=1,spsaC=.1,spsaStability=10,spsaAlpha=.602,spsaGamma=.101,spsaTolerance=1e-6;
  unsigned lineIterations=20,spsaMinimumIterations=10,spsaPerturbations=1,maximumGridEvaluations=100000;
  double gridStep=1;
  std::vector<unsigned> gridSteps;
  std::string frprMethod="polak_ribiere";
  static std::vector<unsigned> DefaultGridSteps(TransformKind kind){std::vector<unsigned> result(kind==TransformKind::Rigid?6:kind==TransformKind::Similarity?7:kind==TransformKind::Scale?3:12,0);const unsigned first=kind==TransformKind::Scale?0:kind==TransformKind::Affine?9:3;for(unsigned i=first;i<first+3;++i)result[i]=1;return result;}
  void Validate(TransformKind kind) const {
    const bool extra=type!=LinearOptimizer::RSGD&&type!=LinearOptimizer::LBFGS&&type!=LinearOptimizer::ConjugateGradient;
    if(!extra)return;
    if(scales!=ParameterScales::PhysicalShift)throw std::invalid_argument("additional native linear optimizers require physical_shift scales");
    const auto positive=[](double x){return std::isfinite(x)&&x>0;};
    if(!iterations||!positive(learningRate)||!positive(parameterTolerance)||!positive(valueTolerance)||!positive(simplexDelta)||!positive(defaultStepLength)||!lineIterations||
       !positive(initialRadius)||!positive(evolutionEpsilon)||!std::isfinite(growthFactor)||growthFactor<=1||!std::isfinite(shrinkFactor)||shrinkFactor<=0||shrinkFactor>=1||
       !positive(spsaA)||!positive(spsaC)||!std::isfinite(spsaStability)||spsaStability<0||!positive(spsaAlpha)||!positive(spsaGamma)||!positive(spsaTolerance)||!spsaPerturbations||
       !positive(gridStep)||!maximumGridEvaluations)throw std::invalid_argument("invalid native linear optimizer budgets/steps/tolerances");
    if(type==LinearOptimizer::SPSA&&spsaMinimumIterations>iterations)throw std::invalid_argument("spsa minimum_iterations exceeds iterations");
    if(frprMethod!="polak_ribiere"&&frprMethod!="fletcher_reeves")throw std::invalid_argument("frpr method must be polak_ribiere or fletcher_reeves");
    if(type==LinearOptimizer::Exhaustive){
      const unsigned n=kind==TransformKind::Rigid?6:kind==TransformKind::Similarity?7:kind==TransformKind::Scale?3:12;
      if(!gridSteps.empty()&&gridSteps.size()!=n)throw std::invalid_argument("exhaustive steps must match active parameter count");
      const auto effective=gridSteps.empty()?DefaultGridSteps(kind):gridSteps;
      const auto limit=std::min(iterations,maximumGridEvaluations);
      std::size_t count=1;for(unsigned i=0;i<n;++i){const std::size_t steps=effective[i];if(steps>100000||2*steps+1>limit/count)throw std::invalid_argument("exhaustive grid exceeds iterations/maximum_grid_evaluations budget");count*=2*steps+1;}
    }
  }
};

// Native nonrigid mesh and optimizer settings.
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
struct RetrySettings
{
  double sampling=0,stepScale=1,gridSpacingMM=0,bending=-1,rigidity=-1;
  std::string optimizer;
  void Validate()const{
    if(!std::isfinite(sampling)||sampling<0||sampling>1||!std::isfinite(stepScale)||stepScale<=0||!std::isfinite(gridSpacingMM)||gridSpacingMM<0||!std::isfinite(bending)||(bending<0&&bending!=-1)||!std::isfinite(rigidity)||(rigidity<0&&rigidity!=-1))
      throw std::invalid_argument("invalid recovery sampling/step/grid/regularization settings");
  }
};
struct Stage
{
  std::string name;
  std::string method="image";
  ROISurfaceSettings roiSurface;
  std::string linearHandoff="replace"; // compose retains upstream and optimizes only a new linear correction
  TransformKind kind = TransformKind::Similarity;
  MetricSettings metric;
  LinearOptimizerSettings linear;
  BSplineSettings bspline;
  SVFSettings svf;
  RegularizationSettings regularization;
  ConvergenceSettings convergence;
  ResolutionStrategy resolution;
  std::optional<DeformationQualitySettings> qualityOverride;
  bool requiredROIs=false;
  std::vector<RetrySettings> retries;
  // Full linear initialization is used only without an upstream map. Scale-only
  // stages also use this setting to choose their fixed-space scaling centre.
  Initializer initializer = Initializer::Moments;
  // B-spline stages: how the upstream transforms initialise this stage.
  BSplineInit bsplineInit = BSplineInit::Residual;
  // Coarse to fine. A single {1, 0} level reproduces the CLIs.
  std::vector<Level> levels{ Level{} };
  double defaultPixelValue = 0.0;
};

inline HistoryJson HistoryStageMetadata(const Stage & stage){if(stage.method=="roi_surface")return {{"family",ToString(stage.kind)},{"method","roi_surface"},{"execution","CPU"},{"optimizer","per-label rigid ICP and B-spline coefficient fit"}};HistoryJson j={{"family",ToString(stage.kind)},{"linear_handoff",stage.linearHandoff},{"optimizer",stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF?NonrigidOptimizerName(stage.bspline.type):(LinearOptimizerName(stage.linear.type))},{"derivative_mode",Name(stage.metric.GetDerivativeComposition())},{"sampling_seed",stage.metric.seed},{"threads",stage.metric.threads},{"regularization",{{"bending",stage.regularization.bending},{"rigidity",stage.regularization.rigidity}}}};for(const auto & term:std::vector<std::pair<std::string,MetricTerm>>{{"mi",stage.metric.mi},{"nmi",stage.metric.nmi},{"ngf",stage.metric.ngf},{"mse",stage.metric.mse},{"nc",stage.metric.nc},{"gd",stage.metric.gd}})if(term.second.weight||term.second.derivative)j["configured_weights"][term.first]={{"value",term.second.weight},{"derivative",term.second.derivative}};for(const auto & term:stage.metric.physical)j["configured_weights"][term.kind]={{"value",term.weight},{"derivative",term.derivative}};return j;}

inline Stage RetryStage(const Stage & original,const RetrySettings & retry)
{
  retry.Validate();Stage stage=original;stage.retries.clear();
  const bool nonlinear=stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF;
  if(stage.method!="image")throw std::invalid_argument("recovery alternatives currently require image stages");
  if(retry.sampling){for(auto * t:{&stage.metric.mi,&stage.metric.nmi,&stage.metric.mse,&stage.metric.ngf,&stage.metric.nc,&stage.metric.gd})if(t->weight||t->derivative){if(retry.sampling<t->sampling)throw std::invalid_argument("recovery sampling must not reduce active sampling");t->sampling=retry.sampling;}
    if(stage.metric.label.kappa||stage.metric.label.kappaDerivative){if(stage.metric.label.sampling>1||retry.sampling<stage.metric.label.sampling)throw std::invalid_argument("recovery cannot reduce/convert absolute label sampling");stage.metric.label.sampling=retry.sampling;}
    for(auto & term:stage.metric.physical)if(term.Enabled()&&term.kind!="landmark"){if(retry.sampling<term.sampling)throw std::invalid_argument("recovery cannot reduce physical sampling");term.sampling=retry.sampling;}}
  if(retry.gridSpacingMM){if(!nonlinear)throw std::invalid_argument("retry grid requires nonlinear stage");stage.bspline.gridSpacingMM=retry.gridSpacingMM;stage.bsplineInit=BSplineInit::Approximate;}
  if(retry.bending>=0||retry.rigidity>=0){if(!nonlinear)throw std::invalid_argument("retry priors require nonlinear stage");if(retry.bending>=0)stage.regularization.bending=retry.bending;if(retry.rigidity>=0)stage.regularization.rigidity=retry.rigidity;}
  stage.linear.maximumStep*=retry.stepScale;stage.linear.defaultStepLength*=retry.stepScale;stage.linear.learningRate*=retry.stepScale;
  stage.bspline.maximumStep*=retry.stepScale;stage.bspline.defaultStepLength*=retry.stepScale;
  if(!retry.optimizer.empty()){
    bool found=false;
    if(nonlinear){for(auto v:{NonrigidOptimizer::LBFGSB,NonrigidOptimizer::LBFGS,NonrigidOptimizer::RSGD})if(retry.optimizer==(v==NonrigidOptimizer::LBFGSB?"lbfgsb":v==NonrigidOptimizer::LBFGS?"lbfgs":"rsgd")){stage.bspline.type=v;found=true;}}
    else for(auto v:{LinearOptimizer::RSGD,LinearOptimizer::LBFGS,LinearOptimizer::ConjugateGradient})if(retry.optimizer==LinearOptimizerName(v)){stage.linear.type=v;found=true;}
    if(found&&!nonlinear&&stage.linear.type!=LinearOptimizer::RSGD)stage.linear.scales=ParameterScales::PhysicalShift;
    if(!found)throw std::invalid_argument("retry optimizer must be an existing supported rsgd/lbfgs/conjugate_gradient linear or lbfgsb/lbfgs/rsgd nonrigid adapter");
  }
  if(retry.stepScale!=1&&((nonlinear&&stage.bspline.type==NonrigidOptimizer::LBFGSB)||(!nonlinear&&stage.linear.type!=LinearOptimizer::RSGD&&stage.linear.type!=LinearOptimizer::LBFGS&&stage.linear.type!=LinearOptimizer::GradientDescent&&stage.linear.type!=LinearOptimizer::VersorRigid)))
    throw std::invalid_argument("retry step_scale requires an optimizer exposing that physical step/learning-rate control; LBFGSB bounds are not a step length");
  return stage;
}

inline void ValidateOptimizerCompatibility(const Stage & stage,bool joint=false)
{
 if(stage.retries.size()>4)throw std::invalid_argument("at most four declared recovery alternatives per stage");
 if(stage.qualityOverride)stage.qualityOverride->Validate();
 for(const auto & retry:stage.retries)ValidateOptimizerCompatibility(RetryStage(stage,retry),joint);
 if(stage.method!="image"&&stage.method!="roi_surface")throw std::invalid_argument("stage.method must be image or roi_surface");
 if(stage.method=="roi_surface"){
   if(stage.resolution.Simultaneous())throw std::invalid_argument("roi_surface does not use image resolution scales");
   stage.roiSurface.Validate();
   if((stage.kind!=TransformKind::BSpline&&stage.kind!=TransformKind::Rigid&&stage.kind!=TransformKind::Similarity)||joint)throw std::invalid_argument("roi_surface requires an independent rigid, similarity or B-spline stage");
   if(stage.regularization.Enabled()||stage.convergence.enabled||!stage.metric.backends.empty()||stage.metric.cuda)
     throw std::invalid_argument("roi_surface uses CPU surface ICP and coefficient fitting; image regularization, convergence and CUDA placement do not apply");
   return;
 }
 if(stage.linearHandoff!="replace"&&stage.linearHandoff!="compose")throw std::invalid_argument("linear_handoff must be replace or compose");
 if(stage.linearHandoff=="compose"&&(stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF))throw std::invalid_argument("linear_handoff compose is only for linear/scale stages; use initializer for nonlinear stages");
 if(stage.linearHandoff=="compose"&&stage.linear.scales!=ParameterScales::PhysicalShift)throw std::invalid_argument("linear_handoff compose requires physical_shift scales");
 if(stage.kind==TransformKind::Scale&&stage.linearHandoff!="compose")throw std::invalid_argument("scale stages require linear_handoff compose");
 if(stage.linear.type==LinearOptimizer::VersorRigid&&stage.kind!=TransformKind::Rigid)throw std::invalid_argument("versor_rigid optimizer requires rigid transform");
 ValidateCapabilitySelection(ToString(stage.kind),stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF?NonrigidOptimizerName(stage.bspline.type):LinearOptimizerName(stage.linear.type),joint);
 for(const auto & placement:stage.metric.backends)if(placement.second=="cuda"&&placement.first!="label"&&placement.first!="regularization"){
   if(stage.kind!=TransformKind::BSpline)throw std::invalid_argument("explicit CUDA image components require a cubic B-spline stage");
   if(placement.first=="mi"&&stage.metric.mattesV4)throw std::invalid_argument("explicit CUDA MI does not support mi_implementation v4");
 }
 if(auto placement=stage.metric.backends.find("regularization");placement!=stage.metric.backends.end()&&placement->second=="cuda"&&(joint||stage.kind!=TransformKind::BSpline))throw std::invalid_argument("explicit CUDA regularization requires independent B-spline");
 stage.resolution.Validate();
 if(stage.resolution.Simultaneous()&&(joint||stage.kind==TransformKind::SVF||stage.metric.GetDerivativeComposition()!=DerivativeComposition::WeightedSum||stage.metric.balancing.enabled))throw std::invalid_argument("simultaneous scales support independent linear/B-spline weighted_sum; joint/SVF/normalized/balancing unsupported");
 stage.convergence.Validate();stage.metric.ValidateExecution();const bool nonlinear=stage.kind==TransformKind::BSpline||stage.kind==TransformKind::SVF;
 if(!nonlinear)stage.linear.Validate(stage.kind);
 const bool rsgd=nonlinear?stage.bspline.type==NonrigidOptimizer::RSGD:stage.linear.type==LinearOptimizer::RSGD;
 const bool itkApproximate=std::any_of(stage.metric.physical.begin(),stage.metric.physical.end(),[](const auto & metric){return (metric.kind=="ants_nc"||metric.kind=="joint_histogram_mi")&&metric.Enabled();});
 if(itkApproximate&&(!rsgd||stage.kind==TransformKind::SVF))throw std::invalid_argument("ITK ANTS neighborhood correlation and joint-histogram MI use approximate neighborhood/PDF derivatives; use independent non-SVF rsgd (line-search and SVF are unsupported)");
 if(stage.metric.GetDerivativeComposition()==DerivativeComposition::NormalizedDirection&&(!rsgd||joint))throw std::invalid_argument("normalized_direction requires independent rsgd; it is not a scalar-objective derivative");
 if(stage.convergence.earlyStop&&(joint||stage.kind==TransformKind::SVF||(!rsgd&&(!nonlinear||stage.bspline.type!=NonrigidOptimizer::LBFGSB))))throw std::invalid_argument("convergence early_stop requires independent native lbfgsb B-spline or rsgd linear/B-spline; SVF and joint stopping remain unsupported");
 if(nonlinear&&stage.bspline.type!=NonrigidOptimizer::LBFGSB&&stage.bspline.bound)throw std::invalid_argument("nonrigid bounds require lbfgsb");
}

inline void ValidateChannelOptimizerCompatibility(const Stage & stage,const std::vector<ImageChannel> & channels,bool joint=false)
{
 if(stage.resolution.Simultaneous()&&!channels.empty())throw std::invalid_argument("simultaneous scales cannot currently combine with explicit image channels");
 if(stage.method=="roi_surface")return; // image channels are used only by image stages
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
  HistoryJson roiSurface=HistoryJson::object();
  cuda::Statistics cudaStatistics,regularizationCudaStatistics;
  std::map<std::string,std::array<double,3>> metricDiagnostics;
  CompositionReport composition;
  bool diagnosticsAtReturnedParameters=false;
  bool objectiveAtReturnedParameters=false;
  bool iterationCountAvailable=true;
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
  void SetManagedStagePolicy(bool value){m_ManagedStagePolicy=value;}
  void SetDebugObserver(DebugObserver observer) { m_DebugObserver=std::move(observer); }
  DebugObserver GetDebugObserver() const {return m_DebugObserver;}
  void SetProgressObserver(ProgressObserver observer){m_ProgressObserver=std::move(observer);}
  ProgressObserver GetProgressObserver() const {return m_ProgressObserver;}
  void SetStages(const std::vector<Stage> & stages){m_Stages=stages;}
  void AddStage(const Stage & stage) { m_Stages.push_back(stage); }
  const std::vector<Stage> & GetStages() const { return m_Stages; }

  Result Run() const
  {
    if (!m_Fixed || !m_Moving)
      throw std::invalid_argument("Registration: fixed and moving images are required");
    if (m_Stages.empty())
      throw std::invalid_argument("Registration: no stages");

    for(const auto & stage:m_Stages)if(!m_ManagedStagePolicy&&(stage.qualityOverride||!stage.retries.empty()||(stage.convergence.earlyStop&&stage.convergence.action=="retry")))throw std::invalid_argument("quality/recovery/retry actions require PairRegistration");
    for(const auto & stage:m_Stages)if(stage.kind==TransformKind::SVF)throw std::invalid_argument("SVF stages require PairRegistration");
    Result result;
    m_FixedLevels.clear();
    m_FixedLevelLabels.clear();
    if (m_Initial && !m_FixedLandmarks.empty())
      throw std::invalid_argument("Registration: give an initial transform or landmarks, not both");
    if (m_Initial)
      Decompose(m_Initial, result);
    if(!m_FixedLandmarks.empty()&&m_Stages.front().kind==TransformKind::Scale)
      throw std::invalid_argument("scale-only initialization cannot fit general landmarks; start with rigid/similarity/affine");
    if (!m_FixedLandmarks.empty() && m_Stages.front().kind != TransformKind::BSpline)
      result.linear = LandmarkLinearTransform(m_Stages.front().kind, m_FixedLandmarks, m_MovingLandmarks);
    for (const Stage & stage : m_Stages)
    {
      if(stage.method!="image")ValidateOptimizerCompatibility(stage);
      if(stage.method=="roi_surface"&&!m_FixedLandmarks.empty())throw std::invalid_argument("roi_surface does not support initial landmark files; supply a map instead");
      if (stage.levels.empty())
        throw std::invalid_argument("Registration: stage '" + stage.name + "' has no levels");
      stage.regularization.Validate();
      if (stage.regularization.Enabled() && stage.metric.derivativeMode != 0)
        throw std::invalid_argument("regularization requires derivative_mode=0 (additive objective)");
      if (stage.regularization.Enabled() && stage.kind != TransformKind::BSpline)
        throw std::invalid_argument("regularization is only supported for B-spline stages");
      if(m_DebugObserver)m_DebugObserver(Upstream(result,true),stage.name,0,0,NAN,"stage_start",HistoryStageMetadata(stage));
      EmitProgress(m_ProgressObserver,stage.name.empty()?ToString(stage.kind):stage.name,"stage_start");
      if (stage.method == "roi_surface")
        RunROISurfaceStage(stage,result);
      else if (stage.kind == TransformKind::BSpline)
        RunBSplineStage(stage, result);
      else
        RunLinearStage(stage, result);
      if(m_DebugObserver)m_DebugObserver(Upstream(result,true),stage.name,0,0,NAN,"stage_end",HistoryStageMetadata(stage));
      EmitProgress(m_ProgressObserver,stage.name.empty()?ToString(stage.kind):stage.name,"stage_end");
      if(!result.reports.empty()&&result.reports.back().convergence.value("early_stop_requested",false)&&result.reports.back().convergence.value("action",std::string())=="terminate")break;
    }

    result.transform = Upstream(result, true);
    m_FixedLevels.clear();
    m_FixedLevelLabels.clear();
    return result;
  }

private:
  static bool EndStageAfterPolicy(const Result & result){if(result.reports.empty())return false;const auto & c=result.reports.back().convergence;return c.value("early_stop_requested",false)&&c.value("action",std::string("advance_level"))!="advance_level";}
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
    if(stage.metric.RequiresLabels()&&(!m_FixedLabels||!movingLabels))throw std::invalid_argument("active anatomical metric/sampler requires paired fixed and moving labels");
    const Level baseLevel=stage.levels[levelIndex];
    const Level level=stage.resolution.At(baseLevel);
    const auto progressStage=stage.name.empty()?ToString(stage.kind):stage.name;
    EmitProgress(m_ProgressObserver,progressStage,"level_start",levelIndex);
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
    ConfigureMetric(metric.GetPointer(), ScaledMetricSettings(stage.metric,stage.resolution.PrimaryWeight()), nPixels, ngfSpacing);
    typename LabelImageType::ConstPointer fixedLabels, movingLabelsLevel;
    if (m_FixedLabels && movingLabels)
    {
      fixedLabels = FixedLevelLabels(level);
      movingLabelsLevel = MakeLevelLabels<LabelImageType>(movingLabels, level);
      ConfigureLabelMetric(metric.GetPointer(), ScaledMetricSettings(stage.metric,stage.resolution.PrimaryWeight()).label, nPixels, fixedLabels.GetPointer(),
                           movingLabelsLevel.GetPointer());
    }

    if(!stage.metric.physical.empty()&&stage.kind==TransformKind::BSpline)metric->SetLandmarkUpstream(Upstream(result,true));
    if(stage.kind==TransformKind::BSpline&&std::any_of(stage.metric.physical.begin(),stage.metric.physical.end(),[](const auto & s){return s.Enabled()&&s.kind!="landmark";})){auto total=Upstream(result,true);if(total->GetNumberOfTransforms())metric->SetPhysicalMovingImage(MakeLevelImage<TImage>(m_Moving,level),total);}
    metric->regularizer.SetCudaExecution(CudaRegularizationRequested(stage.metric),CudaFallbackPermitted(stage.metric,"regularization"),stage.metric.cudaOptions);
    metric->regularizer.SetThreads(stage.metric.threads);
    if (stage.regularization.Enabled())
      metric->regularizer.Initialize(dynamic_cast<BSplineTransform *>(transform), m_Fixed,
                                    stage.regularization, m_RegularizationWeights, m_RegularizationLabels);

    ConfigureImageChannels(metric.GetPointer(),m_Channels,level,transform,stage.kind==TransformKind::BSpline?Upstream(result,true).GetPointer():nullptr);
    ConfigureScaleChannels(metric.GetPointer(),stage.resolution,baseLevel,m_Fixed.GetPointer(),m_Moving.GetPointer(),m_FixedLabels.GetPointer(),m_MovingLabels.GetPointer(),stage.metric,transform,stage.kind==TransformKind::BSpline?Upstream(result,true).GetPointer():nullptr,moving,movingLabels);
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
    metric->cacheAcceptedGradient=stage.convergence.enabled;
    ROIQualityCache roiCache;
    std::map<short,TissueQualityCriteria> observedTissues;for(short id:stage.convergence.roiLabels)observedTissues[id]={};
    if(stage.convergence.earlyStop&&std::find(stage.convergence.rules.begin(),stage.convergence.rules.end(),"roi")!=stage.convergence.rules.end()&&(!m_FixedLabels||!m_MovingLabels))throw std::invalid_argument("ROI stopping requires paired label images");
    double roiSeconds=0;unsigned roiObservations=0;
    TransformType::Pointer historyScratch;if(m_DebugObserver)historyScratch=transform->Clone();
    const auto snapshot=[&](const auto & parameters,double value,unsigned iteration,const std::string & event){
      if(!m_DebugObserver)return;
      auto part=historyScratch;part->SetParametersByValue(parameters);TransformType::Pointer total=part;
      if(stage.kind==TransformKind::BSpline){auto upstream=Upstream(result,true);if(upstream->GetNumberOfTransforms())total=Compose(upstream,part);}
      auto metadata=HistoryStageMetadata(stage);metadata["resolution"]=ResolutionJson(stage.resolution);metadata["backend"]=event=="level"?"not initialized":metric->GetExecutionDescription();metadata["iteration_observation"]=event=="iteration"?"accepted native iteration":"boundary; not an accepted iteration";HistoryMetricMetadata(metric.GetPointer(),parameters,metadata);if(stage.convergence.enabled&&!monitor.Last().empty())metadata["convergence"]=monitor.Last();m_DebugObserver(total,stage.name,levelIndex,iteration,value,event,metadata);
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
      HistoryJson roi=HistoryJson::object();
      if(stage.convergence.enabled&&stage.convergence.roiEvery&&i%stage.convergence.roiEvery==0&&m_FixedLabels&&m_MovingLabels){
        CheckExecutionBudget();const auto begin=std::chrono::steady_clock::now();
        auto part=transform->Clone();part->SetParameters(p);TransformType::Pointer total=part;
        if(stage.kind==TransformKind::BSpline){auto upstream=Upstream(result,true);if(upstream->GetNumberOfTransforms())total=Compose(upstream,part);}
        for(const auto & item:EvaluateROIs(total,fixed,m_FixedLabels,m_MovingLabels,observedTissues,&roiCache))roi[std::to_string(item.first)]={{"defined",item.second.defined},{"dice",item.second.dice},{"assd_mm",item.second.assdMM},{"hd95_mm",item.second.hd95MM}};
        roiSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();++roiObservations;CheckExecutionBudget();
      }
      if(stage.convergence.enabled&&monitor.Observe(mapped(p),v,i,diagnostics,metric->CachedScaledGradient(p,optimizer->GetScales()),NAN,roi)){
        if constexpr(std::is_same_v<TOptimizer,itk::LBFGSBOptimizer>){optimizer->SetMaximumNumberOfIterations(0);stoppedByMotion=true;}
        else if constexpr(std::is_same_v<TOptimizer,itk::RegularStepGradientDescentOptimizer>){optimizer->StopOptimization();stoppedByMotion=true;}
      }
      snapshot(p,v,i,"iteration");
    };debugTag=optimizer->AddObserver(itk::IterationEvent(),observer);}
    const auto cleanup=[&](){if(observer)optimizer->RemoveObserver(debugTag);if constexpr(std::is_same_v<TOptimizer,itk::LBFGSBOptimizer>)optimizer->SetMaximumNumberOfIterations(savedMaximum);};
    const auto start = std::chrono::steady_clock::now();
    ScopedProgressObserver<TOptimizer> progress(optimizer,m_ProgressObserver,progressStage,levelIndex);
    EmitProgress(m_ProgressObserver,progressStage,"optimizing",levelIndex);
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
    if constexpr(std::is_same_v<TOptimizer,SeededSPSAOptimizer>||std::is_same_v<TOptimizer,ReportedAmoebaOptimizer>)report.value=NAN; // ITK GetValue would add an objective call.
    else report.value = optimizer->GetValue();
    if constexpr(std::is_same_v<TOptimizer,ReportedAmoebaOptimizer>)report.iterationCountAvailable=false;
    if constexpr(std::is_base_of_v<itk::SingleValuedNonLinearVnlOptimizer,TOptimizer>)report.objectiveAtReturnedParameters=optimizer->GetCachedCurrentPosition()==last&&optimizer->GetCachedValue()==report.value;
    report.stopCondition = optimizer->GetStopConditionDescription();
    if(stoppedByMotion)report.stopCondition+="; optional physical-motion early stop / stability policy: "+stage.convergence.action+" (not anatomical acceptance or objective convergence)";
    if(stage.convergence.enabled){constexpr bool supported=std::is_same_v<TOptimizer,itk::LBFGSBOptimizer>||std::is_same_v<TOptimizer,itk::RegularStepGradientDescentOptimizer>;report.convergence=monitor.Report(supported?"accepted iterations":"level boundaries only; native accepted iterations unavailable");report.convergence["roi_observations"]=roiObservations;report.convergence["roi_seconds"]=roiSeconds;}
    report.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    report.execution=metric->GetExecutionDescription();report.sampling=metric->GetFixedSamplingDescription();
    if(stage.regularization.Enabled()) report.execution+="; "+metric->regularizer.ExecutionDescription();
    report.cudaStatistics=metric->GetCudaStatistics();
    report.regularizationCudaStatistics=metric->regularizer.CudaStatistics();
    report.metricDiagnostics=metric->GetMetricDiagnosticTerms();report.composition=metric->GetCompositionReport();
    report.diagnosticsAtReturnedParameters=metric->GetMetricDiagnosticParameters()==last;
    report.regularizerCachedBytes=metric->regularizer.CachedBytes();
    result.reports.push_back(report);
    EmitProgress(m_ProgressObserver,progressStage,"level_end",levelIndex,report.iterationCountAvailable?report.iterations:UnknownProgressIndex,report.value,"native_report");
    if(m_DebugObserver)snapshot(last,report.objectiveAtReturnedParameters?report.value:NAN,report.iterations,"level_end");
  }

  void RunLinearStage(const Stage & stage, Result & result) const
  {
    if (!result.bsplines.empty() || result.deformation)
      throw std::invalid_argument("Registration: linear stage '" + stage.name +
                                  "' after a B-spline stage or deformable initial transform");
    const bool scaleOnly=stage.kind==TransformKind::Scale,compose=stage.linearHandoff=="compose";
    LinearTransform::Pointer linear;
    itk::ScaleLogarithmicTransform<double,3>::Pointer scale;
    TransformType::Pointer transform;
    typename CompositeTransformType::Pointer chain;
    PointType center;
    if(scaleOnly){
      scale=itk::ScaleLogarithmicTransform<double,3>::New();scale->SetIdentity();
      auto reference=MakeLinearTransform(TransformKind::Similarity);
      InitializeLinearTransform(reference.GetPointer(),stage.initializer,m_Fixed.GetPointer(),m_Fixed.GetPointer());center=reference->GetCenter();
    }else{
      linear=MakeLinearTransform(stage.kind);
      if(result.linear&&!compose)CopyLinearTransform(result.linear,linear);
      else InitializeLinearTransform(linear.GetPointer(),result.linear?Initializer::Geometry:stage.initializer,
        m_Fixed.GetPointer(),result.linear?m_Fixed.GetPointer():m_Moving.GetPointer());
    }
    if(compose){
      chain=CompositeTransformType::New();if(result.linear)chain->AddTransform(result.linear->Clone());
      if(scaleOnly){
        auto plus=itk::AffineTransform<double,3>::New(),minus=itk::AffineTransform<double,3>::New();
        itk::Vector<double,3> offset;for(unsigned a=0;a<3;++a)offset[a]=center[a];plus->Translate(offset);minus->Translate(-offset);
        chain->AddTransform(plus);chain->AddTransform(scale);chain->AddTransform(minus);
        chain->SetAllTransformsToOptimizeOff();chain->SetNthTransformToOptimizeOn(chain->GetNumberOfTransforms()-2);
      }else{chain->AddTransform(linear);chain->SetAllTransformsToOptimizeOff();chain->SetNthTransformToOptimizeOn(chain->GetNumberOfTransforms()-1);}
      transform=chain;
    }else transform=linear;

    const LinearOptimizerSettings & s = stage.linear;
    const bool lbfgs = s.type == LinearOptimizer::LBFGS;
    const bool gradientStep=s.type==LinearOptimizer::RSGD||s.type==LinearOptimizer::GradientDescent||s.type==LinearOptimizer::VersorRigid;
    const bool lineSearch=!gradientStep;
    if (lineSearch && s.scales == ParameterScales::Legacy)
      throw std::invalid_argument("Registration: lbfgs needs physical_shift scales");
    const auto scales = s.scales == ParameterScales::PhysicalShift||compose
                          ? PhysicalShiftScales(transform.GetPointer(), m_Fixed.GetPointer(), lineSearch ? 1 : 2)
                          : LinearScales(linear, s.translationScale);
    const auto runLevels = [&](auto * optimizer) {
      for (unsigned int l = 0; l < stage.levels.size(); ++l){
        RunLevel(stage, l, transform.GetPointer(), optimizer, m_Moving.GetPointer(), m_MovingLabels.GetPointer(),result);
        if(EndStageAfterPolicy(result))break;
      }
    };
    if(s.type==LinearOptimizer::GradientDescent){auto o=itk::GradientDescentOptimizer::New();o->MinimizeOn();o->SetScales(scales);o->SetLearningRate(s.learningRate);o->SetNumberOfIterations(s.iterations);runLevels(o.GetPointer());}
    else if(s.type==LinearOptimizer::Amoeba){auto o=ReportedAmoebaOptimizer::New();o->MinimizeOn();o->SetScales(scales);o->SetMaximumNumberOfIterations(s.iterations);o->SetParametersConvergenceTolerance(s.parameterTolerance);o->SetFunctionConvergenceTolerance(s.valueTolerance);itk::Array<double> delta(transform->GetNumberOfParameters());for(unsigned i=0;i<delta.Size();++i)delta[i]=s.simplexDelta;o->SetInitialSimplexDelta(delta,false);o->SetOptimizeWithRestarts(false);runLevels(o.GetPointer());}
    else if(s.type==LinearOptimizer::Powell||s.type==LinearOptimizer::FRPR){const auto configure=[&](auto * o){o->SetMaximize(false);o->SetScales(scales);o->SetMaximumIteration(s.iterations);o->SetMaximumLineIteration(s.lineIterations);o->SetStepLength(s.defaultStepLength);o->SetStepTolerance(s.parameterTolerance);o->SetValueTolerance(s.valueTolerance);runLevels(o);};if(s.type==LinearOptimizer::FRPR){auto o=itk::FRPROptimizer::New();if(s.frprMethod=="fletcher_reeves")o->SetToFletchReeves();else o->SetToPolakRibiere();configure(o.GetPointer());}else{auto o=itk::PowellOptimizer::New();configure(o.GetPointer());}}
    else if(s.type==LinearOptimizer::Evolutionary){auto o=itk::OnePlusOneEvolutionaryOptimizer::New();auto rng=itk::Statistics::NormalVariateGenerator::New();rng->Initialize(stage.metric.seed);o->SetNormalVariateGenerator(rng);o->MinimizeOn();o->SetScales(scales);o->Initialize(s.initialRadius,s.growthFactor,s.shrinkFactor);o->SetEpsilon(s.evolutionEpsilon);o->SetMaximumIteration(s.iterations);runLevels(o.GetPointer());}
    else if(s.type==LinearOptimizer::SPSA){auto o=SeededSPSAOptimizer::New();o->Seed(stage.metric.seed);o->MinimizeOn();o->SetScales(scales);o->SetSa(s.spsaA);o->SetSc(s.spsaC);o->SetA(s.spsaStability);o->SetAlpha(s.spsaAlpha);o->SetGamma(s.spsaGamma);o->SetTolerance(s.spsaTolerance);o->SetNumberOfPerturbations(s.spsaPerturbations);o->SetMinimumNumberOfIterations(s.spsaMinimumIterations);o->SetMaximumNumberOfIterations(s.iterations);runLevels(o.GetPointer());}
    else if(s.type==LinearOptimizer::Exhaustive){auto o=MinimumExhaustiveOptimizer::New();o->SetScales(scales);o->SetStepLength(s.gridStep);const auto effective=s.gridSteps.empty()?LinearOptimizerSettings::DefaultGridSteps(stage.kind):s.gridSteps;itk::ExhaustiveOptimizer::StepsType steps(transform->GetNumberOfParameters());for(unsigned i=0;i<steps.Size();++i)steps[i]=effective[i];o->SetNumberOfSteps(steps);runLevels(o.GetPointer());}
    else if(s.type==LinearOptimizer::VersorRigid){auto o=itk::VersorRigid3DTransformOptimizer::New();o->MinimizeOn();o->SetScales(scales);o->SetNumberOfIterations(s.iterations);o->SetMinimumStepLength(s.minimumStep);o->SetMaximumStepLength(s.maximumStep);o->SetRelaxationFactor(s.relaxation);o->SetGradientMagnitudeTolerance(s.gradientTolerance);runLevels(o.GetPointer());}
    else if(s.type==LinearOptimizer::ConjugateGradient){auto optimizer=ConfiguredConjugateGradient::New();optimizer->SetScales(scales);optimizer->evaluations=s.iterations;optimizer->gradientTolerance=s.gradientTolerance;runLevels(optimizer.GetPointer());}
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
    if(compose){
      LinearTransform::Pointer correction=linear;
      if(scaleOnly){auto affine=itk::AffineTransform<double,3>::New();affine->SetCenter(center);auto matrix=affine->GetMatrix();matrix.Fill(0);for(unsigned a=0;a<3;++a)matrix[a][a]=scale->GetScale()[a];affine->SetMatrix(matrix);correction=affine;}
      auto total=itk::AffineTransform<double,3>::New();
      if(result.linear){total->SetMatrix(result.linear->GetMatrix()*correction->GetMatrix());total->SetOffset(result.linear->GetMatrix()*correction->GetOffset()+result.linear->GetOffset());}
      else{total->SetMatrix(correction->GetMatrix());total->SetOffset(correction->GetOffset());}
      result.linear=total;
    }else result.linear=linear;
  }

  void RunROISurfaceStage(const Stage & stage,Result & result) const
  {
    const auto start=std::chrono::steady_clock::now();const auto & b=stage.bspline;
    if(!std::isfinite(b.gridSpacingMM)||b.gridSpacingMM<=0||!std::isfinite(b.marginMM)||b.marginMM<0||b.borderKnots>8)
      throw std::invalid_argument("roi_surface: invalid grid spacing/margin/border");
    double coefficients=1;
    for(unsigned a=0;a<3;++a)coefficients*=std::ceil((m_Fixed->GetSpacing()[a]*(m_Fixed->GetLargestPossibleRegion().GetSize()[a]-1)+2*b.marginMM)/b.gridSpacingMM)+2*b.borderKnots+8;
    if(!std::isfinite(coefficients)||coefficients>100000)throw std::invalid_argument("roi_surface: grid exceeds conservative 100000-control-point limit; use a coarser grid");
    BSplineTransform::Pointer spline;if(stage.kind==TransformKind::BSpline)spline=MakeBSplineTransform(m_Fixed.GetPointer(),b.gridSpacingMM,b.borderKnots,b.marginMM,b.geometry);
    else if(!result.bsplines.empty()||result.deformation)throw std::invalid_argument("global anatomical linear stage cannot follow deformation");
    const auto surface=RegisterROISurfaces(m_Fixed,m_Moving,m_FixedLabels,m_MovingLabels,Upstream(result,true),spline,stage.roiSurface,stage.kind==TransformKind::Similarity?TransformKind::Similarity:TransformKind::Rigid);
    LevelReport report;report.stage=stage.name;report.spacing=m_Fixed->GetSpacing();report.size=m_Fixed->GetLargestPossibleRegion().GetSize();
    report.iterations=surface.iterations;report.value=NAN;report.execution=stage.kind==TransformKind::BSpline?"CPU roi_surface (ITK contours/k-d trees/rigid landmark solver; native B-spline coefficient fit)":"CPU roi_surface (per-label ICP; label-balanced global landmark fit)";
    report.stopCondition=surface.skipped?"ROI surface skipped: "+surface.report.value("reason",std::string()):"ROI surface: bounded ICP and "+std::string(stage.kind==TransformKind::BSpline?"B-spline":"global landmark")+" fit completed; inspect QC acceptance";
    report.roiSurface=surface.report;report.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    if(!surface.skipped&&stage.kind!=TransformKind::BSpline){result.linear=surface.global;}
    else if(!surface.skipped){
      report.meshSize=spline->GetTransformDomainMeshSize();report.coefficientSize=spline->GetCoefficientImages()[0]->GetLargestPossibleRegion().GetSize();
      for(unsigned a=0;a<3;++a)report.knotSpacingMM[a]=spline->GetTransformDomainPhysicalDimensions()[a]/report.meshSize[a];
      result.linear=nullptr;result.deformation=nullptr;result.bsplines.clear();result.bsplines.push_back(surface.transform);
      result.fits.emplace_back(stage.name,surface.fit);
    }
    result.reports.push_back(report);
    if(m_DebugObserver)m_DebugObserver(Upstream(result,true),stage.name,0,surface.iterations,NAN,"roi_surface",surface.report);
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

    // Pre-warp the moving data with the remaining upstream transforms.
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
    driver.Visit([&](auto * optimizer){for(unsigned l=0;l<stage.levels.size();++l){RunLevel(stage,l,transform.GetPointer(),optimizer,moving.GetPointer(),movingLabels.GetPointer(),result);if(EndStageAfterPolicy(result))break;}});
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
  ProgressObserver m_ProgressObserver;
  bool m_ManagedStagePolicy=false;
  std::vector<ImageChannel> m_Channels;
  mutable std::map<LevelKey, typename ImageType::ConstPointer> m_FixedLevels;
  mutable std::map<LevelKey, typename LabelImageType::ConstPointer> m_FixedLevelLabels;
};

} // namespace mplus
