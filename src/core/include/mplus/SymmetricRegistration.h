#pragma once
#include "mplus/Registration.h"
#include "mplus/Consistency.h"
#include "mplus/TransformOps.h"
#include "itkSingleValuedCostFunction.h"
namespace mplus
{
template<class TImage>
class SymmetricCost : public itk::SingleValuedCostFunction
{
public:
  using Self=SymmetricCost;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
  using Metric=RegularizedMetric<TImage>;
  typename Metric::Pointer forwardMetric,backwardMetric;
  BSplineTransform::Pointer forward,backward;
  std::vector<ConsistencyPoint> fixedPoints,movingPoints;
  double weight=0,movingWeight=-1;
  mutable unsigned long evaluations=0;
  unsigned int GetNumberOfParameters() const override { return forward->GetNumberOfParameters()+backward->GetNumberOfParameters(); }
  MeasureType GetValue(const ParametersType & p) const override { return Evaluate(p,nullptr); }
  void GetDerivative(const ParametersType & p,DerivativeType & g) const override { Evaluate(p,&g); }
  void GetValueAndDerivative(const ParametersType & p,MeasureType & value,DerivativeType & g) const override { value=Evaluate(p,&g); }
  ConsistencyReport Consistency() const { return InverseConsistency(SplineDifferential{forward},SplineDifferential{backward},fixedPoints,movingPoints,weight,nullptr,nullptr,movingWeight); }
private:
  double Evaluate(const ParametersType & p,DerivativeType * gradient) const
  {
    ++evaluations;const auto nf=forward->GetNumberOfParameters(),nb=backward->GetNumberOfParameters();
    ParametersType pf(nf),pb(nb);for(unsigned int i=0;i<nf;++i)pf[i]=p[i];for(unsigned int i=0;i<nb;++i)pb[i]=p[nf+i];
    forward->SetParameters(pf);backward->SetParameters(pb);
    if(!gradient)return .5*(forwardMetric->GetValue(pf)+backwardMetric->GetValue(pb))+Consistency().energy;
    DerivativeType gf,gb;double vf,vb;
    forwardMetric->GetValueAndDerivative(pf,vf,gf);backwardMetric->GetValueAndDerivative(pb,vb,gb);
    for(unsigned int i=0;i<nf;++i)gf[i]*=.5;for(unsigned int i=0;i<nb;++i)gb[i]*=.5;
    const auto consistency=InverseConsistency(SplineDifferential{forward},SplineDifferential{backward},fixedPoints,movingPoints,weight,&gf,&gb,movingWeight);
    gradient->SetSize(nf+nb);for(unsigned int i=0;i<nf;++i)(*gradient)[i]=gf[i];for(unsigned int i=0;i<nb;++i)(*gradient)[nf+i]=gb[i];
    return .5*(vf+vb)+consistency.energy;
  }
};

template<class TImage>
struct SymmetricResult
{
  typename Registration<TImage>::Result forward,backward;
  std::vector<ConsistencyReport> consistency;
};

template<class TImage>
SymmetricResult<TImage> RegisterSymmetric(const TImage * fixed,const TImage * moving,const Stage & sf,const Stage & sb,
  const itk::Image<short,3> * fixedLabels,const itk::Image<short,3> * movingLabels,
  const BSplineRegularizer::WeightImage * fw,const BSplineRegularizer::LabelImage * fl,
  const BSplineRegularizer::WeightImage * bw,const BSplineRegularizer::LabelImage * bl,
  double consistencyWeight,double sampleSpacing,const TransformType * initial=nullptr,
  const std::vector<PointType> & fp={},const std::vector<PointType> & mp={},DebugObserver forwardDebug={},DebugObserver backwardDebug={},const std::vector<ImageChannel> & forwardChannels={},const std::vector<ImageChannel> & backwardChannels={},double movingConsistencyWeight=-1,const TransformType * backwardInitial=nullptr,ProgressObserver progress={})
{
  ValidateOptimizerCompatibility(sf,true);ValidateOptimizerCompatibility(sb,true);
  ValidateChannelOptimizerCompatibility(sf,forwardChannels,true);ValidateChannelOptimizerCompatibility(sb,backwardChannels,true);
  if(!fixed || !moving || sf.kind!=TransformKind::BSpline || sb.kind!=TransformKind::BSpline || sf.levels.empty() || sf.bspline.type!=sb.bspline.type || sf.bspline.lineSearchAccuracy!=sb.bspline.lineSearchAccuracy || sf.bspline.defaultStepLength!=sb.bspline.defaultStepLength || sf.bspline.minimumStep!=sb.bspline.minimumStep || sf.bspline.maximumStep!=sb.bspline.maximumStep || sf.bspline.relaxation!=sb.bspline.relaxation || sf.levels.size()!=sb.levels.size())
    throw std::invalid_argument("symmetric registration requires one B-spline stage per direction with matching level counts");
  sf.regularization.Validate();sb.regularization.Validate();
  if(sf.metric.derivativeMode || sb.metric.derivativeMode)
    throw std::invalid_argument("symmetric registration requires derivative_mode=0");
  if(sf.bspline.iterations!=sb.bspline.iterations || sf.bspline.evaluations!=sb.bspline.evaluations ||
     sf.bspline.costFunctionConvergenceFactor!=sb.bspline.costFunctionConvergenceFactor ||
     sf.bspline.projectedGradientTolerance!=sb.bspline.projectedGradientTolerance || sf.bspline.corrections!=sb.bspline.corrections)
    throw std::invalid_argument("symmetric registration requires matching shared optimizer settings");
  progress=DirectionalProgress(std::move(progress),"joint");
  const auto progressStage=sf.name.empty()?std::string("bspline"):sf.name;
  EmitProgress(progress,progressStage,"stage_start");
  auto f=MakeBSplineTransform(fixed,sf.bspline.gridSpacingMM,sf.bspline.borderKnots,sf.bspline.marginMM,sf.bspline.geometry);
  auto b=MakeBSplineTransform(moving,sb.bspline.gridSpacingMM,sb.bspline.borderKnots,sb.bspline.marginMM,sb.bspline.geometry);
  SymmetricResult<TImage> result;
  if(initial)
  {
    if(sf.bsplineInit!=BSplineInit::Approximate && !(sf.bsplineInit==BSplineInit::Refine && dynamic_cast<const BSplineTransform *>(initial)))
      throw std::invalid_argument("symmetric initial transform requires initializer=approximate, or refine for a pure B-spline");
    const auto reverse=InvertTransform(initial,fixed,moving);
    if(!reverse.transform)throw std::invalid_argument("symmetric initial transform inversion: "+reverse.report.status);
    result.forward.fits.emplace_back(sf.name,FitBSplineToTransform(f,initial,fixed));
    result.backward.fits.emplace_back(sb.name,FitBSplineToTransform(b,backwardInitial?backwardInitial:reverse.transform.GetPointer(),moving));
  }
  else if(!fp.empty())
  { result.forward.fits.emplace_back(sf.name,FitBSplineToLandmarks(f,fp,mp));result.backward.fits.emplace_back(sb.name,FitBSplineToLandmarks(b,mp,fp)); }
  if(forwardDebug)forwardDebug(f,sf.name,0,0,NAN,"stage_start",HistoryStageMetadata(sf));if(backwardDebug)backwardDebug(b,sb.name,0,0,NAN,"stage_start",HistoryStageMetadata(sb));
  const auto fixedSamples=PhysicalSamples(fixed,sampleSpacing),movingSamples=PhysicalSamples(moving,sampleSpacing);
  using Metric=RegularizedMetric<TImage>;
  const auto metric=[&](const Stage & s,const TImage * ref,const TImage * src,const itk::Image<short,3> * refLabels,
    const itk::Image<short,3> * srcLabels,BSplineTransform * transform,const BSplineRegularizer::WeightImage * weights,
    const BSplineRegularizer::LabelImage * labels,unsigned int level)
  {
    auto m=Metric::New();auto fi=MakeLevelImage<TImage>(ref,s.levels[level]);auto mi=MakeLevelImage<TImage>(src,s.levels[level]);
    auto ngf=fi->GetSpacing();for(int a=0;a<3;++a) ngf[a]=s.levels[level].shrinkFactor>1 ? std::max(s.metric.ngfSpacing[a],ngf[a]):s.metric.ngfSpacing[a];
    ConfigureMetric(m.GetPointer(),s.metric,fi->GetLargestPossibleRegion().GetNumberOfPixels(),ngf);
    if(s.metric.RequiresLabels() && (!refLabels || !srcLabels))
      throw std::invalid_argument("symmetric label term requires both label maps");
    if(refLabels && srcLabels)
    {
      const auto a=MakeLevelLabels<itk::Image<short,3>>(refLabels,s.levels[level]);
      const auto b=MakeLevelLabels<itk::Image<short,3>>(srcLabels,s.levels[level]);
      ConfigureLabelMetric(m.GetPointer(),s.metric.label,fi->GetLargestPossibleRegion().GetNumberOfPixels(),a.GetPointer(),b.GetPointer());
    }
    m->regularizer.SetThreads(s.metric.threads);
    if(s.regularization.Enabled())m->regularizer.Initialize(transform,ref,s.regularization,weights,labels);
    m->SetFixedImage(fi);m->SetMovingImage(mi);m->SetFixedImageRegion(fi->GetBufferedRegion());m->SetTransform(transform);
    m->SetInterpolator(itk::LinearInterpolateImageFunction<TImage,double>::New());m->Initialize();return m;
  };
  for(unsigned int level=0;level<sf.levels.size();++level)
  {
    EmitProgress(progress,progressStage,"level_start",level);
    auto cost=SymmetricCost<TImage>::New();cost->forward=f;cost->backward=b;cost->weight=consistencyWeight;cost->movingWeight=movingConsistencyWeight;
    cost->fixedPoints=fixedSamples;cost->movingPoints=movingSamples;
    cost->forwardMetric=metric(sf,fixed,moving,fixedLabels,movingLabels,f,fw,fl,level);
    cost->backwardMetric=metric(sb,moving,fixed,movingLabels,fixedLabels,b,bw,bl,level);
    ConfigureImageChannels(cost->forwardMetric.GetPointer(),forwardChannels,sf.levels[level],f.GetPointer());ConfigureImageChannels(cost->backwardMetric.GetPointer(),backwardChannels,sb.levels[level],b.GetPointer());
    const unsigned int nf=f->GetNumberOfParameters(),nb=b->GetNumberOfParameters(),n=nf+nb;
    typename SymmetricCost<TImage>::ParametersType parameters(n);for(unsigned int i=0;i<nf;++i)parameters[i]=f->GetParameters()[i];for(unsigned int i=0;i<nb;++i)parameters[nf+i]=b->GetParameters()[i];
    auto optimizer=std::make_unique<NativeOptimizer>(sf.bspline,n);optimizer->SetCostFunction(cost);
    itk::LBFGSBOptimizer::BoundSelectionType select(n);itk::LBFGSBOptimizer::BoundValueType lower(n),upper(n);
    for(unsigned int i=0;i<n;++i)
    { const auto & settings=i<nf ? sf.bspline:sb.bspline;select[i]=settings.bound;lower[i]=settings.lowerBound;upper[i]=settings.upperBound; }
    optimizer->SetBounds(select,lower,upper);optimizer->SetInitialPosition(parameters);
    BSplineTransform::Pointer historyForward,historyBackward;if(forwardDebug)historyForward=f->Clone();if(backwardDebug)historyBackward=b->Clone();
    const auto snapshot=[&](const auto & p,double v,unsigned i,const std::string & event){
      if(forwardDebug){auto t=historyForward;typename BSplineTransform::ParametersType x(nf);for(unsigned k=0;k<nf;++k)x[k]=p[k];t->SetParametersByValue(x);auto metadata=HistoryStageMetadata(sf);metadata["backend"]=cost->forwardMetric->GetExecutionDescription();HistoryMetricMetadata(cost->forwardMetric.GetPointer(),x,metadata);forwardDebug(t,sf.name,level,i,v,event,metadata);}
      if(backwardDebug){auto t=historyBackward;typename BSplineTransform::ParametersType x(nb);for(unsigned k=0;k<nb;++k)x[k]=p[nf+k];t->SetParametersByValue(x);auto metadata=HistoryStageMetadata(sb);metadata["backend"]=cost->backwardMetric->GetExecutionDescription();HistoryMetricMetadata(cost->backwardMetric.GetPointer(),x,metadata);backwardDebug(t,sb.name,level,i,v,event,metadata);}
    };
    AcceptedDebugObserver::Pointer observer;if(forwardDebug||backwardDebug){observer=AcceptedDebugObserver::New();snapshot(parameters,NAN,0,"level");observer->callback=[&](const auto & p,double v,unsigned i){snapshot(p,v,i,"iteration");};optimizer->AddObserver(itk::IterationEvent(),observer);}
    ScopedProgressObserver<NativeOptimizer> live(optimizer.get(),progress,progressStage,level);
    EmitProgress(progress,progressStage,"optimizing",level);
    const auto start=std::chrono::steady_clock::now();optimizer->StartOptimization();
    const auto last=optimizer->GetCurrentPosition();double value;itk::Array<double> gradient;cost->GetValueAndDerivative(last,value,gradient);
    const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    result.consistency.push_back(cost->Consistency());
    if(forwardDebug||backwardDebug)snapshot(last,value,optimizer->GetCurrentIteration(),"level_end");
    const auto report=[&](const Stage & s,const TImage * image,const BSplineTransform * t,const auto & m)
    {
      LevelReport r;r.stage=s.name.empty()?ToString(s.kind):s.name;r.level=level;r.spacing=m->GetFixedImage()->GetSpacing();
      r.size=m->GetFixedImage()->GetLargestPossibleRegion().GetSize();
      r.iterations=optimizer->GetCurrentIteration();r.evaluations=cost->evaluations;r.value=value;r.objectiveAtReturnedParameters=true;r.seconds=seconds;
      r.stopCondition=optimizer->GetStopConditionDescription();if(s.convergence.enabled)r.convergence=ConvergenceMonitor(s.convergence).Report("joint objective: accepted-step monitoring unavailable; level boundaries only");r.meshSize=t->GetTransformDomainMeshSize();
      r.execution=m->GetExecutionDescription()+"; CPU inverse consistency and regularization";if(s.metric.diagnostics)r.execution+="; per-direction diagnostics before joint half-weight and consistency";
      r.cudaStatistics=m->GetCudaStatistics();r.metricDiagnostics=m->GetMetricDiagnosticTerms();r.sampling=m->GetFixedSamplingDescription();r.composition=m->GetCompositionReport();
      r.diagnosticsAtReturnedParameters=m->GetMetricDiagnosticParameters()==t->GetParameters();
      r.regularizerCachedBytes=m->regularizer.CachedBytes();
      r.coefficientSize=t->GetCoefficientImages()[0]->GetLargestPossibleRegion().GetSize();
      for(int a=0;a<3;++a)r.knotSpacingMM[a]=t->GetTransformDomainPhysicalDimensions()[a]/r.meshSize[a];
      r.regularizationValue=m->regularizer.Evaluate(t->GetParameters());r.regularizationSamples=m->regularizer.Samples();return r;
    };
    result.forward.reports.push_back(report(sf,fixed,f.GetPointer(),cost->forwardMetric));
    result.backward.reports.push_back(report(sb,moving,b.GetPointer(),cost->backwardMetric));
    EmitProgress(progress,progressStage,"level_end",level,optimizer->GetCurrentIteration(),value,"native_report");
  }
  result.forward.bsplines.push_back(f);result.backward.bsplines.push_back(b);
  result.forward.transform=itk::CompositeTransform<double,3>::New();result.forward.transform->AddTransform(f);
  result.backward.transform=itk::CompositeTransform<double,3>::New();result.backward.transform->AddTransform(b);
  EmitProgress(progress,progressStage,"stage_end");
  return result;
}
} // namespace mplus
