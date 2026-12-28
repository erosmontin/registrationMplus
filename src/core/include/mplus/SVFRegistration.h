#pragma once
#include "mplus/Registration.h"
#include "mplus/FlowRegularization.h"
#include "itkSingleValuedCostFunction.h"
#include "itkBSplineKernelFunction.h"
namespace mplus
{
// Cache only support origin and fractional coordinates (32 bytes/node on 64-bit).
// Rebuild separable weights in the same order as ITK, never a dense Jacobian.
struct VelocityBasis
{
  struct Entry {std::size_t base;std::array<double,3> coordinate;};
  BSplineTransform::Pointer spline;FlowGrid grid;std::vector<Entry> basis;
  std::array<std::size_t,64> offset{};
  std::size_t CachedBytes() const {return basis.capacity()*sizeof(Entry)+sizeof(offset);}
  void Initialize(const itk::ImageBase<3> * reference,const Stage & stage)
  {
    stage.svf.Validate();grid=FlowGrid::Padded(reference,stage.svf.paddingMM);
    spline=MakeBSplineTransform(reference,stage.bspline.gridSpacingMM,stage.bspline.borderKnots,stage.bspline.marginMM,stage.bspline.geometry);
    BuildCache();
  }
  void Configure(const FlowGrid & g,BSplineTransform * s){grid=g;spline=s;BuildCache();}
  void BuildCache()
  {
    const auto coefficients=spline->GetCoefficientImages()[0];const auto size=coefficients->GetLargestPossibleRegion().GetSize();
    const auto strides=coefficients->GetOffsetTable();
    for(int k=0;k<64;++k)offset[k]=(k%4)*strides[0]+((k/4)%4)*strides[1]+(k/16)*strides[2];
    basis.clear();basis.reserve(grid.Count());
    for(std::size_t i=0;i<grid.Count();++i)
    {
      BSplineTransform::WeightsType w;BSplineTransform::ParameterIndexArrayType indices;PhysicalPoint unused;bool inside=false;
      const auto point=grid.Point(i);spline->TransformPoint(point,unused,w,indices,inside);
      if(!inside)throw std::invalid_argument("SVF velocity spline must cover padded integration grid; increase border_knots/margin_mm");
      auto q=coefficients->template TransformPhysicalPointToContinuousIndex<double>(point);
      const auto first=coefficients->ComputeIndex(indices[0]);Entry e;e.base=indices[0];
      for(int a=0;a<3;++a)
      {
        // Mirror ITK's upper-support-boundary ULP adjustment exactly.
        const double limit=double(size[a])-2.;
        if(itk::Math::FloatAlmostEqual(q[a],limit,4))q[a]=itk::Math::FloatAddULP(limit,-6);
        e.coordinate[a]=q[a]-first[a];
      }
      basis.push_back(e);
    }
  }
  template<class F> void Support(std::size_t i,F && consume) const
  {
    double weights[3][4];for(int a=0;a<3;++a){double x=basis[i].coordinate[a];for(int k=0;k<4;++k){weights[a][k]=itk::BSplineKernelFunction<3>::FastEvaluate(x);x-=1.;}}
    for(int k=0;k<64;++k){double w=1.;w*=weights[0][k%4];w*=weights[1][(k/4)%4];w*=weights[2][k/16];consume(basis[i].base+offset[k],w);}
  }
  FieldParameters Sample(const FieldParameters & p) const
  {
    FieldParameters v(3*grid.Count());v.Fill(0);const auto n=spline->GetNumberOfParametersPerDimension();
    if(p.Size()!=3*n)throw std::invalid_argument("SVF velocity parameter count");
    for(std::size_t i=0;i<grid.Count();++i)Support(i,[&](std::size_t j,double w){for(int c=0;c<3;++c)v[3*i+c]+=w*p[c*n+j];});return v;
  }
  itk::Array<double> Adjoint(const itk::Array<double> & g) const
  {
    if(g.Size()!=3*grid.Count())throw std::invalid_argument("SVF velocity adjoint size");
    const auto n=spline->GetNumberOfParametersPerDimension();itk::Array<double> out(3*n);out.Fill(0);
    for(std::size_t i=0;i<grid.Count();++i)Support(i,[&](std::size_t j,double w){for(int c=0;c<3;++c)out[c*n+j]+=w*g[3*i+c];});return out;
  }
};
template<class TImage>
struct FlowDirection
{
  using Metric=RegularizedMetric<TImage>;
  std::vector<ImageChannel> channels;
  Stage stage;VelocityBasis velocity;FlowTrace trace;
  DenseFlowTransform::Pointer transform;
  typename Metric::Pointer metric;
  FlowRegularizer regularizer;
  typename TImage::ConstPointer reference,source;
  typename itk::Image<short,3>::ConstPointer referenceLabels,sourceLabels;
  void Initialize(const TImage * fixed,const TImage * moving,const Stage & s,
    const itk::Image<short,3> * fl,const itk::Image<short,3> * ml,
    const BSplineRegularizer::WeightImage * weights,const BSplineRegularizer::LabelImage * labels,const TransformType * upstream=nullptr)
  {
    if(!fixed || !moving || s.kind!=TransformKind::SVF || s.levels.empty())throw std::invalid_argument("SVF requires images and a nonempty SVF stage");
    if(s.metric.cuda)throw std::invalid_argument("SVF registration currently supports CPU metrics only");
    if(s.metric.derivativeMode!=0)throw std::invalid_argument("SVF requires derivative_mode=0");
    if(s.bsplineInit!=BSplineInit::Residual)throw std::invalid_argument("SVF supports residual initializer only; no transform logarithm is inferred");
    if(s.metric.RequiresLabels() && (!fl || !ml))throw std::invalid_argument("SVF label metric requires both label maps");
    stage=s;reference=fixed;source=moving;referenceLabels=fl;sourceLabels=ml;velocity.Initialize(fixed,s);
    transform=DenseFlowTransform::New();transform->Configure(velocity.grid,upstream);
    regularizer.Initialize(velocity.grid,fixed,s.regularization,weights,labels);
  }
  void Level(unsigned int level)
  {
    auto fi=MakeLevelImage<TImage>(reference,stage.levels[level]),mi=MakeLevelImage<TImage>(source,stage.levels[level]);
    metric=Metric::New();auto ngf=fi->GetSpacing();for(int a=0;a<3;++a)ngf[a]=stage.levels[level].shrinkFactor>1?std::max(stage.metric.ngfSpacing[a],ngf[a]):stage.metric.ngfSpacing[a];
    ConfigureMetric(metric.GetPointer(),stage.metric,fi->GetLargestPossibleRegion().GetNumberOfPixels(),ngf);
    if(referenceLabels && sourceLabels){auto fl=MakeLevelLabels<itk::Image<short,3>>(referenceLabels,stage.levels[level]);auto ml=MakeLevelLabels<itk::Image<short,3>>(sourceLabels,stage.levels[level]);ConfigureLabelMetric(metric.GetPointer(),stage.metric.label,fi->GetLargestPossibleRegion().GetNumberOfPixels(),fl.GetPointer(),ml.GetPointer());}
    metric->SetFixedImage(fi);metric->SetMovingImage(mi);metric->SetFixedImageRegion(fi->GetBufferedRegion());metric->SetTransform(transform);
    metric->SetInterpolator(itk::LinearInterpolateImageFunction<TImage,double>::New());ConfigureImageChannels(metric.GetPointer(),channels,stage.levels[level],transform);metric->Initialize();
  }
  void Integrate(const FieldParameters & p)
  {velocity.spline->SetParameters(p);trace.Integrate(velocity.grid,velocity.Sample(p),stage.svf.squaringSteps);transform->SetParameters(trace.Displacement());}
  double Evaluate(itk::Array<double> * gradient)
  {
    double value;if(gradient){metric->GetValueAndDerivative(trace.Displacement(),value,*gradient);value+=regularizer.Evaluate(transform,gradient);}
    else value=metric->GetValue(trace.Displacement())+regularizer.Evaluate(transform);return value;
  }
  itk::Array<double> Pullback(const itk::Array<double> & gradient) const {return velocity.Adjoint(trace.Adjoint(gradient));}
};
template<class TImage>
class FlowCost : public itk::SingleValuedCostFunction
{
public:
  using Self=FlowCost;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
  FlowDirection<TImage> * forward=nullptr,*backward=nullptr;
  std::vector<ConsistencyPoint> fixedPoints,movingPoints;double weight=0,movingWeight=-1;
  mutable unsigned long evaluations=0;
  unsigned int GetNumberOfParameters() const override {return forward->velocity.spline->GetNumberOfParameters()+(backward?backward->velocity.spline->GetNumberOfParameters():0);}
  MeasureType GetValue(const ParametersType & p) const override {return Evaluate(p,nullptr);}
  void GetDerivative(const ParametersType & p,DerivativeType & g) const override {Evaluate(p,&g);}
  void GetValueAndDerivative(const ParametersType & p,MeasureType & v,DerivativeType & g) const override {v=Evaluate(p,&g);}
  ConsistencyReport Consistency() const {return InverseConsistency(DenseDifferential{forward->transform},DenseDifferential{backward->transform},fixedPoints,movingPoints,weight,nullptr,nullptr,movingWeight);}
private:
  double Evaluate(const ParametersType & p,DerivativeType * gradient) const
  {
    ++evaluations;const auto nf=forward->velocity.spline->GetNumberOfParameters();FieldParameters pf(nf);for(unsigned int i=0;i<nf;++i)pf[i]=p[i];forward->Integrate(pf);
    if(backward){FieldParameters pb(p.Size()-nf);for(unsigned int i=0;i<pb.Size();++i)pb[i]=p[nf+i];backward->Integrate(pb);}
    DerivativeType gf,gb;const double factor=backward?.5:1;
    double value=factor*forward->Evaluate(gradient?&gf:nullptr);
    if(backward)value+=factor*backward->Evaluate(gradient?&gb:nullptr);
    if(gradient){for(auto & x:gf)x*=factor;for(auto & x:gb)x*=factor;}
    if(backward)value+=InverseConsistency(DenseDifferential{forward->transform},DenseDifferential{backward->transform},fixedPoints,movingPoints,weight,gradient?&gf:nullptr,gradient?&gb:nullptr,movingWeight).energy;
    if(gradient){const auto cf=forward->Pullback(gf);gradient->SetSize(p.Size());for(unsigned int i=0;i<nf;++i)(*gradient)[i]=cf[i];if(backward){const auto cb=backward->Pullback(gb);for(unsigned int i=0;i<cb.Size();++i)(*gradient)[nf+i]=cb[i];}}
    return value;
  }
};
struct FlowArtifacts
{
  TransformType::Pointer forward,inverse;
  DoubleField::Pointer velocity;
  TransformType::Pointer nativeHistory;
  HistoryJson historyMetadata;
  TopologyReport forwardTopology,inverseTopology;
  ConsistencyReport roundTrip;
};
template<class TImage>
FlowArtifacts FinishFlow(FlowDirection<TImage> & direction,const itk::ImageBase<3> * inverseDomain,const TransformType * inverseUpstream=nullptr,bool captureHistory=false)
{
  FlowArtifacts out;const auto & grid=direction.velocity.grid;
  out.forwardTopology=CheckTopology(direction.transform,direction.reference,direction.stage.svf.minimumJacobian);
  const auto velocity=direction.velocity.Sample(direction.velocity.spline->GetParameters());out.velocity=grid.Image(velocity);
  FlowTrace negative;negative.Integrate(grid,velocity,direction.stage.svf.squaringSteps,-1);
  auto positive=FieldTransform::New(),inverse=FieldTransform::New();positive->SetDisplacementField(grid.Image(direction.trace.Displacement()));inverse->SetDisplacementField(grid.Image(negative.Displacement()));
  auto identity=itk::AffineTransform<double,3>::New();identity->SetIdentity();
  out.forward=Compose(direction.transform->upstream?direction.transform->upstream.GetPointer():identity.GetPointer(),positive);
  out.inverse=Compose(inverse,inverseUpstream?inverseUpstream:identity.GetPointer());
  // Negative integration is checked on the velocity grid's original reference
  // domain. Actual inverse/composite Jacobians are checked in target space too.
  auto negativeDense=DenseFlowTransform::New();negativeDense->Configure(grid);negativeDense->SetParameters(negative.Displacement());
  out.inverseTopology=CheckTopology(negativeDense,direction.reference,direction.stage.svf.minimumJacobian);
  const auto j=Statistics(JacobianDeterminants(out.inverse,inverseDomain));
  if(j.invalid || j.nonpositive || j.minimum<=direction.stage.svf.minimumJacobian)throw std::runtime_error("SVF rejected: invalid/folded inverse over target domain; check padding/initial transform");
  const auto f=RoundTrip(out.forward,out.inverse,direction.reference),b=RoundTrip(out.inverse,out.forward,inverseDomain);
  if(f.statistics.invalid || b.statistics.invalid || f.statistics.maximum>direction.stage.svf.inverseToleranceMM || b.statistics.maximum>direction.stage.svf.inverseToleranceMM)
    throw std::runtime_error("SVF rejected: round-trip exceeds inverse_tolerance_mm or field coverage; increase padding/integration resolution explicitly");
  if(captureHistory){
    auto spline=BSplineTransform::New();spline->SetFixedParameters(direction.velocity.spline->GetFixedParameters());spline->SetParametersByValue(direction.velocity.spline->GetParameters());
    out.nativeHistory=direction.transform->upstream?Compose(direction.transform->upstream,spline):Compose(identity,spline);
    out.historyMetadata={{"representation","svf_velocity"},{"svf_grid",HistoryGeometry(grid.geometry)},{"squaring_steps",direction.stage.svf.squaringSteps}};
  }
  out.roundTrip.fixedRMSMM=f.statistics.rms;out.roundTrip.fixedMaxMM=f.statistics.maximum;out.roundTrip.fixedSamples=f.statistics.valid;
  out.roundTrip.movingRMSMM=b.statistics.rms;out.roundTrip.movingMaxMM=b.statistics.maximum;out.roundTrip.movingSamples=b.statistics.valid;return out;
}
template<class TImage>
struct FlowRunResult
{
  typename Registration<TImage>::Result forward,backward;
  FlowArtifacts forwardFlow,backwardFlow;
  std::vector<ConsistencyReport> consistency;
};
template<class TImage>
FlowRunResult<TImage> RegisterFlow(const TImage * fixed,const TImage * moving,const Stage & sf,const Stage * sb,
  const itk::Image<short,3> * fl,const itk::Image<short,3> * ml,
  const BSplineRegularizer::WeightImage * fw,const BSplineRegularizer::LabelImage * ft,
  const BSplineRegularizer::WeightImage * bw,const BSplineRegularizer::LabelImage * bt,double weight,double spacing,
  const TransformType * upstream=nullptr,const TransformType * inverseUpstream=nullptr,DebugObserver forwardDebug={},DebugObserver backwardDebug={},const std::vector<ImageChannel> & forwardChannels={},const std::vector<ImageChannel> & backwardChannels={},double movingConsistencyWeight=-1,const TransformType * backwardInitial=nullptr,ProgressObserver progress={})
{
  ValidateOptimizerCompatibility(sf,sb!=nullptr);if(sb)ValidateOptimizerCompatibility(*sb,true);
  ValidateChannelOptimizerCompatibility(sf,forwardChannels,sb!=nullptr);if(sb)ValidateChannelOptimizerCompatibility(*sb,backwardChannels,true);
  if(sb && (sf.bspline.type!=sb->bspline.type || sf.bspline.lineSearchAccuracy!=sb->bspline.lineSearchAccuracy || sf.bspline.defaultStepLength!=sb->bspline.defaultStepLength || sf.bspline.minimumStep!=sb->bspline.minimumStep || sf.bspline.maximumStep!=sb->bspline.maximumStep || sf.bspline.relaxation!=sb->bspline.relaxation || sf.levels.size()!=sb->levels.size() || sf.bspline.iterations!=sb->bspline.iterations || sf.bspline.evaluations!=sb->bspline.evaluations || sf.bspline.corrections!=sb->bspline.corrections || sf.bspline.costFunctionConvergenceFactor!=sb->bspline.costFunctionConvergenceFactor || sf.bspline.projectedGradientTolerance!=sb->bspline.projectedGradientTolerance))throw std::invalid_argument("symmetric SVF requires matching levels and shared optimizer settings");
  if(sb)progress=DirectionalProgress(std::move(progress),"joint");
  const auto progressStage=sf.name.empty()?std::string("svf"):sf.name;
  EmitProgress(progress,progressStage,"stage_start");
  FlowDirection<TImage> f,b;f.channels=forwardChannels;b.channels=backwardChannels;f.Initialize(fixed,moving,sf,fl,ml,fw,ft,upstream);if(sb)b.Initialize(moving,fixed,*sb,ml,fl,bw,bt,backwardInitial?backwardInitial:inverseUpstream);
  FlowRunResult<TImage> out;auto cost=FlowCost<TImage>::New();cost->forward=&f;cost->backward=sb?&b:nullptr;cost->weight=weight;cost->movingWeight=movingConsistencyWeight;
  cost->fixedPoints=PhysicalSamples(fixed,spacing);cost->movingPoints=PhysicalSamples(moving,spacing);
  const auto nf=f.velocity.spline->GetNumberOfParameters(),n=cost->GetNumberOfParameters();FieldParameters p(n);p.Fill(0);
  for(unsigned int level=0;level<sf.levels.size();++level)
  {
    EmitProgress(progress,progressStage,"level_start",level);
    f.Level(level);if(sb)b.Level(level);cost->evaluations=0;
    if(sf.metric.balancing.enabled){FieldParameters initial(nf);for(unsigned i=0;i<nf;++i)initial[i]=p[i];f.Integrate(initial);f.metric->SetCompositionAnchor(f.trace.Displacement());}
    if(sb&&sb->metric.balancing.enabled){FieldParameters initial(n-nf);for(unsigned i=nf;i<n;++i)initial[i-nf]=p[i];b.Integrate(initial);b.metric->SetCompositionAnchor(b.trace.Displacement());}
    auto optimizer=std::make_unique<NativeOptimizer>(sf.bspline,n);optimizer->SetCostFunction(cost);
    itk::LBFGSBOptimizer::BoundSelectionType select(n);itk::LBFGSBOptimizer::BoundValueType lower(n),upper(n);
    for(unsigned int i=0;i<n;++i){const auto & s=i<nf?sf.bspline:sb->bspline;select[i]=s.bound;lower[i]=s.lowerBound;upper[i]=s.upperBound;}
    optimizer->SetBounds(select,lower,upper);optimizer->SetInitialPosition(p);
    BSplineTransform::Pointer historyForward,historyBackward;if(forwardDebug)historyForward=f.velocity.spline->Clone();if(backwardDebug&&sb)historyBackward=b.velocity.spline->Clone();
    const auto snapshot=[&](const auto & position,double value,unsigned iteration,const std::string & event){
      auto emit=[&](auto & direction,const DebugObserver & debug,unsigned offset){if(!debug)return;FieldParameters coefficients(direction.velocity.spline->GetNumberOfParameters());for(unsigned j=0;j<coefficients.Size();++j)coefficients[j]=position[offset+j];auto spline=offset?historyBackward:historyForward;spline->SetParametersByValue(coefficients);TransformType::Pointer t=spline;if(direction.transform->upstream)t=Compose(direction.transform->upstream,spline);auto metadata=HistoryStageMetadata(direction.stage);metadata["representation"]="svf_velocity";metadata["svf_grid"]=HistoryGeometry(direction.velocity.grid.geometry);metadata["squaring_steps"]=direction.stage.svf.squaringSteps;metadata["backend"]=direction.metric->GetExecutionDescription()+"; CPU SVF integration";metadata["motion_trigger"]="not evaluated for velocity checkpoints; cadence/time/boundary triggers remain";debug(t,direction.stage.name,level,iteration,value,event,metadata);};
      emit(f,forwardDebug,0);if(sb)emit(b,backwardDebug,nf);
    };
    AcceptedDebugObserver::Pointer observer;if(forwardDebug||backwardDebug){observer=AcceptedDebugObserver::New();if(level==0)snapshot(p,NAN,0,"stage_start");snapshot(p,NAN,0,"level");observer->callback=[&](const auto & p,double v,unsigned i){snapshot(p,v,i,"iteration");};optimizer->AddObserver(itk::IterationEvent(),observer);}
    ScopedProgressObserver<NativeOptimizer> live(optimizer.get(),progress,progressStage,level);
    EmitProgress(progress,progressStage,"optimizing",level);
    const auto start=std::chrono::steady_clock::now();optimizer->StartOptimization();p=optimizer->GetCurrentPosition();const double value=cost->GetValue(p);
    const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    auto report=[&](auto & direction,auto & result){LevelReport r;r.stage=direction.stage.name;r.level=level;r.spacing=direction.metric->GetFixedImage()->GetSpacing();r.size=direction.metric->GetFixedImage()->GetLargestPossibleRegion().GetSize();r.value=value;r.objectiveAtReturnedParameters=true;r.iterations=optimizer->GetCurrentIteration();r.evaluations=cost->evaluations;r.seconds=seconds;r.stopCondition=optimizer->GetStopConditionDescription();if(direction.stage.convergence.enabled)r.convergence=ConvergenceMonitor(direction.stage.convergence).Report("integrated SVF: physical accepted-step monitoring unavailable; level boundaries only");r.execution=direction.metric->GetExecutionDescription()+"; CPU SVF integration, regularization and consistency";if(direction.stage.metric.diagnostics)r.execution+="; metric diagnostics in integrated-displacement space before velocity pullback";r.cudaStatistics=direction.metric->GetCudaStatistics();r.metricDiagnostics=direction.metric->GetMetricDiagnosticTerms();r.sampling=direction.metric->GetFixedSamplingDescription();r.composition=direction.metric->GetCompositionReport();r.diagnosticsAtReturnedParameters=direction.metric->GetMetricDiagnosticParameters()==direction.trace.Displacement();r.meshSize=direction.velocity.spline->GetTransformDomainMeshSize();r.coefficientSize=direction.velocity.spline->GetCoefficientImages()[0]->GetLargestPossibleRegion().GetSize();for(int a=0;a<3;++a)r.knotSpacingMM[a]=direction.velocity.spline->GetTransformDomainPhysicalDimensions()[a]/r.meshSize[a];r.regularizationValue=direction.regularizer.Evaluate(direction.transform);r.regularizationSamples=direction.regularizer.Samples();r.regularizerCachedBytes=direction.regularizer.CachedBytes();r.velocityCachedBytes=direction.velocity.CachedBytes();result.reports.push_back(r);};
    if(forwardDebug||backwardDebug)snapshot(p,value,optimizer->GetCurrentIteration(),"level_end");
    report(f,out.forward);if(sb){report(b,out.backward);out.consistency.push_back(cost->Consistency());}
    // Each accepted pyramid level must pass; never return a folded intermediate
    // level as a successful diffeomorphic optimization.
    CheckTopology(f.transform,fixed,sf.svf.minimumJacobian);if(sb)CheckTopology(b.transform,moving,sb->svf.minimumJacobian);
    EmitProgress(progress,progressStage,"level_end",level,optimizer->GetCurrentIteration(),value,"native_report");
  }
  out.forwardFlow=FinishFlow(f,moving,inverseUpstream,bool(forwardDebug));out.forward.transform=dynamic_cast<itk::CompositeTransform<double,3> *>(out.forwardFlow.forward.GetPointer());
  if(sb){out.backwardFlow=FinishFlow(b,fixed,upstream,bool(backwardDebug));out.backward.transform=dynamic_cast<itk::CompositeTransform<double,3> *>(out.backwardFlow.forward.GetPointer());}
  EmitProgress(progress,progressStage,"stage_end");return out;
}
} // namespace mplus
