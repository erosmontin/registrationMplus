#include "mplus/PairRegistration.h"
#include "flow_phantom.h"
#include <iostream>
void Require(bool x,const char * s){if(!x)throw std::runtime_error(s);}
int main(int argc,char **)
{
 try {
  using Image=phantom::ImageType;using Cost=mplus::FlowCost<Image>;
  auto fixed=flow_phantom::Image(true),moving=flow_phantom::Image(false);
  auto w=mplus::MapLike<mplus::BSplineRegularizer::WeightImage>(fixed);auto l=mplus::MapLike<mplus::BSplineRegularizer::LabelImage>(fixed);
  for(itk::ImageRegionIteratorWithIndex<mplus::BSplineRegularizer::WeightImage> it(w,w->GetLargestPossibleRegion());!it.IsAtEnd();++it){it.Set(.4+.03*it.GetIndex()[0]);l->SetPixel(it.GetIndex(),it.GetIndex()[0]<8?1:2);}
  mplus::Stage s;s.kind=mplus::TransformKind::SVF;s.name="svf";s.metric.mi.weight=s.metric.mi.derivative=0;s.metric.mse.weight=s.metric.mse.derivative=1;s.metric.mse.sampling=1;s.metric.threads=1;s.metric.overlapPaddingMM=2;s.metric.balancing.enabled=argc>1;
  s.bspline.gridSpacingMM=12;s.bspline.borderKnots=1;s.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;s.levels={{2,0},{1,0}};
  s.regularization.bending=.02;s.regularization.rigidity=.03;s.regularization.labelWeights[1]={2,3};s.regularization.labelWeights[2]={.4,.2};s.svf.squaringSteps=3;
  for(const std::string kind:{"huber","charbonnier","lncc","mind","landmark"}){mplus::PhysicalMetricSettings t;t.kind=kind;t.weight=t.derivative=.1;t.sampling=.125;itk::Point<double,3> p;p.Fill(0);t.fixedPoints={p};p[0]=1;t.movingPoints={p};s.metric.physical.push_back(t);}
  // A nonidentity rotation exercises the upstream physical chain rule.
  auto upstream=itk::AffineTransform<double,3>::New();upstream->SetIdentity();itk::Matrix<double,3,3> rotation;rotation.SetIdentity();rotation[0][0]=rotation[1][1]=std::cos(.03);rotation[0][1]=-std::sin(.03);rotation[1][0]=std::sin(.03);upstream->SetMatrix(rotation);itk::Vector<double,3> translation;translation.Fill(.07);upstream->SetTranslation(translation);
  auto reverse=itk::AffineTransform<double,3>::New();upstream->GetInverse(reverse);
  mplus::FlowDirection<Image> f,b;f.Initialize(fixed,moving,s,nullptr,nullptr,w,l,upstream);b.Initialize(moving,fixed,s,nullptr,nullptr,w,l,reverse);f.Level(0);b.Level(0);
  auto cost=Cost::New();cost->forward=&f;cost->backward=&b;cost->weight=.1;cost->movingWeight=.03;cost->fixedPoints=mplus::PhysicalSamples(fixed,4);cost->movingPoints=mplus::PhysicalSamples(moving,4);
  Cost::ParametersType p(cost->GetNumberOfParameters());for(std::size_t i=0;i<p.Size();++i)p[i]=.17+.03*std::sin(i*.73);
  const auto anchor=[&](){if(argc<=1)return;const auto nf=f.velocity.spline->GetNumberOfParameters();mplus::FieldParameters pf(nf),pb(nf);for(unsigned i=0;i<nf;++i){pf[i]=p[i];pb[i]=p[nf+i];}f.Integrate(pf);b.Integrate(pb);f.metric->SetCompositionAnchor(f.trace.Displacement());b.metric->SetCompositionAnchor(b.trace.Displacement());};anchor();
  itk::Array<double> g;double value;cost->GetValueAndDerivative(p,value,g);Require(std::abs(cost->GetValue(p)-value)<1e-12,"SVF value paths differ");
  double analytic=0;for(std::size_t i=0;i<p.Size();++i)analytic+=g[i]*std::cos(i*.61);
  for(double step:{1e-3,1e-4,1e-5}){auto plus=p,minus=p;for(std::size_t i=0;i<p.Size();++i){plus[i]+=step*std::cos(i*.61);minus[i]-=step*std::cos(i*.61);}const double numeric=(cost->GetValue(plus)-cost->GetValue(minus))/(2*step);const double error=std::abs(numeric-analytic);std::cout<<"integrated joint image/weighted bending/rigidity/IC "<<step<<" "<<error<<std::endl;Require(error<1e-6,"integrated actual objective derivative");}
  auto descent=p;for(std::size_t i=0;i<p.Size();++i)descent[i]-=.01*g[i];Require(cost->GetValue(descent)<value,"SVF actual descent");
  f.stage.metric.threads=b.stage.metric.threads=2;f.Level(0);b.Level(0);anchor();itk::Array<double> threaded;double threadedValue;cost->GetValueAndDerivative(p,threadedValue,threaded);
  Require(std::abs(threadedValue-value)<1e-12,"SVF metric value thread invariance");for(unsigned int i=0;i<g.Size();++i)Require(std::abs(threaded[i]-g[i])<1e-12,"SVF cloned metric gradient thread invariance");
  // Uniform finite rigid motion must remain free under both deformation priors.
  auto dense=mplus::DenseFlowTransform::New();dense->Configure(f.velocity.grid,upstream);Require(f.regularizer.Evaluate(dense)<1e-25,"rigid upstream strain penalty");
  if(argc>1){std::cout<<"balanced integrated joint objective and thread invariance PASS\n";return 0;}
  // The driver identity fixture must not retain the nonidentity landmark used
  // above to exercise derivatives of the composed physical objective.
  s.metric.physical.clear();s.bspline.iterations=1;s.bspline.evaluations=3;
  mplus::PairRegistration<Image> registration;registration.SetFixedImage(fixed);registration.SetMovingImage(fixed);registration.SetRegularizationWeights(w);registration.SetRegularizationLabels(l);registration.SetBackwardRegularizationWeights(w);registration.SetBackwardRegularizationLabels(l);registration.AddStage(s);mplus::PairSettings settings;settings.symmetric=true;settings.inverseConsistencyWeight=.1;registration.SetPairSettings(settings);
  const auto result=registration.Run();Require(result.reports.size()==2 && result.consistency.size()==2,"SVF multiresolution driver");Require(result.inverse && result.velocity && result.backwardVelocity,"SVF outputs");Require(result.inversion.method=="integrated_negative_velocity","SVF inverse conflated with backward");Require(result.flows.front().roundTrip.fixedMaxMM<1e-10,"identity flow inverse");
  return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<std::endl;return 1;}
}
