#include "mplus/SymmetricRegistration.h"
#include "flow_phantom.h"
#include <iostream>
void Require(bool x,const char * s){if(!x)throw std::runtime_error(s);}
int main()
{
 try
 {
  using Image=phantom::ImageType;using Cost=mplus::SymmetricCost<Image>;using Metric=Cost::Metric;
  auto fixed=flow_phantom::Image(true),moving=flow_phantom::Image(false);
  auto f=mplus::MakeBSplineTransform(fixed.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
  auto b=mplus::MakeBSplineTransform(moving.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
  auto w=mplus::MapLike<mplus::BSplineRegularizer::WeightImage>(fixed);
  auto l=mplus::MapLike<mplus::BSplineRegularizer::LabelImage>(fixed);
  for(itk::ImageRegionIteratorWithIndex<mplus::BSplineRegularizer::WeightImage> it(w,w->GetLargestPossibleRegion());!it.IsAtEnd();++it)
  { it.Set(.5+.03*it.GetIndex()[0]);l->SetPixel(it.GetIndex(),it.GetIndex()[0]<8 ? 1:2); }
  mplus::RegularizationSettings reg;reg.bending=.02;reg.rigidity=.03;reg.labelWeights[1]={2,3};reg.labelWeights[2]={.4,.2};
  mplus::MetricSettings ms;ms.mi.weight=ms.mi.derivative=0;ms.mse.weight=ms.mse.derivative=1;ms.mse.sampling=1;ms.threads=1;ms.overlapPaddingMM=2;
  auto cost=Cost::New();cost->forward=f;cost->backward=b;cost->weight=.1;cost->movingWeight=.03;
  cost->fixedPoints=mplus::PhysicalSamples(fixed,4);cost->movingPoints=mplus::PhysicalSamples(moving,4);
  const auto metric=[&](Image * x,Image * y,mplus::BSplineTransform * t)
  {
    auto m=Metric::New();const auto fi=mplus::MakeLevelImage<Image>(x,{2,0}),mi=mplus::MakeLevelImage<Image>(y,{2,0});
    mplus::ConfigureMetric(m.GetPointer(),ms,fi->GetLargestPossibleRegion().GetNumberOfPixels(),fi->GetSpacing());
    m->SetFixedImage(fi);m->SetMovingImage(mi);m->SetFixedImageRegion(fi->GetBufferedRegion());m->SetTransform(t);
    m->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());m->regularizer.Initialize(t,x,reg,w,l);m->Initialize();return m;
  };
  cost->forwardMetric=metric(fixed,moving,f);cost->backwardMetric=metric(moving,fixed,b);
  Cost::ParametersType p(cost->GetNumberOfParameters());
  for(std::size_t i=0;i<p.Size();++i)p[i]=.17+.03*std::sin(i*.73);
  itk::Array<double> g;double value;cost->GetValueAndDerivative(p,value,g);
  Require(std::abs(cost->GetValue(p)-value)<1e-12,"joint value paths differ");
  double analytic=0;for(std::size_t i=0;i<p.Size();++i)analytic+=g[i]*std::cos(i*.61);
  for(double step:{1e-3,1e-4,1e-5})
  {
    auto plus=p,minus=p;for(std::size_t i=0;i<p.Size();++i){plus[i]+=step*std::cos(i*.61);minus[i]-=step*std::cos(i*.61);}
    const double numeric=(cost->GetValue(plus)-cost->GetValue(minus))/(2*step);
    std::cout<<"joint weighted MSE/regularization/IC h "<<step<<" FD error "<<std::abs(numeric-analytic)<<'\n';
    Require(std::abs(numeric-analytic)<1e-6,"joint weighted objective derivative failed");
  }
  auto descent=p;for(std::size_t i=0;i<p.Size();++i)descent[i]-=.01*g[i];
  Require(cost->GetValue(descent)<value,"joint derivative not a descent direction");
  // Instantiate the actual multiresolution driver, not just the objective oracle.
  mplus::Stage s;s.kind=mplus::TransformKind::BSpline;s.metric=ms;s.regularization=reg;s.levels={{2,0},{1,0}};
  s.bspline.gridSpacingMM=12;s.bspline.borderKnots=1;s.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;
  s.bspline.iterations=1;s.bspline.evaluations=3;
  const auto result=mplus::RegisterSymmetric(fixed.GetPointer(),fixed.GetPointer(),s,s,nullptr,nullptr,w.GetPointer(),l.GetPointer(),w.GetPointer(),l.GetPointer(),.1,4);
  Require(result.forward.reports.size()==2 && result.consistency.size()==2,"symmetric multiresolution levels missing");
  Require(result.consistency.back().fixedRMSMM<1e-10,"symmetric identity consistency failed");
  return 0;
 }
 catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
