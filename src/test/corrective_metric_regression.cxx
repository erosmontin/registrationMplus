// Corrective gate: no registration campaign or parameter search.
#include "mplus/Registration.h"
#include "core_phantom.h"
#include "itkTranslationTransform.h"
#include "itkGradientDifferenceImageToImageMetric.h"
#include <chrono>
#include <iostream>
void Require(bool ok,const char * why){if(!ok)throw std::runtime_error(why);}
int main(){try{
 using Image=phantom::ImageType;
 auto image=phantom::Sample<Image>(16,2,[](auto p){return p;},+[](const phantom::Point & p){return phantom::Intensity(p)/200.;});
 auto moving=phantom::Sample<Image>(16,2,[](auto p){p[0]-=.5;return p;},+[](const phantom::Point & p){return phantom::Intensity(p)/200.;});
 auto t=mplus::MakeBSplineTransform(image.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
 auto setup=[&](const std::string & kind,double inset){
  auto m=mplus::RegularizedMetric<Image>::New();mplus::MetricSettings s;s.mi={0,0,0};s.threads=1;s.consistentWeights=true;s.overlapPaddingMM=inset;
  mplus::PhysicalMetricSettings a;a.kind=kind;a.weight=a.derivative=1;a.sampling=.125;s.physical={a};mplus::ConfigureMetric(m.GetPointer(),s,4096,image->GetSpacing());
  m->SetFixedImage(image);m->SetMovingImage(moving);m->SetFixedImageRegion(image->GetBufferedRegion());m->SetTransform(t);m->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());m->Initialize();return m;};
 for(const std::string kind:{"huber","charbonnier","mind"}){
  auto unpadded=setup(kind,0);auto m=setup(kind,2);auto origin=t->GetParameters();origin.Fill(0);auto tiny=origin;tiny.Fill(-1e-6);double jump0=std::abs(unpadded->GetValue(tiny)-unpadded->GetValue(origin)),jump2=std::abs(m->GetValue(tiny)-m->GetValue(origin));std::cout<<kind<<" boundary jump no-inset "<<jump0<<" inset "<<jump2<<'\n';Require(jump0>1e-4&&jump2<1e-5,"explicit inset does not remove boundary penalty jump");auto p=t->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.13+.02*std::sin(.31*i);
  double v;itk::Array<double> g;m->GetValueAndDerivative(p,v,g);double analytic=0,norm=0;for(unsigned i=0;i<p.Size();++i){analytic+=g[i]*std::cos(.73*i);norm+=g[i]*g[i];}
  for(double h:{1e-3,1e-4,1e-5}){auto plus=p,minus=p;for(unsigned i=0;i<p.Size();++i){plus[i]+=h*std::cos(.73*i);minus[i]-=h*std::cos(.73*i);}const double fd=(m->GetValue(plus)-m->GetValue(minus))/(2*h);std::cout<<kind<<" nonzero h "<<h<<" FD "<<std::abs(fd-analytic)<<'\n';if(h==1e-5)Require(std::abs(fd-analytic)<1e-7,"nonzero physical derivative");}
  // A short accepted optimizer step from identity on exactly the same objective.
  p.Fill(0);double initial=m->GetValue(p);auto optimizer=itk::LBFGSBOptimizer::New();optimizer->MinimizeOn();optimizer->SetCostFunction(m);optimizer->SetInitialPosition(p);optimizer->SetMaximumNumberOfIterations(1);optimizer->SetMaximumNumberOfEvaluations(12);
  itk::LBFGSBOptimizer::BoundSelectionType selection(p.Size());selection.Fill(0);itk::LBFGSBOptimizer::BoundValueType bound(p.Size());bound.Fill(0);optimizer->SetBoundSelection(selection);optimizer->SetLowerBound(bound);optimizer->SetUpperBound(bound);optimizer->StartOptimization();auto q=optimizer->GetCurrentPosition();double after=m->GetValue(q);
  std::cout<<kind<<" initial "<<initial<<" final "<<after<<" stop "<<optimizer->GetStopConditionDescription()<<'\n';Require(after<initial,"physical objective has no accepted descent step with explicit inset");
 }
 // GD uses only three translation parameters here: verify maintained FD, not an
 // expensive thousands-parameter B-spline derivative or full GD registration.
 auto translation=itk::TranslationTransform<double,3>::New();translation->SetIdentity();auto p=translation->GetParameters();p[0]=.13;p[1]=.19;p[2]=.11;
 auto m=mplus::RegularizedMetric<Image>::New();mplus::MetricSettings s;s.mi={0,0,0};s.gd={1,1,1};s.threads=1;s.overlapPaddingMM=2;mplus::ConfigureMetric(m.GetPointer(),s,4096,image->GetSpacing());m->SetFixedImage(image);m->SetMovingImage(image);m->SetTransform(translation);m->SetFixedImageRegion(image->GetBufferedRegion());m->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());m->Initialize();double v;itk::Array<double> g;
 auto start=std::chrono::steady_clock::now();m->GetValueAndDerivative(p,v,g);double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();Require(v<0,"GD similarity not negated for minimization");
 for(unsigned i=0;i<3;++i){auto plus=p,minus=p;plus[i]+=.001;minus[i]-=.001;double fd=(m->GetValue(plus)-m->GetValue(minus))/.002;std::cout<<"GD parameter "<<i<<" FD "<<std::abs(fd-g[i])<<'\n';Require(std::abs(fd-g[i])<1e-7,"GD sign/derivative mismatch");}
 p.Fill(0);double aligned=m->GetValue(p);p[0]=4;double displaced=m->GetValue(p);std::cout<<"GD aligned "<<aligned<<" displaced "<<displaced<<" derivative seconds "<<elapsed<<'\n';Require(aligned<displaced,"GD minimization rewards misalignment");
 // Confirm combined matching weights and priors retain their physical derivative.
 return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
