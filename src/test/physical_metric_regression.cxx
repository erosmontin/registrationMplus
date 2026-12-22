#include "mplus/PhysicalMetrics.h"
#include "core_phantom.h"
#include <iostream>
int main(){try{
 auto image=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);
 auto transform=mplus::MakeBSplineTransform(image.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=transform->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.13+.02*std::sin(.31*i);
 for(const std::string kind:{"huber","charbonnier","lncc","mind","landmark"}){
  mplus::PhysicalMetricSettings s;s.kind=kind;s.weight=s.derivative=1;s.sampling=.125;s.radiusMM=2;s.stepMM=2;s.delta=.03;
  itk::Point<double,3> a;a.Fill(0);s.fixedPoints={a};a[0]=1;s.movingPoints={a};
  mplus::PhysicalMetric<phantom::ImageType> metric;metric.Initialize(image,image,s);{auto upstream=itk::AffineTransform<double,3>::New();upstream->SetIdentity();upstream->Scale(1.1);upstream->Rotate3D(itk::Vector<double,3>({{0,0,1}}),.2);if(kind=="landmark")metric.SetLandmarkUpstream(upstream);else metric.SetImageUpstream(upstream);}transform->SetParameters(p);itk::Array<double> g(p.Size());g.Fill(0);double value=metric.Evaluate(transform,&g);double analytic=0;for(unsigned i=0;i<p.Size();++i)analytic+=g[i]*std::cos(.73*i);
  double error=0;for(double h:{1e-3,1e-4,1e-5}){auto plus=p,minus=p;for(unsigned i=0;i<p.Size();++i){plus[i]+=h*std::cos(.73*i);minus[i]-=h*std::cos(.73*i);}transform->SetParameters(plus);double vp=metric.Evaluate(transform);transform->SetParameters(minus);double vm=metric.Evaluate(transform);error=std::abs((vp-vm)/(2*h)-analytic);std::cout<<kind<<" h "<<h<<" FD error "<<error<<'\n';}
  std::cout<<kind<<" value "<<value<<" directional FD error "<<error<<'\n';if(error>2e-7)throw std::runtime_error(kind+" derivative mismatch");
 }
 return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
