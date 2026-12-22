#include "mplus/Registration.h"
#include "core_phantom.h"
#include <iostream>
int main(){try{
 auto image=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);
 auto transform=mplus::MakeBSplineTransform(image.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=transform->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.17+.02*std::sin(i*.51);
 mplus::MetricSettings s;s.mi={0,0,0};s.mse={.2,.2,1};s.threads=1;s.consistentWeights=true;
 for(const std::string kind:{"huber","charbonnier","lncc","mind","landmark"}){mplus::PhysicalMetricSettings t;t.kind=kind;t.weight=t.derivative=.1;t.sampling=.125;t.delta=1;itk::Point<double,3> a;a.Fill(0);t.fixedPoints={a};a[0]=1;t.movingPoints={a};s.physical.push_back(t);}
 auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();mplus::ConfigureMetric(metric.GetPointer(),s,4096,image->GetSpacing());metric->SetFixedImage(image);metric->SetMovingImage(image);metric->SetTransform(transform);metric->SetFixedImageRegion(image->GetBufferedRegion());metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());
 mplus::RegularizationSettings prior;prior.bending=.05;prior.rigidity=.01;metric->regularizer.Initialize(transform,image,prior);metric->Initialize();double value;itk::Array<double> gradient;metric->GetValueAndDerivative(p,value,gradient);double analytic=0;for(unsigned j=0;j<p.Size();++j)analytic+=gradient[j]*std::cos(.73*j);
 auto plus=p,minus=p;double h=1e-5;for(unsigned j=0;j<p.Size();++j){plus[j]+=h*std::cos(.73*j);minus[j]-=h*std::cos(.73*j);}double error=std::abs((metric->GetValue(plus)-metric->GetValue(minus))/(2*h)-analytic);std::cout<<"combined MSE/new metrics/priors FD error "<<error<<'\n';if(error>1e-7)throw std::runtime_error("combined derivative");
 itk::Array<double> separate;metric->GetDerivative(p,separate);for(unsigned j=0;j<p.Size();++j)if(std::abs(separate[j]-gradient[j])>1e-10)throw std::runtime_error("value/derivative paths differ");
 return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
