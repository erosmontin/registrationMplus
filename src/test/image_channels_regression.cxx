#include "mplus/Registration.h"
#include "core_phantom.h"
#include <iostream>
int main(){try{
 auto primary=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);auto channel=phantom::Sample<phantom::ImageType>(16,1.5,[](auto p){return p;},phantom::Intensity);
 auto direction=channel->GetDirection();direction[0][0]=direction[1][1]=std::cos(.1);direction[0][1]=-std::sin(.1);direction[1][0]=std::sin(.1);channel->SetDirection(direction);
 auto mask=mplus::MapLike<phantom::ImageType>(channel),weights=mplus::MapLike<phantom::ImageType>(channel);
 for(itk::ImageRegionIteratorWithIndex<phantom::ImageType> it(mask,mask->GetLargestPossibleRegion());!it.IsAtEnd();++it){const auto i=it.GetIndex();it.Set(i[0]>2&&i[0]<13&&i[1]>2&&i[1]<13&&i[2]>2&&i[2]<13);weights->SetPixel(i,.5+.03*i[0]);}
 auto transform=mplus::MakeBSplineTransform(primary.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=transform->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.17+.02*std::sin(.51*i);
 auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();mplus::MetricSettings settings;settings.mi={0,0,0};settings.mse={.2,.2,1};settings.threads=1;mplus::ConfigureMetric(metric.GetPointer(),settings,4096,primary->GetSpacing());metric->SetFixedImage(primary);metric->SetMovingImage(primary);metric->SetTransform(transform);metric->SetFixedImageRegion(primary->GetBufferedRegion());metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());
 std::vector<mplus::ImageChannel> channels;for(const std::string kind:{"huber","lncc"}){mplus::ImageChannel c;c.name=kind;c.fixed=c.moving=channel;c.fixedMask=c.movingMask=mask;c.weights=weights;c.weight=.4;c.metric.mi={0,0,0};c.metric.threads=1;mplus::PhysicalMetricSettings t;t.kind=kind;t.weight=t.derivative=1;t.sampling=.125;c.metric.physical={t};c.Load();channels.push_back(c);}
 mplus::ConfigureImageChannels(metric.GetPointer(),channels,{},transform);metric->Initialize();double value;itk::Array<double> g;metric->GetValueAndDerivative(p,value,g);double analytic=0;for(unsigned j=0;j<p.Size();++j)analytic+=g[j]*std::cos(.73*j);auto plus=p,minus=p;double h=1e-5;for(unsigned j=0;j<p.Size();++j){plus[j]+=h*std::cos(.73*j);minus[j]-=h*std::cos(.73*j);}double error=std::abs((metric->GetValue(plus)-metric->GetValue(minus))/(2*h)-analytic);
 std::cout<<"independent oblique channel geometries, masks, spatial weights combined FD error "<<error<<'\n';if(error>1e-7)throw std::runtime_error("channel derivative mismatch");if(metric->GetExecutionDescription().find("channel lncc")==std::string::npos)throw std::runtime_error("channel execution missing");return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
