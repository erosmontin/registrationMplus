#include "mplus/Registration.h"
#include "core_phantom.h"
#include <iostream>
int main(){
#ifndef MPLUS_WITH_CUDA
 std::cout<<"CUDA channel parity skipped in CPU-only build\n";return 0;
#else
 try{
 auto image=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);auto other=phantom::Sample<phantom::ImageType>(16,1.5,[](auto p){return p;},phantom::Intensity);
 auto t=mplus::MakeBSplineTransform(image.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=t->GetParameters();for(unsigned j=0;j<p.Size();++j)p[j]=.17+.02*std::sin(.73*j);
 auto evaluate=[&](bool gpu){mplus::MetricSettings settings;settings.mi={0,0,0};settings.threads=1;settings.diagnostics=true;settings.balancing.enabled=true;mplus::PhysicalMetricSettings huber;huber.weight=huber.derivative=.3;settings.physical={huber};auto m=mplus::RegularizedMetric<phantom::ImageType>::New();mplus::ConfigureMetric(m.GetPointer(),settings,4096,image->GetSpacing());m->SetFixedImage(image);m->SetMovingImage(image);m->SetTransform(t);m->SetFixedImageRegion(image->GetBufferedRegion());m->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());
 mplus::ImageChannel channel;channel.name="mse";channel.fixed=channel.moving=other;channel.weight=.7;channel.metric.mi={0,0,0};channel.metric.mse={1,1,1};channel.metric.threads=1;channel.metric.cudaHybrid=gpu;channel.metric.cudaOptions.memoryLimitBytes=64*1048576;if(gpu)channel.metric.backends={{"mse","cuda"}};channel.Load();mplus::ConfigureImageChannels(m.GetPointer(),{channel},{},t);m->Initialize();double value;itk::Array<double> g;m->GetValueAndDerivative(p,value,g);if(gpu && (m->GetCudaStatistics().peakOwnedBytes==0 || m->GetExecutionDescription().find("CUDA B-spline")==std::string::npos))throw std::runtime_error("CUDA channel execution/counters missing");std::cout<<"GPU "<<gpu<<" owned bytes "<<m->GetCudaStatistics().peakOwnedBytes<<'\n';return std::make_pair(value,g);};
 auto cpu=evaluate(false),gpu=evaluate(true);double error=0;for(unsigned i=0;i<p.Size();++i)error=std::max(error,std::abs(cpu.second[i]-gpu.second[i]));std::cout<<"fixed balanced physical CPU + channel CUDA value error "<<std::abs(cpu.first-gpu.first)<<" derivative error "<<error<<'\n';if(std::abs(cpu.first-gpu.first)>1e-10 ||error>1e-10)throw std::runtime_error("channel CPU/CUDA parity");return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
#endif
}
