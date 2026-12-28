#include <array>
#include "mplus/Config.h"
#include "itkMplus.h"
#include "flow_phantom.h"
#include "itkNormalizedGradientFieldImageToImageMetric.h"
#include "itkLinearInterpolateImageFunction.h"
#include <random>
#include <iostream>
#include <stdexcept>
using Image=phantom::ImageType;
using Metric=itk::NormalizedGradientFieldImageToImageMetric<Image,Image>;
void Require(bool b,const char * message){if(!b)throw std::runtime_error(message);}
Metric::Pointer Make(Image * fixed,Image * moving,mplus::BSplineTransform * transform,bool cuda,bool precomputed,int kernel)
{
  auto metric=Metric::New();metric->SetFixedImage(fixed);metric->SetMovingImage(moving);metric->SetTransform(transform);
  auto region=fixed->GetBufferedRegion();region.ShrinkByRadius(2);metric->SetFixedImageRegion(region);
  metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());
  metric->SetNumberOfWorkUnits(1);metric->SetFixedNoise(.12);metric->SetMovingNoise(.17);
  metric->SetPrecomputeGradient(precomputed);
  using Moving=Metric::MovingNGFType;using Fixed=Metric::FixedNGFType;
  switch(kernel){
    case 0:metric->SetEvaluator(new itk::NGFScalarKernel<Moving,Fixed>);break;
    case 1:metric->SetEvaluator(new itk::NGFCrossKernel<Moving,Fixed>);break;
    case 2:metric->SetEvaluator(new itk::NGFScaledDeltaKernel<Moving,Fixed>);break;
    case 3:metric->SetEvaluator(new itk::NGFDeltaKernel<Moving,Fixed>);break;
    case 4:metric->SetEvaluator(new itk::NGFDelta2Kernel<Moving,Fixed>);break;
  }
  metric->SetCudaExecution(cuda,false,{});metric->Initialize();return metric;
}
int main(int argc,char ** argv)
{
  try {
    itk::MultiThreaderBase::SetGlobalDefaultNumberOfThreads(1);
    auto fixed=flow_phantom::Image(true),moving=flow_phantom::Image(false);
#ifdef MPLUS_WITH_CUDA
    if(argc==2 && std::string(argv[1])=="--saved-objectives")
    {
      using Composite=itk::CompositeTransform<double,3>;
      auto stored=mplus::ReadTransform("build-v21-validation/ngf-comparison-20261221/cpu-0.tfm");
      auto composite=dynamic_cast<Composite*>(stored.GetPointer());
      auto bs=const_cast<mplus::BSplineTransform*>(dynamic_cast<const mplus::BSplineTransform*>(composite->GetBackTransform()));
      Require(bs,"saved cubic transform");
      using Combined=itk::Mplus<Image,Image>;
      Combined::Pointer cpu,gpu;
      for(bool cuda:{false,true})
      {
        auto m=Combined::New();mplus::MetricSettings settings;settings.mi={0,0,0};settings.ngf={1,1,1};
        settings.threads=1;settings.cuda=cuda;settings.overlapPaddingMM=2;
        mplus::ConfigureMetric(m.GetPointer(),settings,4096,fixed->GetSpacing());
        m->SetFixedImage(fixed);m->SetMovingImage(moving);m->SetTransform(bs);
        m->SetFixedImageRegion(fixed->GetBufferedRegion());m->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());
        m->Initialize();if(cuda)gpu=m;else cpu=m;
      }
      for(std::string name:{"zero","cpu","cuda"})
      {
        auto params=bs->GetParameters();
        if(name=="zero")params.Fill(0);
        else {
          auto t=mplus::ReadTransform("build-v21-validation/ngf-comparison-20261221/"+name+"-0.tfm");
          params=dynamic_cast<Composite*>(t.GetPointer())->GetBackTransform()->GetParameters();
        }
        double cv,gv;Combined::DerivativeType cd,gd;
        cpu->GetValueAndDerivative(params,cv,cd);gpu->GetValueAndDerivative(params,gv,gd);
        double error=0;for(unsigned i=0;i<gd.Size();++i)error=std::max(error,std::abs(gd[i]-cd[i]));
        std::cout.precision(17);std::cout<<"saved="<<name<<" CPU="<<cv<<" GPU="<<gv<<" value_error="<<std::abs(cv-gv)<<" gradient_max="<<error<<std::endl;
        Require(std::abs(cv-gv)<1e-7 && error<1e-7,"saved objective CPU/GPU parity");
      }
      return 0;
    }
#endif
    Image::DirectionType rotation;rotation.SetIdentity();double angle=.23;
    rotation[0][0]=rotation[1][1]=std::cos(angle);rotation[0][1]=-std::sin(angle);rotation[1][0]=std::sin(angle);
    for(auto image:{fixed,moving}){image->SetSpacing(Image::SpacingType(std::array<double,3>{{1.3,2.1,2.7}}));image->SetDirection(rotation);}
    auto transform=mplus::MakeBSplineTransform(fixed.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
    auto p=transform->GetParameters();std::mt19937 random(42);std::uniform_real_distribution<double> perturb(-.18,.18);
    for(auto & v:p)v=perturb(random);transform->SetParameters(p);
#ifdef MPLUS_WITH_CUDA
    if(argc==2 && std::string(argv[1])=="--resources-only")
    {
      auto metric=Make(fixed,moving,transform,false,false,0);
      metric->SetCudaExecution(true,false,{0,16});bool failed=false;
      try{metric->Initialize();}catch(const std::exception &){failed=true;}
      Require(failed,"explicit NGF budget failure not reported");
      metric->SetCudaExecution(true,true,{0,16});metric->Initialize();
      Require(metric->CudaStatistics().device<0 && metric->ExecutionDescription().find("unavailable")!=std::string::npos,"NGF budget fallback");
      Require(std::isfinite(metric->GetValue(p)),"NGF fallback CPU objective");
      metric->SetCudaExecution(false,true,{99999,1});metric->Initialize();
      Require(metric->ExecutionDescription().find("auto: CPU")!=std::string::npos,"NGF conservative auto policy");
      metric->SetCudaExecution(true,false,{});metric->Initialize();
      auto zero=p;zero.Fill(0);double cv,gv;Metric::DerivativeType cd,gd;
      auto cpu=Make(fixed,moving,transform,false,false,0);
      cpu->GetValueAndDerivative(zero,cv,cd);metric->GetValueAndDerivative(zero,gv,gd);
      double error=0;for(unsigned i=0;i<gd.Size();++i)error=std::max(error,std::abs(gd[i]-cd[i]));
      std::cout<<"zero-displacement knot value_error="<<std::abs(cv-gv)<<" gradient_max="<<error<<std::endl;
      Require(std::abs(cv-gv)<1e-7 && error<1e-7,"NGF knot parity");
      moving->Modified();failed=false;try{metric->GetValue(zero);}catch(const std::exception &){failed=true;}
      Require(failed,"NGF stale input must require reinitialization");
      std::cout<<"NGF resource, policy, knot and invalidation checks passed\n";return 0;
    }
    for(bool precomputed:{false,true})for(int kernel=0;kernel<5;++kernel)
    {
      auto cpu=Make(fixed,moving,transform,false,precomputed,kernel),gpu=Make(fixed,moving,transform,true,precomputed,kernel);
      double cv,gv;Metric::DerivativeType cd,gd;
      cpu->GetValueAndDerivative(p,cv,cd);gpu->GetValueAndDerivative(p,gv,gd);
      double max=0;for(unsigned i=0;i<cd.Size();++i)max=std::max(max,std::abs(cd[i]-gd[i]));
      std::cout<<"precomputed="<<precomputed<<" kernel="<<kernel<<" CPU="<<cv<<" GPU="<<gv<<" value_error="<<std::abs(cv-gv)<<" gradient_max="<<max<<std::endl;
      Require(std::abs(cv-gv)<1e-7 && max<1e-7,"NGF CPU/GPU parity");
      const auto before=gpu->CudaStatistics();gpu->GetValueAndDerivative(p,gv,gd);const auto after=gpu->CudaStatistics();
      Require(before.evaluations==after.evaluations,"NGF paired value/gradient cache");
      auto q=p;for(unsigned i=0;i<q.Size();++i)q[i]+=.03*std::sin(i*.13);
      cpu->GetValueAndDerivative(q,cv,cd);gpu->GetValueAndDerivative(q,gv,gd);
      max=0;for(unsigned i=0;i<cd.Size();++i)max=std::max(max,std::abs(cd[i]-gd[i]));
      Require(std::abs(cv-gv)<1e-7 && max<1e-7,"NGF updated coefficients parity");
      Require(after.allocations==gpu->CudaStatistics().allocations,"NGF allocation during evaluation");
      if(kernel==0)
      {
        auto d=p;for(auto & v:d)v=perturb(random);d/=d.two_norm();
        double analytic=dot_product(gd,d);
        for(double h:{1e-2,1e-3}){
          auto plus=q,minus=q;for(unsigned i=0;i<q.Size();++i){plus[i]+=h*d[i];minus[i]-=h*d[i];}
          double numeric=(gpu->GetValue(plus)-gpu->GetValue(minus))/(2*h);
          std::cout<<"FD precomputed="<<precomputed<<" h="<<h<<" analytic="<<analytic<<" numerical="<<numeric<<" error="<<std::abs(numeric-analytic)<<std::endl;
          Require(std::abs(numeric-analytic)<2e-5,"NGF finite difference");
        }
      }
    }
#else
    auto cpu=Make(fixed,moving,transform,false,false,0);cpu->SetCudaExecution(false,true,{99999,1});cpu->Initialize();
    Require(cpu->ExecutionDescription().find("auto: CPU")!=std::string::npos,"CPU-only auto policy");
    Require(std::isfinite(cpu->GetValue(p)),"CPU NGF value");
#endif
    std::cout<<"CUDA NGF targeted checks passed\n";
  }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
