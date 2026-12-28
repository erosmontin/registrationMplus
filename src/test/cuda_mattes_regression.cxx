#include <array>
#include "flow_phantom.h"
#include "mplus/Config.h"
#include "itkMplusMattesMetric.h"
#include "itkNMIFromMattes.h"
#include "itkImageMaskSpatialObject.h"
#include <iostream>
#include <random>
#include <stdexcept>
using Image=phantom::ImageType;
void Require(bool b,const char * message){if(!b)throw std::runtime_error(message);}
template<class Metric> typename Metric::Pointer Make(Image * f,Image * m,mplus::BSplineTransform * t,bool gpu,unsigned threads=1,bool exact=false)
{
  auto metric=Metric::New();metric->SetFixedImage(f);metric->SetMovingImage(m);metric->SetTransform(t);
  metric->SetFixedImageRegion(f->GetBufferedRegion());metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());
  if(exact){auto r=f->GetBufferedRegion();for(int d=0;d<3;++d){r.SetIndex(d,r.GetIndex()[d]+2);r.SetSize(d,12);}metric->SetFixedImageRegion(r);}
  metric->SetNumberOfWorkUnits(threads);metric->SetNumberOfHistogramBins(32);metric->SetNumberOfSpatialSamples(1024);
  metric->SetUseExplicitPDFDerivatives(true);metric->ReinitializeSeed(42);metric->SetCudaExecution(gpu,false,{0,64*1048576});metric->Initialize();return metric;
}
template<class Metric>void Check(const char * name,Image * f,Image * m,mplus::BSplineTransform * t,bool exact=false)
{
  auto p=t->GetParameters();if(exact)p.Fill(1);
  auto cpu=Make<Metric>(f,m,t,false,1,exact),gpu=Make<Metric>(f,m,t,true,1,exact);typename Metric::DerivativeType cd,gd;double cv,gv;
  cpu->GetValueAndDerivative(p,cv,cd);gpu->GetValueAndDerivative(p,gv,gd);
  double error=0;for(unsigned j=0;j<p.Size();++j)error=std::max(error,std::abs(cd[j]-gd[j]));
  std::cout<<name<<" value_cpu "<<cv<<" value_gpu "<<gv<<" value_error "<<std::abs(cv-gv)<<" derivative_error "<<error<<'\n';
  Require(std::abs(cv-gv)<1e-10 && error<1e-10,"CPU/GPU Mattes parity");
  auto direction=p;std::mt19937 rng(42);std::uniform_real_distribution<double> u(-1,1);
  for(auto & v:direction)v=u(rng);direction/=direction.two_norm();double analytic=dot_product(direction,gd);
  for(double h:{1e-3,1e-4,1e-5})
  {
    auto plus=p,minus=p;for(unsigned j=0;j<p.Size();++j){plus[j]+=h*direction[j];minus[j]-=h*direction[j];}
    const double fd=(gpu->GetValue(plus)-gpu->GetValue(minus))/(2*h);
    const double cfd=(cpu->GetValue(plus)-cpu->GetValue(minus))/(2*h);
    std::cout<<name<<" step "<<h<<" FD "<<fd<<" legacy_derivative "<<analytic<<" FD_error "<<std::abs(fd-analytic)<<'\n';
    Require(std::abs(fd-cfd)<1e-9,"GPU/CPU finite difference disagreement");
    // ITK uses a finite spatial stencil, not the exact derivative of linear
    // interpolation. Preserve and disclose the existing CPU approximation.
    Require(std::abs(fd-analytic)<(exact?1e-8:2e-3),"legacy directional derivative gross error");
  }
  gpu->GetValueAndDerivative(p,gv,gd);auto before=gpu->CudaStatistics();gpu->GetValueAndDerivative(p,gv,gd);auto after=gpu->CudaStatistics();
  Require(before.allocations==after.allocations,"per-evaluation allocation");
  Require(after.uploadedBytes-before.uploadedBytes==p.Size()*8,"dense upload");
  Require(after.downloadedBytes-before.downloadedBytes==(p.Size()+2)*8,"dense download");
  std::cout<<name<<" owned_bytes "<<after.peakOwnedBytes<<"\n";
  auto cpuPDF=cpu->GetJointPDF(),gpuPDF=gpu->GetJointPDF();double pdfError=0;
  // Both PDFs correspond to the last derivative evaluation at p.
  cpu->GetValueAndDerivative(p,cv,cd);gpu->GetValueAndDerivative(p,gv,gd);gpuPDF=gpu->GetJointPDF();
  for(unsigned j=0;j<32*32;++j)pdfError=std::max(pdfError,std::abs(cpuPDF->GetBufferPointer()[j]-gpuPDF->GetBufferPointer()[j]));
  Require(pdfError<1e-12,"histogram export parity");
  auto fallback=Make<Metric>(f,m,t,false,1,exact);fallback->SetCudaExecution(true,true,{99999,0});fallback->ReinitializeSeed(42);fallback->Initialize();
  Require(std::abs(fallback->GetValue(p)-cv)<1e-10,"auto fallback changed sample/objective");
  Require(fallback->ExecutionDescription().find("unavailable")!=std::string::npos,"auto fallback report");
  Require(std::isfinite(gpu->GetValue(p)),"auto failure poisoned GPU");
}
template<class Metric>void Masked(Image * f,Image * m,mplus::BSplineTransform * t)
{
  using Mask=itk::ImageMaskSpatialObject<3>;
  auto image=Mask::ImageType::New();image->CopyInformation(f);image->SetRegions(f->GetBufferedRegion());image->Allocate();
  auto r=f->GetBufferedRegion();
  for(itk::ImageRegionIteratorWithIndex<Mask::ImageType> it(image,r);!it.IsAtEnd();++it)
    it.Set(it.GetIndex()[0]>=r.GetIndex()[0]+4);
  auto mask=Mask::New();mask->SetImage(image);mask->Update();
  auto p=t->GetParameters();p.Fill(0); // exercise voxel knots and boundary stencil
  auto cpu=Make<Metric>(f,m,t,false,2),gpu=Make<Metric>(f,m,t,true,2);
  for(auto metric:{cpu,gpu}){metric->SetFixedImageMask(mask);metric->ReinitializeSeed(42);metric->Initialize();}
  double cv,gv;typename Metric::DerivativeType cd,gd;
  const auto compare=[&] {
    cpu->GetValueAndDerivative(p,cv,cd);gpu->GetValueAndDerivative(p,gv,gd);double error=0;
    for(unsigned j=0;j<p.Size();++j)error=std::max(error,std::abs(cd[j]-gd[j]));
    std::cout<<"masked two-thread value_error "<<std::abs(cv-gv)<<" derivative_error "<<error<<'\n';
    Require(std::abs(cv-gv)<1e-10 && error<1e-10,"masked two-thread parity/cache invalidation");
  };
  compare();m->Modified();compare();
  gpu->SetCudaExecution(true,true,{0,16});gpu->ReinitializeSeed(42);gpu->Initialize();
  Require(std::abs(gpu->GetValue(p)-cv)<1e-10,"budget auto fallback changed sample/objective");
  Require(gpu->ExecutionDescription().find("unavailable")!=std::string::npos,"budget fallback not reported");
}
void Combined(Image * f,Image * m,mplus::BSplineTransform * t)
{
  using Metric=mplus::RegularizedMetric<Image>;
  auto p=t->GetParameters();for(unsigned j=0;j<p.Size();++j)p[j]=.19*std::sin(j*.23);
  Metric::Pointer metrics[2];
  for(int i=0;i<2;++i){
    auto metric=Metric::New();mplus::MetricSettings settings;
    settings.mi={.7,.7,.25};settings.nmi={.3,.3,.25};settings.miBins=settings.nmiBins=32;
    settings.threads=1;settings.computeOverlap=false;settings.cuda=i==1;
    mplus::ConfigureMetric(metric.GetPointer(),settings,f->GetBufferedRegion().GetNumberOfPixels(),f->GetSpacing());
    metric->SetFixedImage(f);metric->SetMovingImage(m);metric->SetTransform(t);
    metric->SetFixedImageRegion(f->GetBufferedRegion());metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());
    metric->Initialize();mplus::RegularizationSettings reg;reg.bending=.05;reg.rigidity=.01;
    metric->regularizer.Initialize(t,f,reg);metrics[i]=metric;
  }
  double cv,gv;Metric::DerivativeType cd,gd;
  metrics[0]->GetValueAndDerivative(p,cv,cd);metrics[1]->GetValueAndDerivative(p,gv,gd);
  double error=0;for(unsigned j=0;j<p.Size();++j)error=std::max(error,std::abs(cd[j]-gd[j]));
  std::cout<<"combined regularized value_error "<<std::abs(cv-gv)<<" derivative_error "<<error<<'\n';
  Require(std::abs(cv-gv)<1e-10 && error<1e-10,"combined regularized parity");
  auto direction=p;for(unsigned j=0;j<p.Size();++j)direction[j]=std::cos(j*.912);direction/=direction.two_norm();
  Metric::DerivativeType rg(p.Size());rg.Fill(0);metrics[1]->regularizer.Evaluate(p,&rg);
  for(double h:{1e-3,1e-4,1e-5}) {
    auto plus=p,minus=p;for(unsigned j=0;j<p.Size();++j){plus[j]+=h*direction[j];minus[j]-=h*direction[j];}
    const double gfd=(metrics[1]->GetValue(plus)-metrics[1]->GetValue(minus))/(2*h);
    const double cfd=(metrics[0]->GetValue(plus)-metrics[0]->GetValue(minus))/(2*h);
    const double rfd=(metrics[1]->regularizer.Evaluate(plus)-metrics[1]->regularizer.Evaluate(minus))/(2*h);
    std::cout<<"combined step "<<h<<" inherited_FD_error "<<std::abs(gfd-dot_product(gd,direction))<<" regularizer_FD_error "<<std::abs(rfd-dot_product(rg,direction))<<'\n';
    Require(std::abs(gfd-cfd)<1e-9,"combined FD parity");Require(std::abs(rfd-dot_product(rg,direction))<1e-8,"regularization derivative");
  }
}
int main(int argc,char ** argv)
{
  try {
    auto f=flow_phantom::Image(true),m=flow_phantom::Image(false);
    auto t=mplus::MakeBSplineTransform(f.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
    if(argc==2 && std::string(argv[1])=="--policy-only") {
      auto p=t->GetParameters();
      auto mi=Make<itk::MplusMattesMetric<Image,Image>>(f,m,t,false);
      auto nmi=Make<itk::NMIFromMattesMetric<Image,Image>>(f,m,t,false);
      double referenceMI=mi->GetValue(p),referenceNMI=nmi->GetValue(p);
      mi->SetCudaExecution(false,true,{99999,1});nmi->SetCudaExecution(false,true,{99999,1});
      mi->ReinitializeSeed(42);nmi->ReinitializeSeed(42);mi->Initialize();nmi->Initialize();
      Require(mi->CudaStatistics().device<0 && nmi->CudaStatistics().device<0,"auto selected unevidenced MI/NMI CUDA");
      Require(mi->ExecutionDescription().find("unproven")!=std::string::npos && nmi->ExecutionDescription().find("unproven")!=std::string::npos,"selection reason missing");
      Require(std::abs(mi->GetValue(p)-referenceMI)<1e-12 && std::abs(nmi->GetValue(p)-referenceNMI)<1e-12,"auto changed objective/samples");
      std::cout<<"PASS auto MI/NMI CPU policy and value parity\n";return 0;
    }
    auto p=t->GetParameters();for(unsigned j=0;j<p.Size();++j)p[j]=.19*std::sin(j*.23);t->SetParameters(p);
#ifdef MPLUS_WITH_CUDA
    auto automatic=Make<itk::MplusMattesMetric<Image,Image>>(f,m,t,false);
    automatic->SetCudaExecution(false,true,{99999,0});automatic->ReinitializeSeed(42);automatic->Initialize();
    Require(automatic->CudaStatistics().device<0,"auto MI selected unevidenced GPU");
    Require(automatic->ExecutionDescription().find("auto: CPU")!=std::string::npos,"auto MI selection reason missing");
    Check<itk::MplusMattesMetric<Image,Image>>("MI",f,m,t);Check<itk::NMIFromMattesMetric<Image,Image>>("NMI",f,m,t);
    Check<itk::MplusMattesMetric<Image,Image>>("exact-cell MI",f,m,t,true);Check<itk::NMIFromMattesMetric<Image,Image>>("exact-cell NMI",f,m,t,true);
    Combined(f,m,t);
    // Same phantom voxels with oblique anisotropic cropped geometry.
    Image::RegionType r;r.SetIndex({{3,-2,5}});r.SetSize({{16,16,16}});
    Image::DirectionType d;d.SetIdentity();d[0][0]=d[1][1]=std::cos(.23);d[0][1]=-std::sin(.23);d[1][0]=std::sin(.23);
    for(auto image:{f,m}){image->SetRegions(r);image->SetOrigin(Image::PointType(std::array<double,3>{{8,-12,5}}));image->SetSpacing(Image::SpacingType(std::array<double,3>{{1.3,2.1,2.7}}));image->SetDirection(d);}
    t=mplus::MakeBSplineTransform(f.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
    p=t->GetParameters();p.Fill(.21);t->SetParameters(p);
    Check<itk::MplusMattesMetric<Image,Image>>("oblique MI",f,m,t);Check<itk::NMIFromMattesMetric<Image,Image>>("oblique NMI",f,m,t);
    Masked<itk::MplusMattesMetric<Image,Image>>(f,m,t);Masked<itk::NMIFromMattesMetric<Image,Image>>(f,m,t);
#else
    auto metric=Make<itk::MplusMattesMetric<Image,Image>>(f,m,t,false);metric->SetCudaExecution(false,true,{});metric->Initialize();
    Require(std::isfinite(metric->GetValue(p)),"CPU auto failed");Require(metric->ExecutionDescription().find("auto: CPU")!=std::string::npos,"CPU auto report");
#endif
    std::cout<<"PASS\n";return 0;
  }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
