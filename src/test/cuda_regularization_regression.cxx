#include <array>
#include "mplus/Regularization.h"
#include "mplus/MetricSettings.h"
#include "flow_phantom.h"
#include <iostream>
using Image=phantom::ImageType;
void Require(bool b,const char * why){if(!b)throw std::runtime_error(why);}
int main()
{
 try{
  auto image=flow_phantom::Image(true);
  auto direction=image->GetDirection();direction[0][0]=direction[1][1]=std::cos(.23);direction[0][1]=-std::sin(.23);direction[1][0]=std::sin(.23);
  image->SetDirection(direction);image->SetSpacing(Image::SpacingType(std::array<double,3>{{1.3,2.1,2.7}}));image->SetOrigin(Image::PointType(std::array<double,3>{{43,-17,9}}));
  auto weights=Image::New();weights->CopyInformation(image);weights->SetRegions(image->GetLargestPossibleRegion());weights->Allocate();
  auto labels=mplus::BSplineRegularizer::LabelImage::New();labels->CopyInformation(image);labels->SetRegions(image->GetLargestPossibleRegion());labels->Allocate();
  for(itk::ImageRegionIteratorWithIndex<Image> it(weights,weights->GetLargestPossibleRegion());!it.IsAtEnd();++it){it.Set(.3+.03*it.GetIndex()[0]);labels->SetPixel(it.GetIndex(),it.GetIndex()[0]<8?1:2);}
  auto bs=mplus::MakeBSplineTransform(image.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
  auto p=bs->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.2*std::sin(i*.13);bs->SetParameters(p);
  mplus::RegularizationSettings settings;settings.bending=.05;settings.rigidity=.1;settings.sampleSpacingMM=4;settings.labelWeights={{1,{.7,10}},{2,{1.3,4}}};
  mplus::BSplineRegularizer cpu,gpu;cpu.Initialize(bs,image,settings,weights,labels);
  gpu.SetCudaExecution(true,false,{0,16*1048576});
#ifdef MPLUS_WITH_CUDA
  gpu.Initialize(bs,image,settings,weights,labels);Require(gpu.CudaStatistics().device>=0,"regularization GPU not selected");
  Require(gpu.CachedBytes()==0 && gpu.Samples()==cpu.Samples(),"duplicate host basis cache retained or sample count changed");
  auto cg=p,gg=p;cg.Fill(.123);gg.Fill(.123);double cv=cpu.Evaluate(p,&cg),gv=gpu.Evaluate(p,&gg),maximum=0;
  for(unsigned i=0;i<p.Size();++i)maximum=std::max(maximum,std::abs(cg[i]-gg[i]));
  std::cout.precision(17);std::cout<<"samples="<<gpu.Samples()<<" value_error="<<std::abs(cv-gv)<<" gradient_max="<<maximum<<" owned_bytes="<<gpu.CudaStatistics().peakOwnedBytes<<" host_cpu_cache="<<cpu.CachedBytes()<<'\n';
  Require(std::abs(cv-gv)<1e-12 && maximum<1e-12,"weighted bending/rigidity GPU parity");
  auto d=p;for(unsigned i=0;i<d.Size();++i)d[i]=std::cos(i*.19);d/=d.two_norm();
  gg.Fill(0);gpu.Evaluate(p,&gg);double analytic=dot_product(gg,d);
  for(double step:{1e-3,1e-4}){auto plus=p,minus=p;for(unsigned i=0;i<p.Size();++i){plus[i]+=step*d[i];minus[i]-=step*d[i];}double numeric=(gpu.Evaluate(plus)-gpu.Evaluate(minus))/(2*step);std::cout<<"FD h="<<step<<" error="<<std::abs(numeric-analytic)<<'\n';Require(std::abs(numeric-analytic)<1e-9,"regularization finite differences");}
  const auto before=gpu.CudaStatistics();gpu.Evaluate(p);const auto after=gpu.CudaStatistics();Require(before.allocations==after.allocations,"allocation during evaluation");
  Require(after.uploadedBytes-before.uploadedBytes==p.Size()*sizeof(double),"unexpected dense transfer");
  using Combined=mplus::RegularizedMetric<Image>;
  auto make=[&](bool cuda){auto m=Combined::New();mplus::MetricSettings s;s.mi={.7,.7,.25};s.mse={.4,.4,1};s.threads=1;s.seed=42;s.diagnostics=true;
    mplus::ConfigureMetric(m.GetPointer(),s,image->GetLargestPossibleRegion().GetNumberOfPixels(),image->GetSpacing());
    m->regularizer.SetCudaExecution(cuda,false,{0,16*1048576});m->regularizer.Initialize(bs,image,settings,weights,labels);
    m->SetFixedImage(image);m->SetMovingImage(image);m->SetTransform(bs);m->SetFixedImageRegion(image->GetBufferedRegion());
    m->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());m->Initialize();return m;};
  auto cm=make(false),gm=make(true);cm->GetValueAndDerivative(p,cv,cg);gm->GetValueAndDerivative(p,gv,gg);
  maximum=0;for(unsigned i=0;i<p.Size();++i)maximum=std::max(maximum,std::abs(cg[i]-gg[i]));
  std::cout<<"combined CPU MI/MSE + CUDA spatial value_error="<<std::abs(cv-gv)<<" gradient_max="<<maximum<<'\n';
  Require(std::abs(cv-gv)<1e-12 && maximum<1e-12,"combined CPU metric / GPU spatial parity");
  auto plus=p,minus=p;double step=1e-3;for(unsigned i=0;i<p.Size();++i){plus[i]+=step*d[i];minus[i]-=step*d[i];}
  double cf=(cm->GetValue(plus)-cm->GetValue(minus))/(2*step),gf=(gm->GetValue(plus)-gm->GetValue(minus))/(2*step);
  std::cout<<"combined FD parity="<<std::abs(cf-gf)<<" inherited CPU FD discrepancy="<<std::abs(cf-dot_product(cg,d))<<'\n';
  Require(std::abs(cf-gf)<1e-10,"combined finite-difference parity");
  gpu.SetCudaExecution(true,false,{0,1});bool failed=false;try{gpu.Initialize(bs,image,settings,weights,labels);}catch(const std::exception &){failed=true;}Require(failed,"budget failure suppressed");
#else
  bool failed=false;try{gpu.Initialize(bs,image,settings,weights,labels);}catch(const std::exception &){failed=true;}Require(failed,"CPU-only explicit CUDA accepted");
#endif
  gpu.SetCudaExecution(true,true,{0,1});gpu.Initialize(bs,image,settings,weights,labels);
  Require(gpu.CudaStatistics().device<0 && gpu.ExecutionDescription().find("unavailable")!=std::string::npos,"hybrid budget fallback not reported");
  Require(gpu.Evaluate(p)==cpu.Evaluate(p),"fallback changes CPU objective");
  mplus::MetricSettings m;m.cudaHybrid=true;m.backends={{"regularization","cuda"},{"mi","cpu"}};
#ifdef MPLUS_WITH_CUDA
  m.ValidateExecution();Require(mplus::CudaRegularizationRequested(m),"hybrid explicit placement");
#else
  bool placementRejected=false;try{m.ValidateExecution();}catch(const std::invalid_argument & e){placementRejected=std::string(e.what()).find("CPU-only")!=std::string::npos;}
  Require(placementRejected,"CPU-only explicit CUDA placement must reject");
  m.backends["regularization"]="cpu";m.ValidateExecution();Require(!mplus::CudaRegularizationRequested(m),"explicit CPU prior placement selected CUDA");
#endif
  m.backends.clear();m.ValidateExecution();Require(!mplus::CudaRegularizationRequested(m),"unproven automatic placement");
  std::cout<<"CUDA regularization targeted checks passed\n";
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
