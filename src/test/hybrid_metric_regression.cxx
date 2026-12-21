#include "flow_phantom.h"
#include "mplus/Config.h"
#include "mplus/Regularization.h"
#include <iostream>
void Require(bool ok,const char* m){if(!ok)throw std::runtime_error(m);}
int main(){try{
  using Image=phantom::ImageType;using Metric=mplus::RegularizedMetric<Image>;
  itk::MultiThreaderBase::SetGlobalDefaultNumberOfThreads(1);
  auto f=flow_phantom::Image(true),m=flow_phantom::Image(false);
  auto t=mplus::MakeBSplineTransform(f.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
  auto p=t->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.19*std::sin(i*.23);
  auto config=mplus::ParseConfig({{"backend","hybrid"},{"stages",mplus::Json::array({{{"transform","bspline"},{"metric",{{"mi",{{"weight",.7}}},{"mse",{{"weight",.4}}},{"weight_mode","consistent"},{"backends",{{"mi","cpu"},{"mse","cuda"}}}}}}})}});
  mplus::ResolveConfig(config);Require(config.stages[0].metric.cudaHybrid,"hybrid config propagation");
  auto invalid=config.stages[0].metric;invalid.mi.derivative=.1;bool failed=false;try{invalid.ValidateExecution();}catch(const std::invalid_argument&){failed=true;}Require(failed,"inconsistent strict weights accepted");
  Metric::Pointer metric[2];
  for(int i=0;i<2;++i){auto settings=config.stages[0].metric;settings.mi={.7,.7,.25};settings.mse={.4,.4,1};settings.ngf={.3,.3,1};settings.nmi={.2,.2,.25};settings.miBins=settings.nmiBins=32;
    settings.threads=1;settings.computeOverlap=false;settings.cudaHybrid=i==1;settings.backends.clear();settings.consistentWeights=true;settings.diagnostics=true;
#ifdef MPLUS_WITH_CUDA
    if(i==1)settings.backends={{"mi","cpu"},{"ngf","cuda"},{"nmi","cpu"},{"mse","cuda"}};
#endif
    auto v=Metric::New();mplus::ConfigureMetric(v.GetPointer(),settings,4096,f->GetSpacing());
    v->SetFixedImage(f);v->SetMovingImage(m);v->SetFixedImageRegion(f->GetBufferedRegion());v->SetTransform(t);v->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());v->Initialize();
    mplus::RegularizationSettings reg;reg.bending=.05;reg.rigidity=.01;v->regularizer.Initialize(t,f,reg);metric[i]=v;}
  double cv,hv;Metric::DerivativeType cg,hg;metric[0]->GetValueAndDerivative(p,cv,cg);metric[1]->GetValueAndDerivative(p,hv,hg);
  double error=0;for(unsigned i=0;i<p.Size();++i)error=std::max(error,std::abs(cg[i]-hg[i]));
  std::cout.precision(17);std::cout<<"combined CPU/hybrid value_error="<<std::abs(cv-hv)<<" gradient_max="<<error<<" regularizer_cache_bytes="<<metric[1]->regularizer.CachedBytes()<<'\n';
  Require(std::abs(cv-hv)<1e-7 && error<1e-7,"hybrid weighted sum parity");
  const double sum=metric[1]->GetLastValMI()+metric[1]->GetLastValNGF()+metric[1]->GetLastValMSE()+metric[1]->GetLastValNMI()+metric[1]->regularizer.Evaluate(p);
  Require(std::abs(sum-hv)<1e-12,"diagnostic weighted values do not sum to objective");
  Require(metric[1]->regularizer.CachedBytes()<800*metric[1]->regularizer.Samples(),"regularizer compact cache budget");
  Require(metric[1]->GetMetricDiagnosticParameters()==p,"diagnostics parameter provenance");
  double diagnosticSum=0;for(const auto & term:metric[1]->GetMetricDiagnosticTerms())diagnosticSum+=term.second[0];
  Require(std::abs(diagnosticSum-hv)<1e-12,"paired diagnostics value sum");
  std::cout<<metric[1]->GetExecutionDescription()<<'\n';
#ifdef MPLUS_WITH_CUDA
  Require(metric[1]->GetExecutionDescription().find("CUDA NGF")!=std::string::npos && metric[1]->GetExecutionDescription().find("CPU MI")!=std::string::npos,"actual hybrid placement report");
  Require(metric[1]->GetCudaStatistics().computeMajor>0 && metric[1]->GetCudaStatistics().totalDeviceBytes>0,"runtime GPU capabilities missing");
#else
  Require(metric[1]->GetCudaStatistics().device<0,"CPU-only hybrid claimed GPU");
#endif
  auto d=p;for(unsigned i=0;i<d.Size();++i)d[i]=std::cos(i*.912);d/=d.two_norm();
  for(double step:{1e-3,1e-4}){auto plus=p,minus=p;for(unsigned i=0;i<p.Size();++i){plus[i]+=step*d[i];minus[i]-=step*d[i];}
    const double cpuFD=(metric[0]->GetValue(plus)-metric[0]->GetValue(minus))/(2*step),hybridFD=(metric[1]->GetValue(plus)-metric[1]->GetValue(minus))/(2*step);
    std::cout<<"step="<<step<<" FD_parity="<<std::abs(cpuFD-hybridFD)<<" inherited_total_FD_error="<<std::abs(hybridFD-dot_product(hg,d))<<'\n';
    Require(std::abs(cpuFD-hybridFD)<1e-5,"combined FD parity");}
  std::cout<<"hybrid targeted checks passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
