#include "mplus/Registration.h"
#include "core_phantom.h"
#include "itkTranslationTransform.h"
#include <iostream>
#include <chrono>
int main(){try{
 auto f=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);auto labels=phantom::Sample<phantom::LabelType>(16,2,[](auto p){return p;},phantom::Label);
 auto t=mplus::MakeBSplineTransform(f.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=t->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.137+.02*std::sin(.31*i);t->SetParameters(p);
 std::cout<<"metric,parameters,h,value,directional_gradient,directional_fd,absolute_error,seconds\n";
 std::map<std::string,double> values;
 for(const std::string name:{"mi","nmi","ngf","mse","nc","gd","label","huber","charbonnier","lncc","mind","landmark","nc_consistent","label_consistent"}){
  t->SetParameters(p);mplus::MetricSettings s;s.mi={0,0,0};s.threads=1;s.consistentWeights=true;s.overlapPaddingMM=2;s.miBins=s.nmiBins=16;
  if(name=="nc_consistent"){s.nc={1,1,1};s.consistentSpatialDerivatives=true;}else if(name=="label_consistent"){s.label.kappa=s.label.kappaDerivative=1;s.consistentSpatialDerivatives=true;}else if(name=="mi")s.mi={1,1,1};else if(name=="nmi")s.nmi={1,1,1};else if(name=="ngf")s.ngf={1,1,1};else if(name=="mse")s.mse={1,1,1};else if(name=="nc")s.nc={1,1,1};else if(name=="gd")s.gd={1,1,1};else if(name=="label"){s.label.kappa=s.label.kappaDerivative=1;}else{mplus::PhysicalMetricSettings a;a.kind=name;a.weight=a.derivative=1;a.sampling=.125;phantom::Point z;z.Fill(0);a.fixedPoints=a.movingPoints={z};s.physical={a};}
  mplus::TransformType::Pointer active=t;if(name=="gd"){auto translation=itk::TranslationTransform<double,3>::New();auto x=translation->GetParameters();x[0]=.137;x[1]=.173;x[2]=.211;translation->SetParameters(x);active=translation;}
  auto parameters=active->GetParameters();auto m=mplus::RegularizedMetric<phantom::ImageType>::New();mplus::ConfigureMetric(m.GetPointer(),s,4096,f->GetSpacing());if(name=="label"||name=="label_consistent")mplus::ConfigureLabelMetric(m.GetPointer(),s.label,4096,labels.GetPointer(),labels.GetPointer());m->SetFixedImage(f);m->SetMovingImage(f);m->SetFixedImageRegion(f->GetBufferedRegion());m->SetTransform(active);m->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());auto start=std::chrono::steady_clock::now();m->Initialize();double v;itk::Array<double> g;m->GetValueAndDerivative(parameters,v,g);values[name]=v;if(name=="nc_consistent"&&std::abs(v-values["nc"])>1e-12)throw std::runtime_error("NC objective changed");if(name=="label_consistent"&&std::abs(v-values["label"])>1e-12)throw std::runtime_error("label objective changed");if(name=="gd"){m->SetDerivativeMode(mplus::DerivativeComposition::NormalizedDirection);double value;itk::Array<double> direction;m->GetValueAndDerivative(parameters,value,direction);for(unsigned i=0;i<g.Size();++i)if(std::abs(g[i]-direction[i])>1e-8)throw std::runtime_error("normalized GD sign incorrect");m->SetDerivativeMode(mplus::DerivativeComposition::WeightedSum);}
  double analytic=0;for(unsigned i=0;i<g.Size();++i)analytic+=g[i]*std::cos(.73*i);
  for(double h:{1e-3,1e-4,1e-5}){auto plus=parameters,minus=parameters;for(unsigned i=0;i<g.Size();++i){plus[i]+=h*std::cos(.73*i);minus[i]-=h*std::cos(.73*i);}double fd=(m->GetValue(plus)-m->GetValue(minus))/(2*h),error=std::abs(fd-analytic);if(!std::isfinite(v)||!std::isfinite(error))throw std::runtime_error("nonfinite metric audit "+name);std::cout<<name<<','<<g.Size()<<','<<h<<','<<v<<','<<analytic<<','<<fd<<','<<error<<','<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<'\n';}
 }
 return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
