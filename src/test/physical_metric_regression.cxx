#include <array>
#include "mplus/PhysicalMetrics.h"
#include "mplus/Config.h"
#include "core_phantom.h"
#include <iostream>
int main(){try{
 auto image=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);
 auto transform=mplus::MakeBSplineTransform(image.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=transform->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.13+.02*std::sin(.31*i);
 for(const std::string kind:{"huber","charbonnier","lncc","mind","landmark","ants_nc","joint_histogram_mi"}){
  mplus::PhysicalMetricSettings s;s.kind=kind;s.weight=s.derivative=1;s.sampling=.125;s.radiusMM=2;s.stepMM=2;s.delta=.03;
  s.neighborhoodRadius=2;s.histogramBins=16;
  itk::Point<double,3> a;a.Fill(0);s.fixedPoints={a};a[0]=1;s.movingPoints={a};
  mplus::PhysicalMetric<phantom::ImageType> metric;if(kind=="ants_nc"||kind=="joint_histogram_mi")metric.Initialize(image,image,s,nullptr,nullptr,nullptr,0,transform,1);else metric.Initialize(image,image,s);{auto upstream=itk::AffineTransform<double,3>::New();upstream->SetIdentity();upstream->Scale(1.1);upstream->Rotate3D(itk::Vector<double,3>(std::array<double,3>{{0,0,1}}),.2);if(kind=="landmark")metric.SetLandmarkUpstream(upstream);else if(kind!="ants_nc"&&kind!="joint_histogram_mi")metric.SetImageUpstream(upstream);}transform->SetParameters(p);itk::Array<double> g(p.Size());g.Fill(0);double value=metric.Evaluate(transform,&g);double analytic=0;for(unsigned i=0;i<p.Size();++i)analytic+=g[i]*std::cos(.73*i);
  double error=0,finiteDifference=0;for(double h:{1e-3,1e-4,1e-5}){auto plus=p,minus=p;for(unsigned i=0;i<p.Size();++i){plus[i]+=h*std::cos(.73*i);minus[i]-=h*std::cos(.73*i);}transform->SetParameters(plus);double vp=metric.Evaluate(transform);transform->SetParameters(minus);double vm=metric.Evaluate(transform);finiteDifference=(vp-vm)/(2*h);error=std::abs(finiteDifference-analytic);std::cout<<kind<<" h "<<h<<" values "<<vp<<" / "<<vm<<" FD "<<finiteDifference<<" gradient "<<analytic<<" error "<<error<<'\n';}
  std::cout<<kind<<" value "<<value<<" directional FD error "<<error<<'\n';if(!std::isfinite(value)||!std::isfinite(analytic))throw std::runtime_error(kind+" nonfinite ITK metric output");if(kind!="ants_nc"&&kind!="joint_histogram_mi"&&error>2e-7)throw std::runtime_error(kind+" derivative mismatch");
 }
 auto config=mplus::ParseConfig({{"stages",{{{"transform","rigid"},{"metric",{{"mi",{{"weight",0}}},{"ants_nc",{{"weight",.4},{"sampling",.2},{"radius_voxels",3}}},{"joint_histogram_mi",{{"weight",.6},{"sampling",.15},{"histogram_bins",24}}}}}}}}});
 const auto roundtrip=mplus::ParseConfig(mplus::ConfigJson(config));
 if(roundtrip.stages[0].metric.physical.size()!=2)throw std::runtime_error("ITK metric config terms did not roundtrip");
 for(const auto & setting:roundtrip.stages[0].metric.physical){if(setting.kind=="ants_nc"&&(setting.neighborhoodRadius!=3||std::abs(setting.sampling-.2)>1e-12))throw std::runtime_error("ANTS settings did not roundtrip");if(setting.kind=="joint_histogram_mi"&&(setting.histogramBins!=24||std::abs(setting.sampling-.15)>1e-12))throw std::runtime_error("joint MI settings did not roundtrip");}
 mplus::Stage antsStage;antsStage.metric.physical=roundtrip.stages[0].metric.physical;antsStage.linear.type=mplus::LinearOptimizer::LBFGS;bool lineSearchRejected=false;try{mplus::ValidateOptimizerCompatibility(antsStage);}catch(const std::invalid_argument &){lineSearchRejected=true;}if(!lineSearchRejected)throw std::runtime_error("ITK approximate derivative accepted by line-search optimizer");antsStage.linear.type=mplus::LinearOptimizer::RSGD;mplus::ValidateOptimizerCompatibility(antsStage);
 return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
