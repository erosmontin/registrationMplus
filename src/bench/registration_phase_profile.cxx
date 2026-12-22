// One tiny known-warp profile. Not a tuning/benchmark matrix and not a CTest.
#include "mplus/Config.h"
#include "mplus/PairRegistration.h"
#include "../test/flow_phantom.h"
#ifndef _WIN32
#include <sys/resource.h>
#endif
#include <iostream>
int main(int argc,char ** argv){try{
 const auto begin=std::chrono::steady_clock::now();auto fixed=flow_phantom::Image(true),moving=flow_phantom::Image(false);auto fl=phantom::Sample<phantom::LabelType>(16,2,[](auto p){return flow_phantom::Flow(p);},phantom::Label),ml=phantom::Sample<phantom::LabelType>(16,2,[](auto p){return p;},phantom::Label);auto t=mplus::MakeBSplineTransform(fixed.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto p=t->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.137+.02*std::sin(.31*i);t->SetParameters(p);mplus::Json report={{"fixture","existing 16^3 analytic flow"},{"repetitions",1},{"backend","cpu"},{"seed",42},{"parameters",p.Size()},{"components",mplus::Json::object()}};auto clock=[](){return std::chrono::steady_clock::now();};auto elapsed=[&](auto start){return std::chrono::duration<double>(clock()-start).count();};mplus::MetricSettings mixed;mixed.mi={0,0,0};mixed.threads=1;mixed.seed=42;mixed.overlapPaddingMM=2;mixed.consistentWeights=true;mixed.consistentSpatialDerivatives=true;
 for(const std::string name:{"mi","mse","ngf","label"}){auto settings=mixed;settings.mi=settings.mse=settings.ngf=mplus::MetricTerm{0,0,0};settings.label.kappa=settings.label.kappaDerivative=0;if(name=="mi")settings.mi={.25,.25,.25};if(name=="mse")settings.mse={.25,.25,1};if(name=="ngf")settings.ngf={.25,.25,.25};if(name=="label"){settings.label.kappa=settings.label.kappaDerivative=.25;settings.label.sampling=1;}
 auto start=clock();auto metric=mplus::RegularizedMetric<phantom::ImageType>::New();auto ngf=fixed->GetSpacing();for(unsigned a=0;a<3;++a)ngf[a]=settings.ngfSpacing[a];mplus::ConfigureMetric(metric.GetPointer(),settings,4096,ngf);if(name=="label")mplus::ConfigureLabelMetric(metric.GetPointer(),settings.label,4096,fl.GetPointer(),ml.GetPointer());metric->SetFixedImage(fixed);metric->SetMovingImage(moving);metric->SetFixedImageRegion(fixed->GetBufferedRegion());metric->SetTransform(t);metric->SetInterpolator(itk::LinearInterpolateImageFunction<phantom::ImageType,double>::New());t->SetParameters(p);metric->Initialize();const double setup=elapsed(start);start=clock();double value;itk::Array<double> g;metric->GetValueAndDerivative(p,value,g);const double evaluation=elapsed(start);double norm=0;for(auto x:g)norm+=x*x;report["components"][name]={{"setup_seconds",setup},{"joint_seconds",evaluation},{"value",value},{"gradient_norm",std::sqrt(norm)},{"execution",metric->GetExecutionDescription()}};
 if(name=="label")report["label_gradient"]=std::vector<double>(g.data_block(),g.data_block()+g.Size());
 if(name=="mi")mixed.mi=settings.mi;if(name=="mse")mixed.mse=settings.mse;if(name=="ngf")mixed.ngf=settings.ngf;if(name=="label")mixed.label=settings.label;
 }
 mplus::Stage stage;stage.name="profile";stage.kind=mplus::TransformKind::BSpline;stage.metric=mixed;stage.bspline.gridSpacingMM=12;stage.bspline.borderKnots=1;stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;stage.bspline.iterations=1;stage.bspline.evaluations=3;stage.levels={{1,0}};mplus::PairRegistration<> registration;registration.SetFixedImage(fixed);registration.SetMovingImage(moving);registration.SetFixedLabels(fl);registration.SetMovingLabels(ml);registration.AddStage(stage);auto start=clock();auto result=registration.Run();report["registration_seconds"]=elapsed(start);start=clock();auto warped=mplus::WarpImage<phantom::ImageType>(moving,result.transform,fixed);report["final_warp_seconds"]=elapsed(start);double error=0;unsigned count=0;for(double x:{-8.,0.,8.})for(double y:{-8.,0.,8.})for(double z:{-8.,0.,8.}){phantom::Point q;q[0]=x;q[1]=y;q[2]=z;auto mapped=result.transform->TransformPoint(q);report["mapping_probes_mm"].push_back({mapped[0],mapped[1],mapped[2]});error+=mapped.SquaredEuclideanDistanceTo(flow_phantom::Flow(q));++count;}auto jacobian=mplus::Statistics(mplus::JacobianDeterminants(result.transform,fixed));report["mapping_rms_mm"]=std::sqrt(error/count);report["jacobian_min"]=jacobian.minimum;report["sampled_fold_fraction"]=double(jacobian.nonpositive)/jacobian.valid;report["evaluations"]=result.reports.back().evaluations;report["stop"]=result.reports.back().stopCondition;report["total_seconds"]=elapsed(begin);
#ifndef _WIN32
rusage usage{};getrusage(RUSAGE_SELF,&usage);
#ifdef __APPLE__
report["peak_rss_kib"]=usage.ru_maxrss/1024;
#else
report["peak_rss_kib"]=usage.ru_maxrss;
#endif
#else
report["peak_rss_kib"]=nullptr;
#endif
report["scope"]="one short CPU registration with setup and final warp; no transfers; joint terms include transform/interpolation/derivative work (not separately instrumented)";report["resolved_stage"]=mplus::StageJson(stage);std::cout<<report.dump(2)<<'\n';return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
