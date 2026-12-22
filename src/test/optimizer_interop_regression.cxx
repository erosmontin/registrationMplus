#include "mplus/Config.h"
#include "mplus/PairRegistration.h"
#include "core_phantom.h"
#include <iostream>
void Require(bool ok,const char * why){if(!ok)throw std::runtime_error(why);}
mplus::Json Input(const std::string & family,const std::string & optimizer){auto j=mplus::Json::parse(R"({"threads":1,"stages":[{"transform":"rigid","levels":[{"shrink":1,"smoothing_mm":0}],"optimizer":{"type":"rsgd","iterations":1},"metric":{"mi":{"weight":0},"mse":{"weight":1,"sampling":1},"derivative_mode":"weighted_sum"}}]})");j["stages"][0]["transform"]=family;j["stages"][0]["optimizer"]["type"]=optimizer;if(family!="rigid")j["stages"][0]["optimizer"]["evaluations"]=3;return j;}
int main(){try{
 auto f=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);
 for(const std::string family:{"rigid","bspline","svf"})for(const std::string name:(family=="rigid"?std::vector<std::string>{"conjugate_gradient"}:std::vector<std::string>{"lbfgs","rsgd"})){
  auto c=mplus::ParseConfig(Input(family,name));auto round=mplus::ParseConfig(mplus::ConfigJson(c));Require(round.stages[0].kind==c.stages[0].kind,"optimizer roundtrip");mplus::PairRegistration<> reg;reg.SetFixedImage(f);reg.SetMovingImage(f);reg.SetPairSettings(c.registration);reg.AddStage(c.stages[0]);auto r=reg.Run();Require(!r.reports.empty()&&std::isfinite(r.reports.back().value),"native optimizer result");if(name=="lbfgs")Require(r.reports.back().stopCondition.find("exactly zero")!=std::string::npos,"zero-gradient LBFGS not handled");phantom::Point p;p.Fill(0);Require(r.transform->TransformPoint(p).EuclideanDistanceTo(p)<1e-8,"native identity changed");std::cout<<family<<" / "<<name<<" native execution PASS\n";
 }
 for(const std::string name:{"lbfgs","rsgd"}){auto j=Input("bspline",name);j["registration"]={{"symmetric",true},{"inverse_consistency_weight",.1}};auto c=mplus::ParseConfig(j);mplus::PairRegistration<> reg;reg.SetFixedImage(f);reg.SetMovingImage(f);reg.SetPairSettings(c.registration);reg.AddStage(c.stages[0]);auto r=reg.Run();Require(r.backward.IsNotNull(),"joint optimizer did not return pair");std::cout<<"joint B-spline / "<<name<<" PASS\n";}
 for(const std::string name:{"lbfgs","lbfgsb"}){auto j=Input("bspline",name);j["stages"][0]["metric"]["derivative_mode"]="normalized_direction";bool failed=false;try{mplus::ParseConfig(j);}catch(const std::exception &){failed=true;}Require(failed,"nonconservative gradient allowed in line search");}
 mplus::Stage lineSearch=mplus::DefaultStage(mplus::TransformKind::BSpline);mplus::ImageChannel channel;channel.name="nonconservative";channel.metric.derivativeMode=1;bool channelRejected=false;try{mplus::ValidateChannelOptimizerCompatibility(lineSearch,{channel});}catch(const std::invalid_argument & e){channelRejected=std::string(e.what()).find("normalized_direction")!=std::string::npos;}Require(channelRejected,"nonconservative channel allowed in line search");
 auto j=Input("bspline","lbfgs");j["stages"][0]["optimizer"]["bounds_mm"]={-1,1};bool bounds=false;try{mplus::ParseConfig(j);}catch(const std::exception &){bounds=true;}Require(bounds,"unsupported bounds accepted");
 std::cout<<"optimizer compatibility and native paths PASS\n";return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
