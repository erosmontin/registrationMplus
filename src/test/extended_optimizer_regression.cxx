#include "mplus/Config.h"
#include "flow_phantom.h"
#include <iostream>
void Require(bool ok,const char * why){if(!ok)throw std::runtime_error(why);}
class Quadratic : public itk::SingleValuedCostFunction {
public:
 using Self=Quadratic;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
 unsigned GetNumberOfParameters() const override{return 1;}
 double GetValue(const ParametersType & p) const override{return p[0]*p[0];}
 void GetDerivative(const ParametersType & p,DerivativeType & d) const override{d.SetSize(1);d[0]=2*p[0];}
};
int main(){try{
  auto exhaustive=mplus::MinimumExhaustiveOptimizer::New();auto cost=Quadratic::New();exhaustive->SetCostFunction(cost);
  itk::Array<double> origin(1),scales(1);origin.Fill(0);scales.Fill(1);itk::ExhaustiveOptimizer::StepsType steps(1);steps.Fill(1);
  exhaustive->SetInitialPosition(origin);exhaustive->SetScales(scales);exhaustive->SetNumberOfSteps(steps);exhaustive->StartOptimization();
  Require(exhaustive->GetCurrentPosition()[0]==0&&exhaustive->GetValue()==0,"exhaustive returned last visited point instead of minimum");
  auto fixed=flow_phantom::Image(true),moving=flow_phantom::Image(false);
  for(const auto & name:{"gradient_descent","amoeba","powell","frpr","one_plus_one","spsa","exhaustive","versor_rigid"}){
    mplus::Json optimizer={{"type",name},{"iterations",3}};
    if(std::string(name)=="spsa")optimizer["minimum_iterations"]=1;
    if(std::string(name)=="exhaustive"){optimizer["iterations"]=27;optimizer["steps"]={0,0,0,1,1,1};}
    mplus::Json stage={{"name",name},{"transform","rigid"},{"initializer","identity"},{"optimizer",optimizer}};
    stage["levels"]=mplus::Json::array({{{"shrink",2},{"smoothing_mm",0}}});
    stage["metric"]={{"mi",{{"weight",0}}},{"mse",{{"weight",1},{"sampling",1}}}};
    mplus::Json request={{"threads",1}};request["stages"]=mplus::Json::array({stage});
    auto config=mplus::ParseConfig(request);
    mplus::ResolveConfig(config);
    const auto run=[&](){mplus::Registration<> registration;registration.SetFixedImage(fixed);registration.SetMovingImage(moving);registration.AddStage(config.stages[0]);return registration.Run();};
    auto result=run();Require(result.reports.size()==1&&result.reports[0].evaluations>0,"native optimizer dispatch missing");
    for(const auto & p:mplus::ConvergenceProbes(fixed.GetPointer(),8)){const auto q=result.transform->TransformPoint(p);for(unsigned a=0;a<3;++a)Require(std::isfinite(q[a]),"nonfinite optimizer mapping");}
    if(std::string(name)=="amoeba")Require(!result.reports[0].iterationCountAvailable&&!std::isfinite(result.reports[0].value),"amoeba unknown count/value fabricated");
    if(std::string(name)=="spsa")Require(!std::isfinite(result.reports[0].value),"SPSA report added objective evaluation");
    if(std::string(name)=="one_plus_one"||std::string(name)=="spsa"){auto repeat=run();for(const auto & p:mplus::ConvergenceProbes(fixed.GetPointer(),8))Require(result.transform->TransformPoint(p).EuclideanDistanceTo(repeat.transform->TransformPoint(p))<1e-12,"private seeded optimizer changed on replay");}
  }
  bool rejected=false;try{mplus::Json stage={{"transform","affine"},{"optimizer",{{"type","exhaustive"},{"steps",std::vector<unsigned>(12,10)}}}};
    auto c=mplus::ParseConfig({{"stages",mplus::Json::array({stage})}});mplus::ResolveConfig(c);}catch(const std::exception &){rejected=true;}
  Require(rejected,"exponential grid was not rejected before execution");
  std::cout<<"additional native linear optimizer dispatch, private seeds, bounded exhaustive grid and honest reports PASS; recovery not assessed\n";return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
