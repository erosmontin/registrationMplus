#include "mplus/Config.h"
#include "core_phantom.h"
#include <iostream>
#include <set>

void Require(bool value,const char * message){if(!value)throw std::runtime_error(message);}
class Quadratic : public itk::SingleValuedCostFunction
{
public:
  using Self=Quadratic;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
  mutable unsigned values=0,derivatives=0;
  unsigned GetNumberOfParameters() const override{return 3;}
  MeasureType GetValue(const ParametersType & p) const override
  {++values;double v=0;for(double x:p)v+=x*x;return v;}
  void GetDerivative(const ParametersType & p,DerivativeType & g) const override
  {++derivatives;g.SetSize(3);for(unsigned i=0;i<3;++i)g[i]=2*p[i];}
};

int main(){try{
  itk::MultiThreaderBase::SetGlobalDefaultNumberOfThreads(1);
  for(auto type:{mplus::NonrigidOptimizer::LBFGSB,mplus::NonrigidOptimizer::LBFGS}){
    unsigned valueCalls=0,derivativeCalls=0,events=0;itk::Array<double> reference;
    for(bool enabled:{false,true}){
      auto objective=Quadratic::New();mplus::BSplineSettings settings;settings.type=type;
      settings.iterations=4;settings.evaluations=12;settings.bound=0;
      mplus::NativeOptimizer optimizer(settings,3);optimizer.SetCostFunction(objective);
      itk::Array<double> initial(3);initial.Fill(.8);optimizer.SetInitialPosition(initial);
      mplus::ProgressObserver observer;if(enabled)observer=[&](const mplus::ProgressEvent & e){
        ++events;Require(std::isfinite(e.value),"native cached value unavailable");
        if(e.phase=="evaluation")Require(e.iteration==mplus::UnknownProgressIndex,"trial falsely counted as accepted iteration");
      };
      {mplus::ScopedProgressObserver<mplus::NativeOptimizer> progress(&optimizer,observer,"quadratic",0);optimizer.StartOptimization();}
      if(!enabled){valueCalls=objective->values;derivativeCalls=objective->derivatives;reference=optimizer.GetCurrentPosition();}
      else{
        Require(valueCalls==objective->values&&derivativeCalls==objective->derivatives,"progress added objective/gradient calls");
        for(unsigned i=0;i<3;++i)Require(reference[i]==optimizer.GetCurrentPosition()[i],"progress changed native optimizer result");
      }
    }
    Require(events>0,"native optimizer did not emit progress");
  }
  auto f=phantom::Sample<phantom::ImageType>(8,4,phantom::Identity,phantom::Intensity);
  auto m=phantom::Sample<phantom::ImageType>(8,4,[](auto p){p[0]+=.3;return p;},phantom::Intensity);
  using Pair=mplus::PairRegistration<>;
  for(auto type:{mplus::TransformKind::Rigid,mplus::TransformKind::BSpline,mplus::TransformKind::SVF}){
    const bool joint=type!=mplus::TransformKind::Rigid;
    auto stage=mplus::DefaultStage(type);
    stage.name="progress_fixture";stage.initializer=mplus::Initializer::Identity;
    stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.threads=1;
    stage.linear.iterations=3;stage.linear.gradientTolerance=1e-12;
    stage.bspline.type=mplus::NonrigidOptimizer::RSGD;stage.bspline.iterations=1;stage.bspline.evaluations=2;
    stage.bspline.gridSpacingMM=24;stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;
    stage.svf.squaringSteps=2;stage.levels=joint?std::vector<mplus::Level>{{1,0}}:std::vector<mplus::Level>{{2,0},{1,0}};
    mplus::PairSettings policy;policy.symmetric=joint;policy.bidirectional=!joint;
    policy.inverseConsistencyWeight=joint?.1:0;
    std::set<std::string> directions;unsigned levels=0,iterations=0;bool returned=false;
    Pair::Result baseline;
    for(bool enabled:{false,true}){
      Pair registration;registration.SetFixedImage(f);registration.SetMovingImage(joint?f:m);
      registration.SetPairSettings(policy);registration.AddStage(stage);
      if(enabled)registration.SetProgressObserver([&](const mplus::ProgressEvent & e){
        Require(!returned,"progress delayed until registration returned");directions.insert(e.direction);
        if(e.phase=="level_start")++levels;
        if(e.phase=="iteration")++iterations;
      });
      auto result=registration.Run();
      if(!enabled){baseline=result;continue;}
      returned=true;
      for(bool reverse:{false,true}){
        const auto & a=reverse?baseline.backwardReports:baseline.reports;
        const auto & b=reverse?result.backwardReports:result.reports;
        Require(a.size()==b.size(),"progress changed level reports");
        for(unsigned i=0;i<a.size();++i)Require(a[i].evaluations==b[i].evaluations&&a[i].iterations==b[i].iterations&&a[i].value==b[i].value&&a[i].stopCondition==b[i].stopCondition,"progress changed objective, evaluations or termination");
        const mplus::TransformType * original=reverse?baseline.backward.GetPointer():baseline.transform.GetPointer();
        const mplus::TransformType * observed=reverse?result.backward.GetPointer():result.transform.GetPointer();
        for(const auto & p:mplus::ConvergenceProbes(f.GetPointer(),27))Require(original->TransformPoint(p).EuclideanDistanceTo(observed->TransformPoint(p))==0,"progress changed physical mapping");
      }
    }
    if(joint)Require(directions==std::set<std::string>{"joint"}&&levels==1,"joint progress not forwarded");
    else Require(directions==std::set<std::string>{"forward","backward"}&&levels==4&&iterations>0,"independent directional/level/iteration progress missing");
  }
  std::ostringstream output;mplus::TextProgress text(output,60);
  mplus::ProgressEvent e;e.stage="quoted \"stage\"";e.phase="iteration";
  for(unsigned i=0;i<100;++i)text(e);
  auto contents=output.str();Require(std::count(contents.begin(),contents.end(),'\n')==1,"progress not rate limited");
  e.phase="level_end";text(e);Require(output.str().find("objective=unavailable")!=std::string::npos,"unknown objective misreported");
  std::cout<<"Live progress preserves native calls, values, stops and both physical maps; paired/joint/SVF dispatch and throttling PASS\n";
  return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
