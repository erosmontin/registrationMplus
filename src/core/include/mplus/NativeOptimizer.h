#pragma once
#include "mplus/Capabilities.h"
#include "itkLBFGSBOptimizer.h"
#include "itkLBFGSOptimizer.h"
#include "itkRegularStepGradientDescentOptimizer.h"
#include "itkGradientDescentOptimizer.h"
#include "itkAmoebaOptimizer.h"
#include "itkPowellOptimizer.h"
#include "itkFRPROptimizer.h"
#include "itkOnePlusOneEvolutionaryOptimizer.h"
#include "itkNormalVariateGenerator.h"
#include "itkSPSAOptimizer.h"
#include "itkExhaustiveOptimizer.h"
#include "itkVersorRigid3DTransformOptimizer.h"
#include "vnl/algo/vnl_amoeba.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>
#include <string>
namespace mplus
{
// ITK's SPSA otherwise shares a process-global generator. Use a private seeded
// generator without changing the algorithm or another registration's RNG state.
class SeededSPSAOptimizer : public itk::SPSAOptimizer
{
public:
 using Self=SeededSPSAOptimizer;using Superclass=itk::SPSAOptimizer;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
 void Seed(unsigned seed){m_Generator=itk::Statistics::MersenneTwisterRandomVariateGenerator::New();m_Generator->SetSeed(seed);}
};
class ReportedAmoebaOptimizer : public itk::AmoebaOptimizer
{
public:
 using Self=ReportedAmoebaOptimizer;using Superclass=itk::AmoebaOptimizer;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
 // VNL exposes evaluations, not simplex iterations. The report marks this unknown.
 unsigned GetCurrentIteration() const{return 0;}
};
class MinimumExhaustiveOptimizer : public itk::ExhaustiveOptimizer
{
public:
 using Self=MinimumExhaustiveOptimizer;using Superclass=itk::ExhaustiveOptimizer;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
 void StartOptimization() override{Superclass::StartOptimization();this->SetCurrentPosition(this->GetMinimumMetricValuePosition());}
 double GetValue() const{return this->GetMinimumMetricValue();}
 unsigned GetCurrentIteration() const{return static_cast<unsigned>(m_CurrentIteration);}
};
// Native cap/user-request text can coexist. A cap is neither failure nor convergence.
inline bool OptimizerFailed(std::string stop){
 std::transform(stop.begin(),stop.end(),stop.begin(),[](unsigned char c){return std::tolower(c);});
 const auto has=[&](const std::string & term){return stop.find(term)!=std::string::npos;};
 const std::string code="vnl termination code ";const auto at=stop.find(code);if(at!=std::string::npos){try{const int value=std::stoi(stop.substr(at+code.size()));if(value<1||value>5)return true;}catch(...){return true;}}
 for(const auto & term:{"abnormal termination","line search failed","dodgy input","failure","tolerance too small"})if(has(term))return true;
 const bool cap=has("too many iterations")||has("too many function evaluations")||has("maximum number of function evaluations");
 return !cap&&(has("failed user")||has("user requested"));
}
// The maintained VNL LBFGS routine rejects a zero search direction before
// recognizing an exactly zero initial derivative. This preflight does not change
// any tolerance or take custom optimization steps.
class CheckedLBFGSOptimizer : public itk::LBFGSOptimizer
{
 bool stopped=false;double initialValue=0;itk::SingleValuedCostFunction::Pointer objective;
public:
 using Self=CheckedLBFGSOptimizer;using Superclass=itk::LBFGSOptimizer;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
 void SetCostFunction(itk::SingleValuedCostFunction * cost) override {objective=cost;Superclass::SetCostFunction(cost);}
 void StartOptimization() override
 {stopped=false;if(!objective)throw std::invalid_argument("LBFGS requires cost function");auto p=this->GetInitialPosition();itk::Array<double> g;objective->GetValueAndDerivative(p,initialValue,g);if(!std::isfinite(initialValue)||g.Size()!=p.Size())throw std::runtime_error("LBFGS invalid initial objective/derivative");bool zero=true;for(auto v:g){if(!std::isfinite(v))throw std::runtime_error("LBFGS nonfinite initial derivative");zero=zero&&(v==0);}if(zero){stopped=true;this->SetCurrentPosition(p);this->InvokeEvent(itk::StartEvent());this->InvokeEvent(itk::EndEvent());return;}Superclass::StartOptimization();}
 unsigned GetCurrentIteration() const {auto * self=const_cast<Self *>(this);return stopped?0:self->GetOptimizer()?self->GetOptimizer()->get_num_iterations():0;}
 double GetValue() const {return stopped?initialValue:Superclass::GetValue();}
 const std::string GetStopConditionDescription() const override {return stopped?"LBFGS: configured derivative exactly zero at initialization":Superclass::GetStopConditionDescription();}
};
// Dispatch only: algorithms and line searches are maintained ITK implementations.
class NativeOptimizer
{
 itk::LBFGSBOptimizer::Pointer bounded;CheckedLBFGSOptimizer::Pointer lbfgs;itk::RegularStepGradientDescentOptimizer::Pointer rsgd;
public:
 template<class Settings> explicit NativeOptimizer(const Settings & b,unsigned n)
 {
  if(b.type==NonrigidOptimizer::LBFGSB){bounded=itk::LBFGSBOptimizer::New();bounded->MinimizeOn();itk::LBFGSBOptimizer::BoundSelectionType selection(n);selection.Fill(b.bound);itk::LBFGSBOptimizer::BoundValueType lower(n),upper(n);lower.Fill(b.lowerBound);upper.Fill(b.upperBound);bounded->SetBoundSelection(selection);bounded->SetLowerBound(lower);bounded->SetUpperBound(upper);bounded->SetCostFunctionConvergenceFactor(b.costFunctionConvergenceFactor);bounded->SetProjectedGradientTolerance(b.projectedGradientTolerance);bounded->SetMaximumNumberOfIterations(b.iterations);bounded->SetMaximumNumberOfEvaluations(b.evaluations);bounded->SetMaximumNumberOfCorrections(b.corrections);}
  else if(b.type==NonrigidOptimizer::LBFGS){if(b.bound)throw std::invalid_argument("lbfgs cannot enforce nonrigid bounds");lbfgs=CheckedLBFGSOptimizer::New();lbfgs->MinimizeOn();lbfgs->SetMaximumNumberOfFunctionEvaluations(b.evaluations);lbfgs->SetGradientConvergenceTolerance(b.projectedGradientTolerance);lbfgs->SetLineSearchAccuracy(b.lineSearchAccuracy);lbfgs->SetDefaultStepLength(b.defaultStepLength);}
  else{if(b.bound)throw std::invalid_argument("rsgd cannot enforce nonrigid bounds");rsgd=itk::RegularStepGradientDescentOptimizer::New();rsgd->MinimizeOn();rsgd->SetNumberOfIterations(std::min(b.iterations,b.evaluations));rsgd->SetMinimumStepLength(b.minimumStep);rsgd->SetMaximumStepLength(b.maximumStep);rsgd->SetRelaxationFactor(b.relaxation);rsgd->SetGradientMagnitudeTolerance(b.projectedGradientTolerance);}
 }
 template<class Callback> void Visit(Callback callback) const {if(bounded)callback(bounded.GetPointer());else if(lbfgs)callback(lbfgs.GetPointer());else callback(rsgd.GetPointer());}
 void SetCostFunction(itk::SingleValuedCostFunction * cost){Visit([&](auto * o){o->SetCostFunction(cost);});}
 void SetInitialPosition(const itk::Array<double> & p){Visit([&](auto * o){o->SetInitialPosition(p);});}
 void SetBounds(const itk::LBFGSBOptimizer::BoundSelectionType & selection,const itk::LBFGSBOptimizer::BoundValueType & lower,const itk::LBFGSBOptimizer::BoundValueType & upper)
 {if(bounded){bounded->SetBoundSelection(selection);bounded->SetLowerBound(lower);bounded->SetUpperBound(upper);}else for(auto b:selection)if(b)throw std::invalid_argument("selected native optimizer cannot enforce joint bounds");}
 unsigned long AddObserver(const itk::EventObject & e,itk::Command * command){unsigned long tag=0;Visit([&](auto * o){tag=o->AddObserver(e,command);});return tag;}
 void RemoveObserver(unsigned long tag){Visit([&](auto * o){o->RemoveObserver(tag);});}
 void StartOptimization(){Visit([](auto * o){o->StartOptimization();});}
 itk::Array<double> GetCurrentPosition() const {itk::Array<double> p;Visit([&](auto * o){p=o->GetCurrentPosition();});return p;}
 unsigned GetCurrentIteration() const {if(lbfgs)return lbfgs->GetCurrentIteration();if(bounded)return bounded->GetCurrentIteration();return rsgd->GetCurrentIteration();}
 std::string GetStopConditionDescription() const {std::string s;Visit([&](auto * o){s=o->GetStopConditionDescription();});return s;}
};
}

#include "itkConjugateGradientOptimizer.h"
#include "vnl/algo/vnl_conjugate_gradient.h"
namespace mplus
{
// Preserve configured budgets when ImageRegistrationMethod installs a new cost
// function for each level. Search/update logic is entirely native ITK/VNL.
class ConfiguredConjugateGradient : public itk::ConjugateGradientOptimizer
{
public:
 using Self=ConfiguredConjugateGradient;using Superclass=itk::ConjugateGradientOptimizer;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
 unsigned evaluations=100;double gradientTolerance=1e-4;
 void SetCostFunction(itk::SingleValuedCostFunction * cost) override {Superclass::SetCostFunction(cost);GetOptimizer()->set_max_function_evals(evaluations);GetOptimizer()->set_g_tolerance(gradientTolerance);}
 const std::string GetStopConditionDescription() const override {auto * p=const_cast<Self *>(this)->GetOptimizer();return "ITK conjugate_gradient: VNL termination code "+std::to_string(p?p->get_failure_code():-1);}
 double GetValue() const {auto * p=const_cast<Self *>(this)->GetOptimizer();return p?p->get_end_error():0;}
};
}
