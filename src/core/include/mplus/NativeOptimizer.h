#pragma once
#include "itkLBFGSBOptimizer.h"
#include "itkLBFGSOptimizer.h"
#include "itkRegularStepGradientDescentOptimizer.h"
#include <algorithm>
#include <stdexcept>
#include <string>
namespace mplus
{
enum class NonrigidOptimizer { LBFGSB, LBFGS, RSGD };
// Dispatch only: algorithms and line searches are maintained ITK implementations.
class NativeOptimizer
{
 itk::LBFGSBOptimizer::Pointer bounded;itk::LBFGSOptimizer::Pointer lbfgs;itk::RegularStepGradientDescentOptimizer::Pointer rsgd;
public:
 template<class Settings> explicit NativeOptimizer(const Settings & b,unsigned n)
 {
  if(b.type==NonrigidOptimizer::LBFGSB){bounded=itk::LBFGSBOptimizer::New();bounded->MinimizeOn();itk::LBFGSBOptimizer::BoundSelectionType selection(n);selection.Fill(b.bound);itk::LBFGSBOptimizer::BoundValueType lower(n),upper(n);lower.Fill(b.lowerBound);upper.Fill(b.upperBound);bounded->SetBoundSelection(selection);bounded->SetLowerBound(lower);bounded->SetUpperBound(upper);bounded->SetCostFunctionConvergenceFactor(b.costFunctionConvergenceFactor);bounded->SetProjectedGradientTolerance(b.projectedGradientTolerance);bounded->SetMaximumNumberOfIterations(b.iterations);bounded->SetMaximumNumberOfEvaluations(b.evaluations);bounded->SetMaximumNumberOfCorrections(b.corrections);}
  else if(b.type==NonrigidOptimizer::LBFGS){if(b.bound)throw std::invalid_argument("lbfgs cannot enforce nonrigid bounds");lbfgs=itk::LBFGSOptimizer::New();lbfgs->MinimizeOn();lbfgs->SetMaximumNumberOfFunctionEvaluations(b.evaluations);lbfgs->SetGradientConvergenceTolerance(b.projectedGradientTolerance);lbfgs->SetLineSearchAccuracy(b.lineSearchAccuracy);lbfgs->SetDefaultStepLength(b.defaultStepLength);}
  else{if(b.bound)throw std::invalid_argument("rsgd cannot enforce nonrigid bounds");rsgd=itk::RegularStepGradientDescentOptimizer::New();rsgd->MinimizeOn();rsgd->SetNumberOfIterations(std::min(b.iterations,b.evaluations));rsgd->SetMinimumStepLength(b.minimumStep);rsgd->SetMaximumStepLength(b.maximumStep);rsgd->SetRelaxationFactor(b.relaxation);rsgd->SetGradientMagnitudeTolerance(b.projectedGradientTolerance);}
 }
 template<class Callback> void Visit(Callback callback) const {if(bounded)callback(bounded.GetPointer());else if(lbfgs)callback(lbfgs.GetPointer());else callback(rsgd.GetPointer());}
 void SetCostFunction(itk::SingleValuedCostFunction * cost){Visit([&](auto * o){o->SetCostFunction(cost);});}
 void SetInitialPosition(const itk::Array<double> & p){Visit([&](auto * o){o->SetInitialPosition(p);});}
 void SetBounds(const itk::LBFGSBOptimizer::BoundSelectionType & selection,const itk::LBFGSBOptimizer::BoundValueType & lower,const itk::LBFGSBOptimizer::BoundValueType & upper)
 {if(bounded){bounded->SetBoundSelection(selection);bounded->SetLowerBound(lower);bounded->SetUpperBound(upper);}else for(auto b:selection)if(b)throw std::invalid_argument("selected native optimizer cannot enforce joint bounds");}
 unsigned long AddObserver(const itk::EventObject & e,itk::Command * command){unsigned long tag=0;Visit([&](auto * o){tag=o->AddObserver(e,command);});return tag;}
 void StartOptimization(){Visit([](auto * o){o->StartOptimization();});}
 itk::Array<double> GetCurrentPosition() const {itk::Array<double> p;Visit([&](auto * o){p=o->GetCurrentPosition();});return p;}
 unsigned GetCurrentIteration() const {if(lbfgs)return lbfgs->GetOptimizer()?lbfgs->GetOptimizer()->get_num_iterations():0;if(bounded)return bounded->GetCurrentIteration();return rsgd->GetCurrentIteration();}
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
