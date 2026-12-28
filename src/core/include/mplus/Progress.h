#pragma once

// Presentation only: native cached observations, never objective evaluations,
// parameter snapshots, transforms, image rendering or optimizer control.
#include "itkCommand.h"
#include "itkLBFGSBOptimizer.h"
#include "itkRegularStepGradientDescentBaseOptimizer.h"
#include "itkSingleValuedNonLinearVnlOptimizer.h"
#include <chrono>
#include <cmath>
#include <functional>
#include <iomanip>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace mplus
{
constexpr unsigned UnknownProgressIndex=std::numeric_limits<unsigned>::max();
struct ProgressEvent
{
  std::string direction="forward",stage,phase,valueScope="unavailable";
  unsigned level=UnknownProgressIndex,iteration=UnknownProgressIndex;
  double value=std::numeric_limits<double>::quiet_NaN();
};
using ProgressObserver=std::function<void(const ProgressEvent &)>;

inline void EmitProgress(const ProgressObserver & observer,const std::string & stage,
                         const std::string & phase,unsigned level=UnknownProgressIndex,
                         unsigned iteration=UnknownProgressIndex,double value=NAN,
                         const std::string & valueScope="unavailable")
{
  if(!observer)return;
  ProgressEvent event;event.stage=stage;event.phase=phase;event.level=level;
  event.iteration=iteration;event.value=value;event.valueScope=valueScope;observer(event);
}
inline ProgressObserver DirectionalProgress(ProgressObserver observer,std::string direction)
{
  if(!observer)return {};
  return [observer=std::move(observer),direction=std::move(direction)](ProgressEvent event){
    event.direction=direction;observer(event);
  };
}

class NativeProgressCommand : public itk::Command
{
public:
  using Self=NativeProgressCommand;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
  ProgressObserver observer;ProgressEvent context;
  unsigned accepted=0;
  void Execute(itk::Object * caller,const itk::EventObject & native) override
  {
    if(!observer)return;
    auto event=context;
    if(auto * optimizer=dynamic_cast<itk::SingleValuedNonLinearVnlOptimizer *>(caller))
    {
      if(typeid(native)==typeid(itk::IterationEvent) && dynamic_cast<itk::LBFGSBOptimizer *>(caller))
      {event.phase="iteration";event.iteration=++accepted;event.valueScope="accepted_state";}
      else if(typeid(native)==typeid(itk::FunctionEvaluationIterationEvent) ||
              typeid(native)==typeid(itk::FunctionAndGradientEvaluationIterationEvent))
      {event.phase="evaluation";event.valueScope="trial_evaluation";}
      else return; // Gradient-only events do not establish a matching scalar value.
      event.value=optimizer->GetCachedValue();
    }
    else if(typeid(native)==typeid(itk::IterationEvent))
    {
      event.phase="iteration";
      if(auto * optimizer=dynamic_cast<itk::RegularStepGradientDescentBaseOptimizer *>(caller))
      {
        event.iteration=++accepted;event.value=optimizer->GetValue();
        event.valueScope="before_step"; // ITK moves the parameters after this evaluation.
      }
      // Other optimizers keep unavailable counters/values rather than invoking
      // getters such as SPSA::GetValue(), which would evaluate the objective.
    }
    else return;
    observer(event);
  }
  void Execute(const itk::Object * caller,const itk::EventObject & event) override
  {Execute(const_cast<itk::Object *>(caller),event);}
};

template<class Optimizer> class ScopedProgressObserver
{
  Optimizer * optimizer;NativeProgressCommand::Pointer command;unsigned long tag=0;
public:
  ScopedProgressObserver(Optimizer * target,ProgressObserver observer,const std::string & stage,unsigned level)
    :optimizer(target)
  {
    if(!observer)return;
    command=NativeProgressCommand::New();command->observer=std::move(observer);
    command->context.stage=stage;command->context.level=level;
    tag=optimizer->AddObserver(itk::IterationEvent(),command);
  }
  ~ScopedProgressObserver(){if(command)optimizer->RemoveObserver(tag);}
  ScopedProgressObserver(const ScopedProgressObserver &)=delete;
  ScopedProgressObserver & operator=(const ScopedProgressObserver &)=delete;
};

class TextProgress
{
  using Clock=std::chrono::steady_clock;
  std::ostream & output;double interval;Clock::time_point started=Clock::now(),last=started;
  bool haveUpdate=false;
public:
  TextProgress(std::ostream & stream,double seconds=1):output(stream),interval(seconds)
  {if(!std::isfinite(seconds)||seconds<.05)throw std::invalid_argument("progress interval must be finite and >=0.05 seconds");}
  void operator()(const ProgressEvent & event)
  {
    const auto now=Clock::now();const bool update=event.phase=="iteration"||event.phase=="evaluation";
    if(update&&haveUpdate&&std::chrono::duration<double>(now-last).count()<interval)return;
    if(update){last=now;haveUpdate=true;}else haveUpdate=false;
    std::ostringstream line;line<<"[progress] direction="<<event.direction<<" stage="<<std::quoted(event.stage)
      <<" level=";
    if(event.level==UnknownProgressIndex)line<<"unavailable";else line<<event.level;
    line<<" phase="<<event.phase<<" iteration=";
    if(event.iteration==UnknownProgressIndex)line<<"unavailable";else line<<event.iteration;
    line<<" objective=";
    if(std::isfinite(event.value))line<<std::setprecision(10)<<event.value;else line<<"unavailable";
    line<<" objective_scope="<<event.valueScope<<" elapsed_s="<<std::fixed<<std::setprecision(2)
        <<std::chrono::duration<double>(now-started).count();
    output<<line.str()<<std::endl; // Flush also when stderr is redirected to a log.
  }
};
} // namespace mplus
