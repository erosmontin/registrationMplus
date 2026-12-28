#pragma once
#include "mplus/Outputs.h"
#include <mutex>
#include <vector>
namespace mplus {
// Owned native values only: no image, optimizer or mutable transform references.
struct HistoryState {
  std::string type;
  std::vector<double> parameters,fixed;
  std::vector<HistoryState> parts;
  static std::size_t Estimate(const TransformType * t){
    std::size_t n=sizeof(HistoryState)+t->GetTransformTypeAsString().size();
    if(const auto * c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t))for(unsigned i=0;i<c->GetNumberOfTransforms();++i)n+=Estimate(c->GetNthTransformConstPointer(i));
    else n+=sizeof(double)*(t->GetParameters().Size()+t->GetFixedParameters().Size());
    return n;
  }
  static HistoryState Capture(const TransformType * t){
    HistoryState state;state.type=t->GetTransformTypeAsString();
    if(const auto * c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t))for(unsigned i=0;i<c->GetNumberOfTransforms();++i)state.parts.push_back(Capture(c->GetNthTransformConstPointer(i)));
    else{const auto & p=t->GetParameters();const auto & f=t->GetFixedParameters();state.parameters.assign(p.begin(),p.end());state.fixed.assign(f.begin(),f.end());}
    return state;
  }
  TransformType::Pointer Restore()const{
    std::lock_guard<std::recursive_mutex> lock(TransformIOMutex());
    if(type.find("CompositeTransform_")==0){auto c=itk::CompositeTransform<double,3>::New();for(const auto & p:parts)c->AddTransform(p.Restore());return c.GetPointer();}
    itk::TransformFactoryBase::RegisterDefaultTransforms();
    auto object=itk::ObjectFactoryBase::CreateInstance(type.c_str());
    auto * transform=dynamic_cast<TransformType *>(object.GetPointer());
    if(!transform)throw std::runtime_error("history native transform factory unavailable: "+type);
    TransformType::ParametersType p(parameters.size());TransformType::FixedParametersType f(fixed.size());
    std::copy(parameters.begin(),parameters.end(),p.begin());std::copy(fixed.begin(),fixed.end(),f.begin());
    transform->SetFixedParameters(f);transform->SetParametersByValue(p);
    return transform;
  }
};
}
