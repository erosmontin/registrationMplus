#pragma once
#include "mplus/Resolution.h"
#include "mplus/Transforms.h"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace mplus {
// Declarative public catalog shared by native preflight and every frontend.
// Detailed geometry/state-dependent constraints stay in the native resolver.
struct MetricCapability {
  std::string name,description,derivative,sampling;
  bool cuda=false,experimentalCuda=false,labels=false,landmarks=false,physical=false;
};
inline const std::vector<MetricCapability> & MetricCapabilities() {
  static const std::vector<MetricCapability> entries{
    {"mi","Histogram mutual information","approximate spatial stencil","fraction",true},
    {"nmi","Normalized histogram mutual information","approximate spatial stencil","fraction",true},
    {"mse","Mean squared intensity error","analytic interpolation","fraction",true},
    {"nc","Global normalized correlation","legacy or consistent interpolation","full"},
    {"ngf","Normalized physical gradient fields","discrete warp/gradient approximation","full",true,true},
    {"gd","Gradient difference; expensive numerical derivative","central finite differences","full"},
    {"label","Corresponding-label signed-distance error","distance interpolation","fraction",true,false,true},
    {"dice","Soft corresponding-label overlap","analytic interpolation","fraction",false,false,true},
    {"huber","Robust intensity error","analytic interpolation","fraction",false,false,false,false,true},
    {"charbonnier","Smooth robust intensity error","analytic interpolation","fraction",false,false,false,false,true},
    {"lncc","Local physical-patch correlation","analytic interpolation","fraction",false,false,false,false,true},
    {"mind","Local self-similarity descriptors","analytic interpolation","fraction",false,false,false,false,true},
    {"ants_nc","ITK neighborhood correlation; independent RSGD only","ITK neighborhood approximation","fraction",false,false,false,false,true},
    {"joint_histogram_mi","ITK joint histogram MI; independent RSGD only","ITK PDF approximation","fraction",false,false,false,false,true},
    {"landmark","Paired physical points in millimetres","analytic transform Jacobian","points",false,false,false,true,true}};
  return entries;
}
inline const MetricCapability & MetricCapabilityFor(const std::string & name) {
  const auto & all=MetricCapabilities();const auto i=std::find_if(all.begin(),all.end(),[&](const auto & x){return x.name==name;});
  if(i==all.end())throw std::invalid_argument("unknown metric: "+name);return *i;
}
inline std::vector<std::string> MetricOptionKeys(const std::string & name){
  if(name=="landmark")return {"weight","fixed_points_mm","moving_points_mm"};
  std::vector<std::string> keys{"weight","sampling"};
  const auto append=[&](std::initializer_list<const char *> options){for(auto key:options)keys.push_back(key);};
  if(name=="huber"||name=="charbonnier")append({"delta","outside_penalty"});
  else if(name=="lncc")append({"epsilon","radius_mm","step_mm","outside_penalty"});
  else if(name=="mind")append({"epsilon","radius_mm","step_mm","descriptor_mm","outside_penalty"});
  else if(name=="ants_nc")append({"radius_voxels"});
  else if(name=="joint_histogram_mi")append({"histogram_bins"});
  return keys;
}
enum class LinearOptimizer {RSGD,ConjugateGradient,LBFGS,GradientDescent,Amoeba,Powell,FRPR,Evolutionary,SPSA,Exhaustive,VersorRigid};
enum class NonrigidOptimizer {LBFGSB,LBFGS,RSGD};
inline const std::vector<TransformKind> & TransformCapabilities(){static const std::vector<TransformKind> values{TransformKind::Rigid,TransformKind::Similarity,TransformKind::Scale,TransformKind::Affine,TransformKind::BSpline,TransformKind::SVF};return values;}
struct OptimizerCapability {
  std::string name;bool linear,nonrigid,acceptedSteps,scalarDerivative;LinearOptimizer linearType=LinearOptimizer::RSGD;NonrigidOptimizer nonrigidType=NonrigidOptimizer::RSGD;
};
inline const std::vector<OptimizerCapability> & OptimizerCapabilities() {
  static const std::vector<OptimizerCapability> entries{
    {"rsgd",true,true,true,false},{"lbfgsb",false,true,true,true,LinearOptimizer::RSGD,NonrigidOptimizer::LBFGSB},
    {"lbfgs",true,true,false,true,LinearOptimizer::LBFGS,NonrigidOptimizer::LBFGS},{"conjugate_gradient",true,false,false,true,LinearOptimizer::ConjugateGradient},
    {"gradient_descent",true,false,false,true,LinearOptimizer::GradientDescent},{"amoeba",true,false,false,true,LinearOptimizer::Amoeba},
    {"powell",true,false,false,true,LinearOptimizer::Powell},{"frpr",true,false,false,true,LinearOptimizer::FRPR},
    {"one_plus_one",true,false,false,true,LinearOptimizer::Evolutionary},{"spsa",true,false,false,true,LinearOptimizer::SPSA},
    {"exhaustive",true,false,false,true,LinearOptimizer::Exhaustive},{"versor_rigid",true,false,false,true,LinearOptimizer::VersorRigid}};
  return entries;
}
inline std::string LinearOptimizerName(LinearOptimizer value){for(const auto & x:OptimizerCapabilities())if(x.linear&&x.linearType==value)return x.name;throw std::invalid_argument("unknown linear optimizer");}
inline std::string NonrigidOptimizerName(NonrigidOptimizer value){for(const auto & x:OptimizerCapabilities())if(x.nonrigid&&x.nonrigidType==value)return x.name;throw std::invalid_argument("unknown nonrigid optimizer");}
inline NonrigidOptimizer NonrigidOptimizerFromName(const std::string & name){for(const auto & x:OptimizerCapabilities())if(x.nonrigid&&x.name==name)return x.nonrigidType;throw std::invalid_argument("unsupported nonrigid optimizer "+name);}
inline void ValidateCapabilitySelection(const std::string & transform,const std::string & optimizer,bool joint=false) {
  const bool nonrigid=transform=="bspline"||transform=="svf";
  const auto & all=OptimizerCapabilities();const auto i=std::find_if(all.begin(),all.end(),[&](const auto & x){return x.name==optimizer;});
  if(i==all.end()||!(nonrigid?i->nonrigid:i->linear))throw std::invalid_argument("optimizer "+optimizer+" does not support "+transform);
  if(optimizer=="versor_rigid"&&transform!="rigid")throw std::invalid_argument("versor_rigid requires rigid transform");
  if(joint&&!nonrigid)throw std::invalid_argument("joint optimization requires B-spline or SVF transforms");
}
inline nlohmann::ordered_json CapabilitiesJson() {
  using J=nlohmann::ordered_json;J metrics=J::array(),optimizers=J::array(),transforms=J::array();for(auto type:TransformCapabilities())transforms.push_back(ToString(type));
  for(const auto & x:MetricCapabilities())metrics.push_back({{"name",x.name},{"description",x.description},{"derivative",x.derivative},{"sampling",x.sampling},{"cuda",x.cuda},{"experimental_cuda",x.experimentalCuda},{"requires_labels",x.labels},{"requires_landmarks",x.landmarks},{"physical_term",x.physical},{"option_keys",MetricOptionKeys(x.name)}});
  for(const auto & x:OptimizerCapabilities())optimizers.push_back({{"name",x.name},{"linear",x.linear},{"nonrigid",x.nonrigid},{"accepted_steps",x.acceptedSteps},{"scalar_derivative",x.scalarDerivative}});
  return {{"schema","mplus.capabilities.v1"},{"itk","5.4.8"},{"transforms",transforms},
    {"metrics",metrics},{"optimizers",optimizers},{"simultaneous_default",ResolutionJson(ResolutionStrategy::TwoScale())},{"full_sampling","sampling=1 on each active sampled term"},{"strategies",{{"direction",{"forward","bidirectional","symmetric"}},
    {"resolution",{"sequential","simultaneous"}},{"sampling",{"random","stratified","gradient","anatomical"}},
    {"objective",{"weighted_sum","normalized_direction"}},{"backend",{"cpu","cuda","hybrid","auto"}}}},
#ifdef MPLUS_WITH_CUDA
    {"cuda_built",true},
#else
    {"cuda_built",false},
#endif
    {"limitations",{"Detailed preflight is authoritative for a complete configuration.","ROI surfaces: independent forward CPU.","Joint/SVF new accepted-step stops unsupported.","CUDA NGF experimental; excluded from automatic selection.","GPU limits are per context; history queue limits are separate."}}};
}
}
