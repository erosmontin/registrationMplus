#pragma once
#include "mplus/Registration.h"
#include "mplus/DeformationQuality.h"
#include "mplus/TransformOps.h"
#include "mplus/SymmetricRegistration.h"
#include "mplus/SVFRegistration.h"
namespace mplus
{
struct PairSettings
{
  bool bidirectional=false,computeInverse=false,symmetric=false;
  double inverseConsistencyWeight=0,consistencySpacingMM=4;
  InversionSettings inversion;
  DeformationQualitySettings quality;
  std::vector<Stage> backwardStages;
};
// Existing Registration remains the unidirectional implementation and default.
template<class TImage=itk::Image<float,3>>
class PairRegistration : public Registration<TImage>
{
  using Base=Registration<TImage>;
public:
  using LabelImageType=typename Base::LabelImageType;
  struct Result : Base::Result
  {
    TransformType::Pointer backward,inverse;
    DoubleField::Pointer velocity,backwardVelocity;
    std::vector<FlowArtifacts> flows;
    std::vector<DeformationQualityReport> quality;
    std::vector<LevelReport> backwardReports;
    InversionReport inversion;
    std::vector<ConsistencyReport> consistency;
    std::string backwardKind="not_requested";
  };
  void SetPairSettings(const PairSettings & s) { settings=s; }
  void SetFixedImage(const TImage * x) { fixed=x; Base::SetFixedImage(x); }
  void SetMovingImage(const TImage * x) { moving=x; Base::SetMovingImage(x); }
  void SetFixedLabels(const LabelImageType * x) { fixedLabels=x; Base::SetFixedLabels(x); }
  void SetMovingLabels(const LabelImageType * x) { movingLabels=x; Base::SetMovingLabels(x); }
  void SetInitialTransform(const TransformType * x) { initial=x; Base::SetInitialTransform(x); }
  void SetInitialLinearTransform(const LinearTransform * x) { SetInitialTransform(x); }
  void SetInitialLandmarks(const std::vector<PointType> & f,const std::vector<PointType> & m)
  { fp=f;mp=m;Base::SetInitialLandmarks(f,m); }
  void SetBackwardRegularizationWeights(const BSplineRegularizer::WeightImage * x) { backwardWeights=x; }
  void SetBackwardRegularizationLabels(const BSplineRegularizer::LabelImage * x) { backwardLabels=x; }
  void SetRegularizationWeights(const BSplineRegularizer::WeightImage * x) { forwardWeights=x;Base::SetRegularizationWeights(x); }
  void SetRegularizationLabels(const BSplineRegularizer::LabelImage * x) { forwardLabels=x;Base::SetRegularizationLabels(x); }
  Result Run() const
  {
    if(!std::isfinite(settings.inverseConsistencyWeight) || settings.inverseConsistencyWeight<0 ||
       !std::isfinite(settings.consistencySpacingMM) || settings.consistencySpacingMM<=0 ||
       (!settings.symmetric && settings.inverseConsistencyWeight!=0))
      throw std::invalid_argument("inverse consistency requires symmetric registration and valid weight/spacing");
    settings.quality.Validate();
    const auto & forwardStages=Base::GetStages();
    const auto & backwardStages=settings.backwardStages.empty() ? forwardStages:settings.backwardStages;
    if((settings.bidirectional || settings.symmetric) && settings.backwardStages.empty())
      for(const auto & s:forwardStages)
        if(s.regularization.Enabled() && ((forwardWeights && !backwardWeights) || (forwardLabels && !backwardLabels) ||
           !s.regularization.weightImage.empty() || !s.regularization.labelImage.empty()))
          throw std::invalid_argument("bidirectional regularization requires separate backward-space priors/stages");
    const auto hasFlow=[](const auto & plan){return std::any_of(plan.begin(),plan.end(),[](const auto & s){return s.kind==TransformKind::SVF;});};
    const bool forwardFlow=hasFlow(forwardStages),backwardFlow=hasFlow(backwardStages);
    const auto runDirection=[&](const TImage * ref,const TImage * src,const auto * rl,const auto * sl,
      const auto * weights,const auto * labels,const auto & plan,const TransformType * init,
      const auto & landmarksRef,const auto & landmarksSrc)
    {
      const auto first=std::find_if(plan.begin(),plan.end(),[](const auto & s){return s.kind==TransformKind::SVF;});
      if(first==plan.end() || first+1!=plan.end())throw std::invalid_argument("SVF must be a single final stage");
      typename Base::Result prefix;TransformType::ConstPointer upstream=init;
      if(first!=plan.begin())
      {
        Base registration;registration.SetFixedImage(ref);registration.SetMovingImage(src);registration.SetFixedLabels(rl);registration.SetMovingLabels(sl);
        registration.SetInitialTransform(init);registration.SetInitialLandmarks(landmarksRef,landmarksSrc);registration.SetRegularizationWeights(weights);registration.SetRegularizationLabels(labels);
        for(auto i=plan.begin();i!=first;++i)registration.AddStage(*i);prefix=registration.Run();upstream=prefix.transform;
      }
      else if(!landmarksRef.empty())throw std::invalid_argument("SVF landmarks require a preceding linear stage or explicit initial transform");
      TransformType::Pointer reverse;
      if(upstream){auto inverse=InvertTransform(upstream,ref,FlowGrid::Padded(src,first->svf.paddingMM).geometry.GetPointer(),settings.inversion);if(!inverse.transform)throw std::invalid_argument("SVF upstream inversion: "+inverse.report.status);reverse=inverse.transform;}
      auto result=RegisterFlow(ref,src,*first,static_cast<const Stage *>(nullptr),rl,sl,weights,labels,
        static_cast<const BSplineRegularizer::WeightImage *>(nullptr),static_cast<const BSplineRegularizer::LabelImage *>(nullptr),0.,settings.consistencySpacingMM,upstream.GetPointer(),reverse.GetPointer());
      result.forward.reports.insert(result.forward.reports.begin(),prefix.reports.begin(),prefix.reports.end());
      result.forward.fits=prefix.fits;return result;
    };
    if(settings.quality.enabled && (settings.quality.maximumBoneCompressedFraction<1 || settings.quality.maximumBoneMeanStrain<1e30))
    {
      if(!forwardLabels && !fixedLabels)throw std::invalid_argument("deformation_quality requires fixed-space bone labels");
      if((settings.bidirectional || settings.symmetric) && !backwardLabels && !movingLabels)
        throw std::invalid_argument("deformation_quality requires moving-space bone labels for the backward map");
    }
    Result out;
    if(settings.symmetric && (forwardFlow || backwardFlow))
    {
      if(forwardStages.size()!=1 || backwardStages.size()!=1 || !forwardFlow || !backwardFlow)
        throw std::invalid_argument("symmetric SVF requires one SVF stage per direction");
      if(!fp.empty())throw std::invalid_argument("symmetric SVF landmarks require an explicit initial transform");
      TransformType::Pointer reverse;
      if(initial){auto inverse=InvertTransform(initial,fixed,FlowGrid::Padded(moving,backwardStages.front().svf.paddingMM).geometry.GetPointer(),settings.inversion);if(!inverse.transform)throw std::invalid_argument("symmetric SVF upstream inversion: "+inverse.report.status);reverse=inverse.transform;}
      auto result=RegisterFlow(fixed.GetPointer(),moving.GetPointer(),forwardStages.front(),&backwardStages.front(),fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),backwardWeights.GetPointer(),backwardLabels.GetPointer(),settings.inverseConsistencyWeight,settings.consistencySpacingMM,initial.GetPointer(),reverse.GetPointer());
      static_cast<typename Base::Result &>(out)=result.forward;out.backward=result.backward.transform;out.backwardReports=result.backward.reports;
      out.inverse=result.forwardFlow.inverse;out.velocity=result.forwardFlow.velocity;out.backwardVelocity=result.backwardFlow.velocity;
      out.flows={result.forwardFlow,result.backwardFlow};out.consistency=result.consistency;out.backwardKind="symmetric_jointly_optimized";
    }
    else if(settings.symmetric)
    {
      if(forwardStages.size()!=1 || backwardStages.size()!=1)
        throw std::invalid_argument("symmetric registration currently supports one B-spline stage per direction, with multiresolution levels");
      const auto result=RegisterSymmetric(fixed.GetPointer(),moving.GetPointer(),forwardStages.front(),backwardStages.front(),
        fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),
        backwardWeights.GetPointer(),backwardLabels.GetPointer(),settings.inverseConsistencyWeight,
        settings.consistencySpacingMM,initial.GetPointer(),fp,mp);
      static_cast<typename Base::Result &>(out)=result.forward;
      out.backward=result.backward.transform;out.backwardReports=result.backward.reports;
      out.consistency=result.consistency;out.backwardKind="symmetric_jointly_optimized";
    }
    else
    {
      if(forwardFlow)
      {
        const auto result=runDirection(fixed.GetPointer(),moving.GetPointer(),fixedLabels.GetPointer(),movingLabels.GetPointer(),forwardWeights.GetPointer(),forwardLabels.GetPointer(),forwardStages,initial.GetPointer(),fp,mp);
        static_cast<typename Base::Result &>(out)=result.forward;out.velocity=result.forwardFlow.velocity;out.inverse=result.forwardFlow.inverse;out.flows.push_back(result.forwardFlow);
      }
      else static_cast<typename Base::Result &>(out)=Base::Run();
      if(settings.bidirectional)
      {
        if(backwardFlow)
        {
          TransformType::Pointer init;
          if(initial){const auto inverse=InvertTransform(initial,fixed,FlowGrid::Padded(moving,backwardStages.back().svf.paddingMM).geometry.GetPointer(),settings.inversion);if(!inverse.transform)throw std::invalid_argument("backward initialization: "+inverse.report.status);init=inverse.transform;}
          const auto result=runDirection(moving.GetPointer(),fixed.GetPointer(),movingLabels.GetPointer(),fixedLabels.GetPointer(),backwardWeights.GetPointer(),backwardLabels.GetPointer(),backwardStages,init.GetPointer(),mp,fp);
          out.backward=result.forward.transform;out.backwardReports=result.forward.reports;out.backwardVelocity=result.forwardFlow.velocity;out.flows.push_back(result.forwardFlow);
        }
        else
        {
        Base reverse; reverse.SetFixedImage(moving);reverse.SetMovingImage(fixed);
        reverse.SetFixedLabels(movingLabels);reverse.SetMovingLabels(fixedLabels);
        reverse.SetRegularizationWeights(backwardWeights);reverse.SetRegularizationLabels(backwardLabels);
        if(initial)
        {
          const auto inverse=InvertTransform(initial,fixed,moving,settings.inversion);
          if(!inverse.transform) throw std::invalid_argument("backward initialization: "+inverse.report.status);
          reverse.SetInitialTransform(inverse.transform);
        }
        if(!fp.empty()) reverse.SetInitialLandmarks(mp,fp);
        for(const auto & s:backwardStages)reverse.AddStage(s);
        auto r=reverse.Run();out.backward=r.transform;out.backwardReports=r.reports;
        }
        out.backwardKind="independently_optimized";
      }
    }
    if(settings.quality.enabled)
    {
      const auto assess=[&](const TransformType * t,const TImage * domain,const LabelImageType * labels,const std::string & direction){
        auto report=EvaluateDeformationQuality(t,domain,settings.quality,labels,direction);
        out.quality.push_back(report);if(settings.quality.reject)RequireDeformationQuality(report);
      };
      assess(out.transform,fixed,forwardLabels?forwardLabels.GetPointer():fixedLabels.GetPointer(),"forward");
      if(out.backward)assess(out.backward,moving,backwardLabels?backwardLabels.GetPointer():movingLabels.GetPointer(),"backward");
    }
    if(out.inverse && forwardFlow){out.inversion.method="integrated_negative_velocity";out.inversion.status="accepted_sampled_topology_and_round_trip";}
    if(settings.computeInverse && !out.inverse)
    {
      const auto inverse=InvertTransform(out.transform,fixed,moving,settings.inversion);
      out.inverse=inverse.transform;out.inversion=inverse.report;
    }
    return out;
  }

private:
  PairSettings settings;
  typename TImage::ConstPointer fixed,moving;
  typename LabelImageType::ConstPointer fixedLabels,movingLabels;
  TransformType::ConstPointer initial;
  BSplineRegularizer::WeightImage::ConstPointer forwardWeights,backwardWeights;
  BSplineRegularizer::LabelImage::ConstPointer forwardLabels,backwardLabels;
  std::vector<PointType> fp,mp;
};
} // namespace mplus
