#pragma once
#include "mplus/Registration.h"
#include "mplus/TransformOps.h"
#include "mplus/SymmetricRegistration.h"
namespace mplus
{
struct PairSettings
{
  bool bidirectional=false,computeInverse=false,symmetric=false;
  double inverseConsistencyWeight=0,consistencySpacingMM=4;
  InversionSettings inversion;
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
    const auto & forwardStages=Base::GetStages();
    const auto & backwardStages=settings.backwardStages.empty() ? forwardStages:settings.backwardStages;
    if((settings.bidirectional || settings.symmetric) && settings.backwardStages.empty())
      for(const auto & s:forwardStages)
        if(s.regularization.Enabled() && ((forwardWeights && !backwardWeights) || (forwardLabels && !backwardLabels) ||
           !s.regularization.weightImage.empty() || !s.regularization.labelImage.empty()))
          throw std::invalid_argument("bidirectional regularization requires separate backward-space priors/stages");
    Result out;
    if(settings.symmetric)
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
      static_cast<typename Base::Result &>(out)=Base::Run();
      if(settings.bidirectional)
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
        out.backwardKind="independently_optimized";
      }
    }
    if(settings.computeInverse)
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
