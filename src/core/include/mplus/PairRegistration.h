#pragma once
#include "mplus/Registration.h"
#include "mplus/TransformOps.h"
namespace mplus
{
struct PairSettings
{
  bool bidirectional=false,computeInverse=false;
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
    if(settings.bidirectional && settings.backwardStages.empty())
      for(const auto & s:Base::GetStages())
        if(s.regularization.Enabled() && ((forwardWeights && !backwardWeights) || (forwardLabels && !backwardLabels)))
          throw std::invalid_argument("bidirectional regularization requires separate backward-space priors");
    Result out; static_cast<typename Base::Result &>(out)=Base::Run();
    if(settings.computeInverse)
    {
      const auto inverse=InvertTransform(out.transform,fixed,moving,settings.inversion);
      out.inverse=inverse.transform; out.inversion=inverse.report;
      // Report rejection without substituting independent backward registration.
    }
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
      const auto & stages=settings.backwardStages.empty() ? Base::GetStages() : settings.backwardStages;
      for(const auto & s:stages)
      {
        if(settings.backwardStages.empty() && s.regularization.Enabled() &&
           (!s.regularization.weightImage.empty() || !s.regularization.labelImage.empty()))
          throw std::invalid_argument("bidirectional registration requires backward_stages with moving-space prior paths");
        reverse.AddStage(s);
      }
      auto r=reverse.Run();out.backward=r.transform;out.backwardReports=r.reports;
      out.backwardKind="independently_optimized";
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
