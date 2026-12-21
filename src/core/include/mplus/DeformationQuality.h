#pragma once
#include "mplus/TransformOps.h"
#include "itkNearestNeighborInterpolateImageFunction.h"
#include <map>
#include <vector>
namespace mplus
{
// Optional post-optimization acceptance gate. Never alters the objective or a step.
struct DeformationQualitySettings
{
  bool enabled=false,reject=true;
  double spacingMM=4,jacobianStepMM=.01,maximumFoldFraction=0;
  double boneJacobianFloor=.3,maximumBoneCompressedFraction=1,maximumBoneMeanStrain=1e30;
  std::vector<short> boneLabels{1,2};
  void Validate() const
  {
    const auto fraction=[](double x){return std::isfinite(x)&&x>=0&&x<=1;};
    if(!std::isfinite(spacingMM)||spacingMM<=0||!std::isfinite(jacobianStepMM)||jacobianStepMM<=0 ||
       !fraction(maximumFoldFraction)||!fraction(maximumBoneCompressedFraction)||
       !std::isfinite(boneJacobianFloor)||boneJacobianFloor<=0||
       !std::isfinite(maximumBoneMeanStrain)||maximumBoneMeanStrain<0 ||
       ((maximumBoneCompressedFraction<1 || maximumBoneMeanStrain<1e30) && boneLabels.empty()))
      throw std::invalid_argument("deformation_quality: invalid physical spacing or quality thresholds");
  }
};
struct QualityRegion
{
  std::size_t samples=0,nonfinite=0,folds=0,compressed=0;
  double minimumJacobian=std::numeric_limits<double>::infinity(),strainSum=0;
  double FoldFraction() const{return samples?double(folds)/samples:0;}
  double CompressedFraction() const{return samples?double(compressed)/samples:0;}
  double MeanStrain() const{return samples?strainSum/samples:0;}
};
struct DeformationQualityReport
{
  std::string direction,reason;
  bool accepted=true;
  QualityRegion domain;
  std::map<short,QualityRegion> bones;
};
inline DeformationQualityReport EvaluateDeformationQuality(const TransformType * transform,
  const itk::ImageBase<3> * reference,const DeformationQualitySettings & settings,
  const itk::Image<short,3> * labels=nullptr,const std::string & direction="forward")
{
  settings.Validate();DeformationQualityReport report;report.direction=direction;
  if(!transform||!reference)throw std::invalid_argument("deformation_quality requires transform and domain");
  if((settings.maximumBoneCompressedFraction<1 || settings.maximumBoneMeanStrain<1e30) && !labels)
    throw std::invalid_argument("deformation_quality bone thresholds require fixed-space labels for each direction");
  auto labelAt=itk::NearestNeighborInterpolateImageFunction<itk::Image<short,3>,double>::New();
  if(labels)labelAt->SetInputImage(labels);
  const auto region=reference->GetLargestPossibleRegion();
  long stride[3];for(int d=0;d<3;++d)stride[d]=std::max(1L,long(std::floor(settings.spacingMM/reference->GetSpacing()[d])));
  const auto add=[&](QualityRegion & r,double determinant,double strain){++r.samples;if(!std::isfinite(determinant)||!std::isfinite(strain)){++r.nonfinite;return;}r.minimumJacobian=std::min(r.minimumJacobian,determinant);r.folds+=determinant<=0;r.compressed+=determinant<settings.boneJacobianFloor;r.strainSum+=strain;};
  itk::Index<3> index;
  for(index[2]=region.GetIndex()[2];index[2]<=region.GetUpperIndex()[2];index[2]+=stride[2])
  for(index[1]=region.GetIndex()[1];index[1]<=region.GetUpperIndex()[1];index[1]+=stride[1])
  for(index[0]=region.GetIndex()[0];index[0]<=region.GetUpperIndex()[0];index[0]+=stride[0])
  {
    PhysicalPoint point;reference->TransformIndexToPhysicalPoint(index,point);
    double determinant=std::numeric_limits<double>::quiet_NaN(),strain=determinant;
    if(DefinedAt(transform,point))
    {
      auto f=SpatialJacobian(transform,point,settings.jacobianStepMM);determinant=vnl_det(f.GetVnlMatrix());strain=0;
      for(int a=0;a<3;++a)for(int b=0;b<3;++b){double value=a==b?-1.:0;for(int c=0;c<3;++c)value+=f[c][a]*f[c][b];strain+=value*value/4.;}
      strain=std::sqrt(strain);
    }
    add(report.domain,determinant,strain);
    if(labels)
    {
      if(!labelAt->IsInsideBuffer(point))throw std::invalid_argument("deformation_quality label image does not cover samples");
      short label=labelAt->Evaluate(point);
      if(std::find(settings.boneLabels.begin(),settings.boneLabels.end(),label)!=settings.boneLabels.end())add(report.bones[label],determinant,strain);
    }
  }
  const auto fail=[&](const std::string & why){report.accepted=false;if(!report.reason.empty())report.reason+="; ";report.reason+=why;};
  if(!report.domain.samples || report.domain.nonfinite)fail("empty/undefined/nonfinite domain samples");
  if(report.domain.FoldFraction()>settings.maximumFoldFraction)fail("domain folding fraction "+std::to_string(report.domain.FoldFraction()));
  for(const auto & [label,r]:report.bones)
  {
    if(r.nonfinite || r.CompressedFraction()>settings.maximumBoneCompressedFraction || r.MeanStrain()>settings.maximumBoneMeanStrain)
      fail("bone "+std::to_string(label)+" compression/strain threshold");
  }
  if(labels && (settings.maximumBoneCompressedFraction<1 || settings.maximumBoneMeanStrain<1e30))
    for(auto label:settings.boneLabels)if(!report.bones.count(label))fail("configured bone label "+std::to_string(label)+" was not sampled");
  return report;
}
inline void RequireDeformationQuality(const DeformationQualityReport & report)
{
  if(!report.accepted)throw std::runtime_error("deformation_quality rejected "+report.direction+": "+report.reason);
}
}
