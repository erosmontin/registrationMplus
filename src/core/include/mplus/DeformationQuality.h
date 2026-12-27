#pragma once
#include "mplus/TransformOps.h"
#include "mplus/ROIQuality.h"
#include "itkNearestNeighborInterpolateImageFunction.h"
#include <map>
#include <vector>
namespace mplus
{
// Optional post-optimization acceptance gate. Never alters the objective or a step.
struct DeformationQualitySettings
{
  bool enabled=false,reject=true,rollback=false,rejectOptimizerFailures=false,preserveROIQuality=false,continueAfterRejection=false;
  std::string checkpointScope="pipeline";
  // Used by preserveROIQuality. Negative: compare the mean ROI score exactly (historical).
  // Otherwise every label may lose at most this much score against the best checkpoint.
  double roiQualityTolerance=-1;
  std::map<short,TissueQualityCriteria> tissues;
  double minimumJacobian=-1e30,maximumMeanStrain=1e30,minimumMappedFraction=0;
  double spacingMM=4,jacobianStepMM=.01,maximumFoldFraction=0;
  double boneJacobianFloor=.3,maximumBoneCompressedFraction=1,maximumBoneMeanStrain=1e30;
  std::vector<short> boneLabels{1,2};
  void Validate() const
  {
    if(checkpointScope!="pipeline"&&checkpointScope!="stage_pairs")throw std::invalid_argument("checkpoint_scope must be pipeline or stage_pairs");
    if(checkpointScope=="stage_pairs"&&!rollback)throw std::invalid_argument("checkpoint_scope stage_pairs requires quality rollback");
    for(const auto & [label,t]:tissues){if(label==0)throw std::invalid_argument("quality tissue label must be nonzero");t.Validate();}
    if(!std::isfinite(roiQualityTolerance))throw std::invalid_argument("roi_quality_tolerance must be finite");
    if(preserveROIQuality&&(!rollback||tissues.empty()))throw std::invalid_argument("preserve_roi_quality requires rollback and explicit tissue criteria");
    if(continueAfterRejection && !rollback)throw std::invalid_argument("continue_after_rejection requires quality rollback");
    if(rollback && (!enabled || !reject))throw std::invalid_argument("quality rollback requires enabled/reject true");
    if(!std::isfinite(minimumJacobian)||!std::isfinite(maximumMeanStrain)||maximumMeanStrain<0)throw std::invalid_argument("invalid global Jacobian/strain criterion");
    const auto fraction=[](double x){return std::isfinite(x)&&x>=0&&x<=1;};
    if(!fraction(minimumMappedFraction))throw std::invalid_argument("invalid minimum_mapped_fraction");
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
  std::string direction,reason,checkpoint;
  std::size_t mappingSamples=0,mappingInside=0;
  bool accepted=true;
  QualityRegion domain;
  std::map<short,QualityRegion> bones,tissueDeformation;
  std::map<short,ROIQualityReport> roi;
};
inline double AnatomicalQualityScore(const std::vector<DeformationQualityReport> & reports){
 double score=0;std::size_t count=0;for(const auto & q:reports)for(const auto & entry:q.roi){const auto & r=entry.second;if(!r.defined)return -std::numeric_limits<double>::infinity();score+=r.dice-.005*r.assdMM-.001*r.hd95MM;++count;}return count?score/count:-std::numeric_limits<double>::infinity();
}
inline bool ROIQualityRegressed(const std::vector<DeformationQualityReport> & current,
  const std::vector<DeformationQualityReport> & accepted,double tolerance)
{
  if(tolerance<0)return AnatomicalQualityScore(current)+1e-6<AnatomicalQualityScore(accepted);
  const auto score=[](const ROIQualityReport & r){return r.defined?r.dice-.005*r.assdMM-.001*r.hd95MM:-std::numeric_limits<double>::infinity();};
  for(const auto & before:accepted)
    for(const auto & after:current)
      if(before.direction==after.direction)
        for(const auto & [label,r]:before.roi)
        {
          const auto it=after.roi.find(label);
          if(r.defined&&(it==after.roi.end()||score(it->second)+tolerance<score(r)))return true;
        }
  return false;
}
inline DeformationQualityReport EvaluateDeformationQuality(const TransformType * transform,
  const itk::ImageBase<3> * reference,const DeformationQualitySettings & settings,
  const itk::Image<short,3> * labels=nullptr,const std::string & direction="forward",const QualityLabels * movingLabels=nullptr,const itk::ImageBase<3> * movingDomain=nullptr)
{
  if(settings.minimumMappedFraction>0&&!movingDomain)throw std::invalid_argument("mapped coverage criterion requires moving image domain");
  settings.Validate();DeformationQualityReport report;report.direction=direction;
  if(!transform||!reference)throw std::invalid_argument("deformation_quality requires transform and domain");
  if((settings.maximumBoneCompressedFraction<1 || settings.maximumBoneMeanStrain<1e30) && !labels)
    throw std::invalid_argument("deformation_quality bone thresholds require fixed-space labels for each direction");
  report.roi=EvaluateROIs(transform,reference,labels,movingLabels,settings.tissues);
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
    if(settings.minimumMappedFraction>0 && (!labels||(labelAt->IsInsideBuffer(point)&&labelAt->Evaluate(point)!=0)))
    {++report.mappingSamples;if(DefinedAt(transform,point)){const auto mapped=transform->TransformPoint(point);itk::ContinuousIndex<double,3> q;movingDomain->TransformPhysicalPointToContinuousIndex(mapped,q);const auto r=movingDomain->GetLargestPossibleRegion();bool inside=true;for(int a=0;a<3;++a)inside=inside&&std::isfinite(q[a])&&q[a]>=r.GetIndex()[a]-1e-8&&q[a]<=r.GetUpperIndex()[a]+1e-8;report.mappingInside+=inside;}}

    if(labels)
    {
      if(!labelAt->IsInsideBuffer(point))throw std::invalid_argument("deformation_quality label image does not cover samples");
      short label=labelAt->Evaluate(point);
      if(settings.tissues.count(label))add(report.tissueDeformation[label],determinant,strain);
      if(std::find(settings.boneLabels.begin(),settings.boneLabels.end(),label)!=settings.boneLabels.end())add(report.bones[label],determinant,strain);
    }
  }
  const auto fail=[&](const std::string & why){report.accepted=false;if(!report.reason.empty())report.reason+="; ";report.reason+=why;};
  if(settings.minimumMappedFraction>0 && (!report.mappingSamples||double(report.mappingInside)/report.mappingSamples<settings.minimumMappedFraction))fail("mapped image/foreground coverage threshold");
  if(!report.domain.samples || report.domain.nonfinite)fail("empty/undefined/nonfinite domain samples");
  if(report.domain.minimumJacobian<settings.minimumJacobian || report.domain.MeanStrain()>settings.maximumMeanStrain)fail("domain Jacobian/strain threshold");
  if(report.domain.FoldFraction()>settings.maximumFoldFraction)fail("domain folding fraction "+std::to_string(report.domain.FoldFraction()));
  for(const auto & [label,r]:report.bones)
  {
    if(r.nonfinite || r.CompressedFraction()>settings.maximumBoneCompressedFraction || r.MeanStrain()>settings.maximumBoneMeanStrain)
      fail("bone "+std::to_string(label)+" compression/strain threshold");
  }
  if(labels && (settings.maximumBoneCompressedFraction<1 || settings.maximumBoneMeanStrain<1e30))
    for(auto label:settings.boneLabels)if(!report.bones.count(label))fail("configured bone label "+std::to_string(label)+" was not sampled");
  for(const auto & [label,c]:settings.tissues)
  {
    const auto & r=report.roi.at(label);const auto it=report.tissueDeformation.find(label);
    if(!r.defined || r.dice<c.minimumDice || r.hd95MM>c.maximumHD95MM || r.assdMM>c.maximumASSDMM ||
       r.volumeRatio<c.minimumVolumeRatio || r.volumeRatio>c.maximumVolumeRatio || r.shapeChange>c.maximumShapeChange)
      fail("tissue "+std::to_string(label)+" overlap/surface/volume/shape criterion");
    if(it==report.tissueDeformation.end() || it->second.nonfinite || it->second.minimumJacobian<c.minimumJacobian ||
       it->second.FoldFraction()>c.maximumFoldFraction || it->second.MeanStrain()>c.maximumMeanStrain)
      fail("tissue "+std::to_string(label)+" missing samples/Jacobian/strain criterion");
  }
  return report;
}
inline void RequireDeformationQuality(const DeformationQualityReport & report)
{
  if(!report.accepted)throw std::runtime_error("deformation_quality rejected "+report.direction+": "+report.reason);
}
}
