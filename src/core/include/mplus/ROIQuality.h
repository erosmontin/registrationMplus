#pragma once
#include "mplus/TransformOps.h"
#include "itkBinaryContourImageFilter.h"
#include "itkSignedMaurerDistanceMapImageFilter.h"
#include "itkIdentityTransform.h"
#include "vnl/algo/vnl_symmetric_eigensystem.h"
#include <map>
namespace mplus
{
struct TissueQualityCriteria
{
  double minimumDice=0,maximumHD95MM=1e30,maximumASSDMM=1e30;
  double minimumVolumeRatio=0,maximumVolumeRatio=1e30,maximumShapeChange=1e30;
  double minimumJacobian=0,maximumFoldFraction=0,maximumMeanStrain=1e30;
  void Validate() const
  {
    for(double v:{minimumDice,maximumHD95MM,maximumASSDMM,minimumVolumeRatio,maximumVolumeRatio,maximumShapeChange,maximumFoldFraction,maximumMeanStrain})
      if(!std::isfinite(v)||v<0)throw std::invalid_argument("quality tissue criteria must be finite and nonnegative");
    if(minimumDice>1||maximumFoldFraction>1||minimumVolumeRatio>maximumVolumeRatio||!std::isfinite(minimumJacobian))throw std::invalid_argument("invalid quality tissue criteria range");
  }
};
struct ROIQualityReport
{
  std::size_t fixedVoxels=0,warpedVoxels=0,movingVoxels=0;
  double dice=0,hd95MM=0,assdMM=0,volumeRatio=0,shapeChange=0;
  bool defined=false;
};
using QualityLabels=itk::Image<short,3>;
namespace roi_quality_detail
{
struct Moments
{
  std::size_t count=0;double mean[3]{},product[3][3]{};
  void Add(const PhysicalPoint & p){++count;double delta[3];for(int a=0;a<3;++a){delta[a]=p[a]-mean[a];mean[a]+=delta[a]/count;}for(int a=0;a<3;++a)for(int b=0;b<3;++b)product[a][b]+=delta[a]*(p[b]-mean[b]);}
  std::array<double,3> Shape() const
  {
    vnl_matrix<double> covariance(3,3);double trace=0;
    for(int a=0;a<3;++a)for(int b=0;b<3;++b){double v=.5*(product[a][b]+product[b][a])/count;covariance(a,b)=v;if(a==b)trace+=v;}
    if(!(trace>0))return {{0,0,0}};
    vnl_symmetric_eigensystem<double> e(covariance);std::array<double,3> result;
    for(int a=0;a<3;++a)result[a]=e.get_eigenvalue(a)/trace;return result;
  }
};
inline double Percentile95(std::vector<double> v)
{
  const double index=.95*(v.size()-1);const auto low=std::size_t(index),high=std::size_t(std::ceil(index));
  std::nth_element(v.begin(),v.begin()+low,v.end());const double a=v[low];std::nth_element(v.begin(),v.begin()+high,v.end());return a+(v[high]-a)*(index-low);
}
inline double VoxelVolume(const itk::ImageBase<3> * image)
{double volume=std::abs(vnl_det(image->GetDirection().GetVnlMatrix()));for(double s:image->GetSpacing())volume*=s;return volume;}
}
// Per-level cache; inputs and physical reference are immutable during an attempt.
struct ROIQualityCache {
  using Mask=itk::Image<unsigned char,3>;using Distance=itk::Image<float,3>;
  const itk::ImageBase<3> * reference=nullptr;
  const QualityLabels * fixed=nullptr,*moving=nullptr;
  QualityLabels::Pointer fixedWarp;
  std::map<short,roi_quality_detail::Moments> original;
  std::map<short,Mask::Pointer> contours;
  std::map<short,Distance::Pointer> distances;
};
inline std::map<short,ROIQualityReport> EvaluateROIs(const TransformType * transform,const itk::ImageBase<3> * reference,
  const QualityLabels * fixed,const QualityLabels * moving,const std::map<short,TissueQualityCriteria> & tissues,ROIQualityCache * cache=nullptr)
{
  std::map<short,ROIQualityReport> reports;if(tissues.empty())return reports;
  if(!fixed||!moving)throw std::invalid_argument("ROI quality requires corresponding fixed and moving labels");
  if(cache&&cache->reference&&(cache->reference!=reference||cache->fixed!=fixed||cache->moving!=moving))throw std::invalid_argument("ROI observation cache input/reference changed");
  auto identity=itk::IdentityTransform<double,3>::New();
  QualityLabels::Pointer f=cache&&cache->fixedWarp?cache->fixedWarp:WarpLabels(fixed,identity,reference);
  auto w=WarpLabels(moving,transform,reference);
  if(cache){cache->reference=reference;cache->fixed=fixed;cache->moving=moving;cache->fixedWarp=f;}
  using Mask=itk::Image<unsigned char,3>;using Distance=itk::Image<float,3>;
  for(const auto & [label,criteria]:tissues)
  {
    ROIQualityReport r;roi_quality_detail::Moments original,warped;
    auto fm=MapLike<Mask>(reference),wm=MapLike<Mask>(reference);std::size_t intersection=0;
    if(cache&&cache->original.count(label))original=cache->original.at(label);
    else {for(itk::ImageRegionConstIteratorWithIndex<QualityLabels> it(moving,moving->GetLargestPossibleRegion());!it.IsAtEnd();++it)
      if(it.Get()==label){PhysicalPoint p;moving->TransformIndexToPhysicalPoint(it.GetIndex(),p);original.Add(p);}
      if(cache)cache->original[label]=original;}
    const auto n=f->GetLargestPossibleRegion().GetNumberOfPixels();
    for(std::size_t i=0;i<n;++i)
    {
      bool a=f->GetBufferPointer()[i]==label,b=w->GetBufferPointer()[i]==label;
      fm->GetBufferPointer()[i]=a;wm->GetBufferPointer()[i]=b;r.fixedVoxels+=a;r.warpedVoxels+=b;intersection+=a&&b;
      if(b){PhysicalPoint p;w->TransformIndexToPhysicalPoint(w->ComputeIndex(i),p);warped.Add(p);}
    }
    r.movingVoxels=original.count;
    if(!r.fixedVoxels||!r.warpedVoxels||!original.count){reports[label]=r;continue;}
    r.dice=2.*intersection/(r.fixedVoxels+r.warpedVoxels);
    r.volumeRatio=r.warpedVoxels*roi_quality_detail::VoxelVolume(reference)/(original.count*roi_quality_detail::VoxelVolume(moving));
    const auto os=original.Shape(),ws=warped.Shape();double norm=0,delta=0;
    for(int a=0;a<3;++a){norm+=os[a]*os[a];delta+=(os[a]-ws[a])*(os[a]-ws[a]);}
    if(!(norm>0)){reports[label]=r;continue;}r.shapeChange=std::sqrt(delta/norm);
    using Contour=itk::BinaryContourImageFilter<Mask,Mask>;auto fc=Contour::New(),wc=Contour::New();
    fc->SetInput(fm);wc->SetInput(wm);fc->SetForegroundValue(1);wc->SetForegroundValue(1);wc->Update();
    Mask::Pointer fixedContour;
    if(cache&&cache->contours.count(label))fixedContour=cache->contours.at(label);
    else{fc->Update();fixedContour=fc->GetOutput();fixedContour->DisconnectPipeline();if(cache)cache->contours[label]=fixedContour;}
    using Map=itk::SignedMaurerDistanceMapImageFilter<Mask,Distance>;auto fd=Map::New(),wd=Map::New();
    fd->SetInput(fixedContour);wd->SetInput(wc->GetOutput());wd->SetSquaredDistance(false);wd->SetUseImageSpacing(true);wd->Update();
    Distance::Pointer fixedDistance;
    if(cache&&cache->distances.count(label))fixedDistance=cache->distances.at(label);
    else{fd->SetSquaredDistance(false);fd->SetUseImageSpacing(true);fd->Update();fixedDistance=fd->GetOutput();fixedDistance->DisconnectPipeline();if(cache)cache->distances[label]=fixedDistance;}
    std::vector<double> a,b;double sum=0;
    for(std::size_t i=0;i<n;++i){if(fixedContour->GetBufferPointer()[i]){double d=std::abs(wd->GetOutput()->GetBufferPointer()[i]);b.push_back(d);sum+=d;}if(wc->GetOutput()->GetBufferPointer()[i]){double d=std::abs(fixedDistance->GetBufferPointer()[i]);a.push_back(d);sum+=d;}}
    if(!a.empty()&&!b.empty()){r.hd95MM=std::max(roi_quality_detail::Percentile95(a),roi_quality_detail::Percentile95(b));r.assdMM=sum/(a.size()+b.size());r.defined=std::isfinite(r.hd95MM)&&std::isfinite(r.assdMM)&&std::isfinite(r.shapeChange)&&std::isfinite(r.volumeRatio);}
    reports[label]=r;
  }
  return reports;
}
}
