#pragma once
#include "mplus/MetricSettings.h"
#include "mplus/Regularization.h"
#include "mplus/Resolution.h"
#include "itkImageMaskSpatialObject.h"
namespace mplus
{
struct ImageChannel
{
  using Image=itk::Image<float,3>;using Labels=itk::Image<short,3>;
  std::string name,fixedPath,movingPath,fixedMaskPath,movingMaskPath,weightsPath,backwardWeightsPath,fixedLabelsPath,movingLabelsPath;
  Image::ConstPointer fixed,moving,fixedMask,movingMask,weights,backwardWeights;
  Labels::ConstPointer fixedLabels,movingLabels;
  MetricSettings metric;double weight=1;
  void Load()
  {
    const auto image=[](const std::string & path,Image::ConstPointer & data){if(!data&&!path.empty())data=ReadImage<Image>(path);};
    image(fixedPath,fixed);image(movingPath,moving);image(fixedMaskPath,fixedMask);image(movingMaskPath,movingMask);image(weightsPath,weights);image(backwardWeightsPath,backwardWeights);
    if(!fixedLabels&&!fixedLabelsPath.empty())fixedLabels=ReadImage<Labels>(fixedLabelsPath);if(!movingLabels&&!movingLabelsPath.empty())movingLabels=ReadImage<Labels>(movingLabelsPath);
    if(name.empty()||!std::isfinite(weight)||weight<0||!fixed||!moving)throw std::invalid_argument("channel requires name, fixed/moving images and nonnegative weight");
    for(const auto & image:{weights,backwardWeights})if(image)for(itk::ImageRegionConstIterator<Image> it(image,image->GetLargestPossibleRegion());!it.IsAtEnd();++it)if(!std::isfinite(it.Get())||it.Get()<0)throw std::invalid_argument("channel spatial weights must be finite nonnegative");
    metric.ValidateExecution();
    if(movingMask)for(const auto & placement:metric.backends)if(placement.second=="cuda"&&placement.first!="label"&&placement.first!="regularization")throw std::invalid_argument("explicit CUDA image components do not support a channel moving mask");
    if(weights && (metric.mi.weight||metric.ngf.weight||metric.mse.weight||metric.gd.weight||metric.nc.weight||metric.nmi.weight||metric.label.kappa))throw std::invalid_argument("spatial channel contributions require physical metrics; legacy histogram/NGF weighting is not implemented");
  }
  ImageChannel Reverse() const
  {auto c=*this;std::swap(c.fixed,c.moving);std::swap(c.fixedPath,c.movingPath);std::swap(c.fixedMask,c.movingMask);std::swap(c.fixedMaskPath,c.movingMaskPath);std::swap(c.fixedLabels,c.movingLabels);std::swap(c.fixedLabelsPath,c.movingLabelsPath);std::swap(c.weights,c.backwardWeights);std::swap(c.weightsPath,c.backwardWeightsPath);for(auto & term:c.metric.physical)if(term.kind=="landmark")std::swap(term.fixedPoints,term.movingPoints);return c;}
};
inline auto ChannelMask(const ImageChannel::Image * image)
{
  using Mask=itk::ImageMaskSpatialObject<3>;using Pixels=Mask::ImageType;auto pixels=Pixels::New();pixels->CopyInformation(image);pixels->SetRegions(image->GetLargestPossibleRegion());pixels->Allocate();
  for(std::size_t i=0;i<image->GetLargestPossibleRegion().GetNumberOfPixels();++i){const auto v=image->GetBufferPointer()[i];if(!std::isfinite(v)||v<0)throw std::invalid_argument("channel masks must be finite nonnegative");pixels->GetBufferPointer()[i]=v>0;}
  auto mask=Mask::New();mask->SetImage(pixels);mask->Update();return mask;
}
template<class TImage> void ConfigureImageChannels(RegularizedMetric<TImage> * parent,const std::vector<ImageChannel> & channels,
  const Level & level,TransformType * transform,const TransformType * upstream=nullptr,const TImage * preparedMoving=nullptr,const itk::Image<short,3> * preparedLabels=nullptr)
{
  if(channels.empty())return;
  if(const auto * composite=dynamic_cast<const itk::CompositeTransform<double,3> *>(upstream))if(!composite->GetNumberOfTransforms())upstream=nullptr;
  if constexpr(!std::is_same_v<TImage,ImageChannel::Image>)throw std::invalid_argument("additional channels currently require float3 images");
  else for(const auto & c:channels)if(c.weight>0)
  {
    auto moving=c.moving;auto movingMask=c.movingMask;auto movingLabels=c.movingLabels;
    if(upstream){moving=preparedMoving?preparedMoving:WarpImage<TImage>(moving,upstream,c.fixed);if(movingMask)movingMask=WarpLabels(movingMask.GetPointer(),upstream,c.fixed);if(movingLabels)movingLabels=preparedLabels?preparedLabels:WarpLabels(movingLabels.GetPointer(),upstream,c.fixed);}
    auto f=MakeLevelImage<TImage>(c.fixed,level),m=MakeLevelImage<TImage>(moving,level);auto child=RegularizedMetric<TImage>::New();
    auto settings=c.metric;settings.ValidateExecution();auto ngf=f->GetSpacing();for(int a=0;a<3;++a)ngf[a]=std::max(settings.ngfSpacing[a],ngf[a]);ConfigureMetric(child.GetPointer(),settings,f->GetLargestPossibleRegion().GetNumberOfPixels(),ngf);
    if(c.metric.RequiresLabels()){if(!c.fixedLabels||!movingLabels)throw std::invalid_argument("channel label term requires corresponding labels");auto fl=MakeLevelLabels<ImageChannel::Labels>(c.fixedLabels,level),ml=MakeLevelLabels<ImageChannel::Labels>(movingLabels,level);ConfigureLabelMetric(child.GetPointer(),c.metric.label,f->GetLargestPossibleRegion().GetNumberOfPixels(),fl.GetPointer(),ml.GetPointer());}
    child->SetFixedImage(f);child->SetMovingImage(m);child->SetFixedImageRegion(f->GetBufferedRegion());child->SetTransform(transform);child->SetInterpolator(itk::LinearInterpolateImageFunction<TImage,double>::New());child->SetSpatialContributions(c.fixedMask,c.weights,c.movingMask);child->SetLandmarkUpstream(upstream);if(upstream&&std::any_of(c.metric.physical.begin(),c.metric.physical.end(),[](const auto & s){return s.Enabled()&&s.kind!="landmark";}))child->SetPhysicalMovingImage(MakeLevelImage<TImage>(c.moving,level),upstream);
    if(c.fixedMask)child->SetFixedImageMask(ChannelMask(c.fixedMask));if(movingMask)child->SetMovingImageMask(ChannelMask(movingMask));child->Initialize();parent->AddChannel(c.name,c.weight,child);
  }
}
// Prepared once per level, before optimizer trials. Children share the exact
// native transform parameters; their regularizers remain disabled.
template<class TImage> void ConfigureScaleChannels(RegularizedMetric<TImage> * parent,const ResolutionStrategy & settings,
  const Level & outer,const TImage * fixed,const TImage * moving,const itk::Image<short,3> * fixedLabels,
  const itk::Image<short,3> * movingLabels,const MetricSettings & metric,TransformType * transform,const TransformType * upstream=nullptr,const TImage * preparedMoving=nullptr,const itk::Image<short,3> * preparedLabels=nullptr){
  if(!settings.Simultaneous())return;
  if constexpr(!std::is_same_v<TImage,ImageChannel::Image>)throw std::invalid_argument("simultaneous scales require float3 images");
  else for(unsigned i=1;i<settings.scales.size();++i){
    ImageChannel child;child.name="resolution_"+std::to_string(i);child.fixed=fixed;child.moving=moving;
    child.fixedLabels=fixedLabels;child.movingLabels=movingLabels;child.metric=metric;child.weight=settings.scales[i].weight;
    ConfigureImageChannels(parent,{child},settings.At(outer,i),transform,upstream,preparedMoving,preparedLabels);
  }
}

}
