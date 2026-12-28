#pragma once
#include "mplus/Capabilities.h"
#include "mplus/SVFMath.h"
#include "itkArray.h"
#include <algorithm>
#include <limits>
#include "itkSparseTransformJacobian.h"
#include "itkImageRegionConstIteratorWithIndex.h"
#include "itkANTSNeighborhoodCorrelationImageToImageMetricv4.h"
#include "itkJointHistogramMutualInformationImageToImageMetricv4.h"
#include "itkLinearInterpolateImageFunction.h"
#include <array>
#include <vector>
#include <map>
#include <cmath>
namespace mplus
{
struct PhysicalMetricSettings
{
  std::string kind="huber";
  double weight=0,derivative=0,sampling=1,delta=1,epsilon=1e-6,radiusMM=2,stepMM=2,descriptorMM=2,outside=1;
  unsigned int neighborhoodRadius=2,histogramBins=20;
  std::vector<itk::Point<double,3>> fixedPoints,movingPoints;
  bool Enabled() const {return weight!=0||derivative!=0;}
  void Validate() const
  {
    if(!MetricCapabilityFor(kind).physical)throw std::invalid_argument("unknown physical metric "+kind);
    for(double x:{weight,derivative,sampling,delta,epsilon,radiusMM,stepMM,descriptorMM,outside})if(!std::isfinite(x)||x<0)throw std::invalid_argument("physical metric settings must be finite nonnegative");
    if(sampling<=0||sampling>1||delta<=0||epsilon<=0||stepMM<=0||descriptorMM<=0||radiusMM/stepMM>4)throw std::invalid_argument("physical metric invalid sampling/scale/patch (radius/step <=4 required)");
    if(kind=="landmark"&&(fixedPoints.empty()||fixedPoints.size()!=movingPoints.size()))throw std::invalid_argument("landmark metric needs corresponding physical points");
    if(kind=="ants_nc"&&neighborhoodRadius<1)throw std::invalid_argument("ANTS neighborhood radius must be at least 1");
    if(kind=="joint_histogram_mi"&&histogramBins<5)throw std::invalid_argument("joint MI histogram bins must be at least 5");
    for(const auto * set:{&fixedPoints,&movingPoints})for(const auto & p:*set)for(double v:p)if(!std::isfinite(v))throw std::invalid_argument("nonfinite landmark");
  }
};
namespace physical_metric_detail
{
struct Pixel {double value=0;itk::Vector<double,3> gradient{};};
// Trilinear value and its actual physical derivative. Symmetric slopes at knots.
template<class Image> bool Sample(const Image * image,const itk::Point<double,3> & point,Pixel & result,bool gradient=true)
{
  auto q=image->template TransformPhysicalPointToContinuousIndex<double>(point);const auto region=image->GetBufferedRegion();const auto first=region.GetIndex(),last=region.GetUpperIndex();long lo[3];double t[3];
  for(int a=0;a<3;++a){if(q[a]<first[a]-1e-10||q[a]>last[a]+1e-10||last[a]<=first[a])return false;q[a]=std::clamp(q[a],double(first[a]),double(last[a]));lo[a]=std::min<long>(last[a]-1,std::floor(q[a]));t[a]=q[a]-lo[a];}
  result.value=0;result.gradient.Fill(0);
  for(int k=0;k<8;++k){typename Image::IndexType index;double w=1;for(int a=0;a<3;++a){bool up=(k>>a)&1;index[a]=lo[a]+up;w*=up?t[a]:1-t[a];}result.value+=w*image->GetPixel(index);}
  if(!gradient)return std::isfinite(result.value);
  itk::Vector<double,3> local;local.Fill(0);
  for(int a=0;a<3;++a){const double rounded=std::round(q[a]);bool knot=std::abs(q[a]-rounded)<1e-10;const int patterns=knot?2:1;for(int side=0;side<patterns;++side){const long lower=knot?long(rounded)-1+side:lo[a];if(lower<first[a]||lower>=last[a])continue;for(int k=0;k<8;++k){typename Image::IndexType index;double w=((k>>a)&1)?1:-1;for(int b=0;b<3;++b){bool up=(k>>b)&1;index[b]=(a==b?lower:lo[b])+up;if(a!=b)w*=up?t[b]:1-t[b];}local[a]+=w*image->GetPixel(index)/(patterns*image->GetSpacing()[a]);}}}
  for(int a=0;a<3;++a)for(int b=0;b<3;++b)result.gradient[a]+=image->GetInverseDirection()[b][a]*local[b];return std::isfinite(result.value);
}
// Match ITK linear interpolation's constant extension in its half-voxel support.
// Callers first test the maintained interpolator's IsInsideBuffer predicate.
template<class Image> bool SampleClamped(const Image * image,const itk::Point<double,3> & point,Pixel & result)
{
 auto q=image->template TransformPhysicalPointToContinuousIndex<double>(point),clamped=q;const auto r=image->GetBufferedRegion();for(int a=0;a<3;++a){if(!std::isfinite(q[a]))return false;clamped[a]=std::clamp(q[a],double(r.GetIndex()[a]),double(r.GetUpperIndex()[a]));}itk::Point<double,3> p;image->TransformContinuousIndexToPhysicalPoint(clamped,p);if(!Sample(image,p,result,true))return false;
 const auto original=result.gradient;for(int b=0;b<3;++b)if(q[b]<r.GetIndex()[b]||q[b]>r.GetUpperIndex()[b]){double local=0;for(int a=0;a<3;++a)local+=original[a]*image->GetDirection()[a][b];for(int a=0;a<3;++a)result.gradient[a]-=image->GetInverseDirection()[b][a]*local;}return true;
}
inline bool MaskInside(const itk::Image<float,3> * mask,const itk::Point<double,3> & p)
{if(!mask)return true;itk::Index<3> i;mask->TransformPhysicalPointToIndex(p,i);return mask->GetBufferedRegion().IsInside(i)&&std::isfinite(mask->GetPixel(i))&&mask->GetPixel(i)>0;}
inline void Scatter(const TransformType * transform,const itk::Point<double,3> & point,const itk::Vector<double,3> & force,itk::Array<double> & derivative)
{
  if(itk::VisitBSplineJacobian(transform,point,[&](unsigned j,unsigned component,double weight){derivative[j]+=weight*force[component];}))return;
  if(auto * sparse=dynamic_cast<const itk::SparseTransformJacobian *>(transform)){std::vector<itk::SparseTransformJacobian::Column> columns;sparse->SparseJacobian(point,columns);for(const auto & c:columns)derivative[c.index]+=c.value*force;return;}
  if(transform->GetNumberOfParameters()>32)throw std::invalid_argument("physical metrics require sparse Jacobian for high-dimensional transform");
  TransformType::JacobianType jacobian;transform->ComputeJacobianWithRespectToParameters(point,jacobian);for(unsigned j=0;j<derivative.Size();++j)for(int a=0;a<3;++a)derivative[j]+=force[a]*jacobian(a,j);
}
}
// All additional image objectives share physical sampling, interpolation and sparse
// transform derivatives. Descriptor maps are native-image features, then warped.
template<class TImage> class PhysicalMetric
{
  using Point=itk::Point<double,3>;using Pixel=physical_metric_detail::Pixel;using Feature=itk::Image<float,3>;
  using Interpolator=itk::LinearInterpolateImageFunction<TImage,double>;
  using ANTSMetric=itk::ANTSNeighborhoodCorrelationImageToImageMetricv4<TImage,TImage>;
  using JointMetric=itk::JointHistogramMutualInformationImageToImageMetricv4<TImage,TImage>;
  struct Site {Point center;double weight;double fixed=0;};
  itk::Image<float,3>::ConstPointer movingMask;std::vector<double> landmarkWeights;
  TransformType::ConstPointer upstream,imageUpstream;
  PhysicalMetricSettings settings;typename TImage::ConstPointer fixed,moving;
  std::vector<Site> sites;double mass=0;
  std::array<typename Feature::Pointer,6> fixedFeatures,movingFeatures;
  typename ANTSMetric::Pointer antsMetric;
  typename JointMetric::Pointer jointMetric;
  std::vector<itk::Vector<double,3>> Offsets() const
  {
    std::vector<itk::Vector<double,3>> offsets;
    const int r=std::floor(settings.radiusMM/settings.stepMM);
    for(int z=-r;z<=r;++z)
      for(int y=-r;y<=r;++y)
        for(int x=-r;x<=r;++x)
        {
          // Assign all components explicitly: nested initializer lists make
          // the ITK Vector std::array/copy constructors ambiguous on GCC 11.
          itk::Vector<double,3> offset;
          offset[0]=x*settings.stepMM;
          offset[1]=y*settings.stepMM;
          offset[2]=z*settings.stepMM;
          offsets.push_back(offset);
        }
    return offsets;
  }
  auto Features(const TImage * image) const
  {
    std::array<typename Feature::Pointer,6> out;for(auto & f:out){f=Feature::New();f->CopyInformation(image);f->SetRegions(image->GetLargestPossibleRegion());f->Allocate();}
    const auto offsets=Offsets();
    for(itk::ImageRegionConstIteratorWithIndex<TImage> it(image,image->GetLargestPossibleRegion());!it.IsAtEnd();++it){Point center;image->TransformIndexToPhysicalPoint(it.GetIndex(),center);double distances[6]={},variance=0,minimum=std::numeric_limits<double>::infinity();
      for(int a=0;a<6;++a){itk::Vector<double,3> shift;shift.Fill(0);shift[a/2]=(a%2?1:-1)*settings.descriptorMM;unsigned count=0;for(const auto & o:offsets){Pixel p,q;if(physical_metric_detail::Sample(image,center+o,p,false)&&physical_metric_detail::Sample(image,center+o+shift,q,false)){distances[a]+=(p.value-q.value)*(p.value-q.value);++count;}}distances[a]=count?distances[a]/count:0;variance+=distances[a]/6;minimum=std::min(minimum,distances[a]);}
      for(int a=0;a<6;++a)out[a]->SetPixel(it.GetIndex(),std::exp(-(distances[a]-minimum)/std::max(variance,settings.epsilon)));
    }return out;
  }
public:
  void ScaleWeights(double f){settings.weight*=f;settings.derivative*=f;}
  void SetLandmarkUpstream(const TransformType * t){upstream=t;}
  void SetImageUpstream(const TransformType * t){if(t&&(settings.kind=="ants_nc"||settings.kind=="joint_histogram_mi"))throw std::invalid_argument(settings.kind+" does not yet support a chained upstream image transform");imageUpstream=t;}
  bool Mapped(const TransformType * transform,const Point & point,Point & out) const
  {out=transform->TransformPoint(point);if(imageUpstream){if(!DefinedAt(imageUpstream,out))return false;out=imageUpstream->TransformPoint(out);}return true;}
  void Initialize(const TImage * f,const TImage * m,const PhysicalMetricSettings & s,
    const itk::Image<float,3> * fixedMask=nullptr,const itk::Image<float,3> * weights=nullptr,const itk::Image<float,3> * maskMoving=nullptr,double insetMM=0,
    const TransformType * transform=nullptr,unsigned int threads=1,const itk::SpatialObject<3> * fixedSpatialMask=nullptr,
    const itk::SpatialObject<3> * movingSpatialMask=nullptr)
  {
    s.Validate();settings=s;fixed=f;moving=m;movingMask=maskMoving;sites.clear();mass=0;if(!s.Enabled())return;if(!f||!m)throw std::invalid_argument("physical metric requires images");
    if(s.kind=="landmark"){landmarkWeights.clear();for(unsigned i=0;i<s.fixedPoints.size();++i){const auto & p=s.fixedPoints[i];double w=(physical_metric_detail::MaskInside(fixedMask,p)&&physical_metric_detail::MaskInside(maskMoving,s.movingPoints[i]))?1:0;if(weights){Pixel v;if(!physical_metric_detail::Sample(weights,p,v,false)||v.value<0)throw std::invalid_argument("landmark spatial weights require nonnegative covered points");w*=v.value;}landmarkWeights.push_back(w);mass+=w;}if(mass<=0)throw std::invalid_argument("no weighted landmarks");return;}
    for(const auto * image:{f,m})for(itk::ImageRegionConstIterator<TImage> it(image,image->GetLargestPossibleRegion());!it.IsAtEnd();++it)if(!std::isfinite(it.Get()))throw std::invalid_argument("physical image metrics require finite input intensities");
    if(s.kind=="ants_nc"||s.kind=="joint_histogram_mi")
    {
      if(weights)throw std::invalid_argument(s.kind+" does not support spatial contribution weights yet");
      using PointSet=typename ANTSMetric::FixedSampledPointSetType;
      auto points=PointSet::New();
      const long stride=std::max(1L,long(std::round(std::cbrt(1./s.sampling))));
      typename PointSet::PointIdentifier pointId=0;
      for(itk::ImageRegionConstIteratorWithIndex<TImage> it(f,f->GetLargestPossibleRegion());!it.IsAtEnd();++it)
      {
        bool selected=true;const auto index=it.GetIndex();const auto region=f->GetLargestPossibleRegion();
        for(int a=0;a<3;++a){const long inset=static_cast<long>(std::ceil(std::max(0.,insetMM)/f->GetSpacing()[a]));selected=selected&&index[a]>=region.GetIndex()[a]+inset&&index[a]<=region.GetUpperIndex()[a]-inset&&(index[a]-region.GetIndex()[a])%stride==0;}
        Point p;f->TransformIndexToPhysicalPoint(index,p);
        if(selected&&physical_metric_detail::MaskInside(fixedMask,p))
          points->SetPoint(pointId++,p);
      }
      if(pointId==0)throw std::invalid_argument("ITK metric has no fixed samples after masking");
      if(!transform)throw std::invalid_argument("ITK metric adapter requires the active transform");
      auto configure=[&](auto * metric){
        metric->SetFixedImage(f);metric->SetMovingImage(m);
        metric->SetMovingTransform(const_cast<TransformType *>(transform));
        metric->SetMovingInterpolator(Interpolator::New());metric->SetVirtualDomainFromImage(f);
        metric->SetFixedSampledPointSet(points);metric->SetUseSampledPointSet(true);
        metric->SetFixedImageMask(fixedSpatialMask);metric->SetMovingImageMask(movingSpatialMask);metric->SetMaximumNumberOfWorkUnits(std::max(1u,threads));
      };
      if(s.kind=="ants_nc")
      {
        antsMetric=ANTSMetric::New();configure(antsMetric.GetPointer());typename ANTSMetric::RadiusType radius;radius.Fill(s.neighborhoodRadius);antsMetric->SetRadius(radius);antsMetric->Initialize();
      }
      else
      {jointMetric=JointMetric::New();configure(jointMetric.GetPointer());jointMetric->SetNumberOfHistogramBins(s.histogramBins);jointMetric->Initialize();}
      return;
    }
    if(s.kind=="mind"){fixedFeatures=Features(f);movingFeatures=Features(m);}
    const auto offsets=Offsets();const long stride=std::max(1L,long(std::round(std::cbrt(1./s.sampling))));
    for(itk::ImageRegionConstIteratorWithIndex<TImage> it(f,f->GetLargestPossibleRegion());!it.IsAtEnd();++it)
    {
      const auto index=it.GetIndex();bool selected=true;for(int a=0;a<3;++a){const auto region=f->GetLargestPossibleRegion();const long inset=static_cast<long>(std::ceil(std::max(0.,insetMM)/f->GetSpacing()[a]));selected=selected&&index[a]>=region.GetIndex()[a]+inset&&index[a]<=region.GetUpperIndex()[a]-inset&&(index[a]-region.GetIndex()[a])%stride==0;}if(!selected)continue;Site site;f->TransformIndexToPhysicalPoint(index,site.center);site.weight=1;Pixel pixel;
      if(!physical_metric_detail::MaskInside(fixedMask,site.center))continue;
      if(weights){if(!physical_metric_detail::Sample(weights,site.center,pixel,false)||!std::isfinite(pixel.value)||pixel.value<0)throw std::invalid_argument("spatial contribution image must cover fixed samples and be finite nonnegative");site.weight=pixel.value;}if(site.weight==0)continue;
      if(s.kind=="lncc")
      {bool valid=true;std::vector<double> patch;for(const auto & o:offsets){auto p=site.center+o;if(!physical_metric_detail::Sample(f,p,pixel,false)){valid=false;break;}patch.push_back(pixel.value);}if(!valid)continue;double mean=0,variance=0;for(auto v:patch)mean+=v/patch.size();for(auto v:patch)variance+=(v-mean)*(v-mean)/patch.size();if(variance<=settings.epsilon)continue;}
      else site.fixed=it.Get();mass+=site.weight;sites.push_back(std::move(site));
    }
    if(mass<=0)throw std::invalid_argument("physical metric has no valid fixed samples");
  }
  double Evaluate(const TransformType * transform,itk::Array<double> * gradient=nullptr,bool rawGradient=false) const
  {
    const double derivativeWeight=rawGradient?1:settings.derivative;const auto offsets=Offsets();double value=0;const auto scatter=[&](const Point & point,const Pixel & pixel,double factor){if(gradient){auto force=pixel.gradient*factor;if(imageUpstream){const auto j=ExactSpatialJacobian(imageUpstream,transform->TransformPoint(point));const auto original=force;force.Fill(0);for(int a=0;a<3;++a)for(int b=0;b<3;++b)force[a]+=j[b][a]*original[b];}physical_metric_detail::Scatter(transform,point,force,*gradient);}};
    if(settings.kind=="ants_nc"||settings.kind=="joint_histogram_mi")
    {
      if(gradient)
      {
        itk::Array<double> raw;
        if(antsMetric)antsMetric->GetValueAndDerivative(value,raw);else jointMetric->GetValueAndDerivative(value,raw);
        if(raw.Size()!=gradient->Size())throw std::runtime_error("ITK metric adapter derivative size mismatch");
        // ITKv4 returns an optimizer descent direction. Mplus optimizers consume
        // the mathematical derivative of this minimization cost.
        for(unsigned i=0;i<raw.Size();++i)(*gradient)[i]-=derivativeWeight*raw[i];
      }
      else value=antsMetric?antsMetric->GetValue():jointMetric->GetValue();
      return value*settings.weight;
    }
    if(settings.kind=="landmark"){for(unsigned i=0;i<settings.fixedPoints.size();++i){auto mapped=transform->TransformPoint(settings.fixedPoints[i]);auto error=(upstream?upstream->TransformPoint(mapped):mapped)-settings.movingPoints[i];value+=landmarkWeights[i]*.5*error.GetSquaredNorm()/mass;if(gradient){auto force=error*(landmarkWeights[i]*derivativeWeight/mass);if(upstream){const auto j=ExactSpatialJacobian(upstream,mapped);auto original=force;force.Fill(0);for(int a=0;a<3;++a)for(int b=0;b<3;++b)force[a]+=j[b][a]*original[b];}physical_metric_detail::Scatter(transform,settings.fixedPoints[i],force,*gradient);}}return value*settings.weight;}
    for(const auto & site:sites)
    {
      const double scale=site.weight/mass;double local=0;
      Point mappedCenter;if(!Mapped(transform,site.center,mappedCenter)||!physical_metric_detail::MaskInside(movingMask,mappedCenter)){value+=scale*settings.outside;continue;}
      if(settings.kind=="lncc")
      {
        std::vector<Pixel> pixels(offsets.size());std::vector<double> fixedPatch;bool valid=true;for(unsigned j=0;j<pixels.size();++j){Pixel fp;physical_metric_detail::Sample(fixed.GetPointer(),site.center+offsets[j],fp,false);fixedPatch.push_back(fp.value);Point mapped;if(!Mapped(transform,site.center+offsets[j],mapped)||!physical_metric_detail::MaskInside(movingMask,mapped)||!physical_metric_detail::Sample(moving.GetPointer(),mapped,pixels[j],gradient)){valid=false;break;}}
        if(!valid){value+=scale*settings.outside;continue;}double meanF=0,meanM=0;for(unsigned j=0;j<pixels.size();++j){meanF+=fixedPatch[j]/pixels.size();meanM+=pixels[j].value/pixels.size();}double a=settings.epsilon,b=a,c=0;for(unsigned j=0;j<pixels.size();++j){double df=fixedPatch[j]-meanF,dm=pixels[j].value-meanM;a+=df*df/pixels.size();b+=dm*dm/pixels.size();c+=df*dm/pixels.size();}local=1-c*c/(a*b);
        for(unsigned j=0;j<pixels.size();++j){double derivative=(-2*c*(fixedPatch[j]-meanF)/(a*b)+2*c*c*(pixels[j].value-meanM)/(a*b*b))/pixels.size();scatter(site.center+offsets[j],pixels[j],scale*derivativeWeight*derivative);}
      }
      else if(settings.kind=="mind")
      {bool valid=true;std::array<Pixel,6> pixel;for(int a=0;a<6;++a)if(!physical_metric_detail::Sample(movingFeatures[a].GetPointer(),mappedCenter,pixel[a],gradient)){valid=false;break;}if(!valid){value+=scale*settings.outside;continue;}for(int a=0;a<6;++a){Pixel fp;physical_metric_detail::Sample(fixedFeatures[a].GetPointer(),site.center,fp,false);double error=pixel[a].value-fp.value;local+=error*error/12;scatter(site.center,pixel[a],scale*derivativeWeight*error/6);}}
      else
      {Pixel pixel;if(!physical_metric_detail::Sample(moving.GetPointer(),mappedCenter,pixel,gradient)){value+=scale*settings.outside;continue;}double e=pixel.value-site.fixed,force;if(settings.kind=="huber"){local=std::abs(e)<=settings.delta?.5*e*e:settings.delta*(std::abs(e)-.5*settings.delta);force=std::clamp(e,-settings.delta,settings.delta);}else{const double norm=std::sqrt(e*e+settings.delta*settings.delta);local=norm-settings.delta;force=e/norm;}scatter(site.center,pixel,scale*derivativeWeight*force);}
      value+=scale*local;
    }return value*settings.weight;
  }
};
}
