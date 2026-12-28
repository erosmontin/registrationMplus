#include <array>
#include "flow_phantom.h"
#include "mplus/Config.h"
#include "itkMplusMeanSquaresImageToImageMetric.h"
#include "itkImageMaskSpatialObject.h"
#include <future>
#include <iostream>
#include <random>
#include <stdexcept>

namespace {
void Require(bool condition,const char * what) { if(!condition) throw std::runtime_error(what); }
using Image=phantom::ImageType;
using Metric=itk::MplusMeanSquaresImageToImageMetric<Image,Image>;
Metric::Pointer MakeMetric(Image * fixed,Image * moving,mplus::BSplineTransform * transform,bool gpu)
{
  auto metric=Metric::New();metric->SetFixedImage(fixed);metric->SetMovingImage(moving);
  metric->SetTransform(transform);metric->SetFixedImageRegion(fixed->GetBufferedRegion());
  metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());
  metric->SetNumberOfWorkUnits(1);metric->UseAllPixelsOn();metric->ReinitializeSeed(42);
  metric->SetCudaExecution(gpu,false,{});metric->Initialize();return metric;
}
}
int main()
{
  try
  {
    auto config=mplus::ParseConfig(mplus::Json{{"backend","auto"},{"gpu",{{"device",0},{"memory_limit_mb",32}}}});
    mplus::ResolveConfig(config);
    Require(config.stages[0].metric.cudaAutomatic,"auto propagation");
    Require(config.stages[0].metric.cudaOptions.memoryLimitBytes==32*1048576,"budget propagation");
    for(auto bad: {mplus::Json{{"gpu",{{"device",-1}}}},mplus::Json{{"gpu",{{"memory_limit_mb",-1}}}}})
    { bool failed=false;try { mplus::ParseConfig(bad); }catch(const mplus::ConfigError &) {failed=true;}Require(failed,"invalid GPU options accepted"); }
#ifdef MPLUS_WITH_CUDA
    auto fixed=flow_phantom::Image(true),moving=flow_phantom::Image(false);
    // Reuse the same voxels with oblique, anisotropic physical geometry and a
    // cropped/nonzero index region. This is a geometry check, not another phantom.
    Image::RegionType region;region.SetIndex({{3,-2,5}});region.SetSize({{16,16,16}});
    Image::DirectionType direction;direction.SetIdentity();
    const double a=.23;direction[0][0]=direction[1][1]=std::cos(a);direction[0][1]=-std::sin(a);direction[1][0]=std::sin(a);
    for(auto image:{fixed,moving})
    {
      image->SetRegions(region);image->SetSpacing(Image::SpacingType(std::array<double,3>{{1.3,2.1,2.7}}));image->SetOrigin(Image::PointType(std::array<double,3>{{8,-12,5}}));image->SetDirection(direction);
    }
    auto transform=mplus::MakeBSplineTransform(fixed.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
    auto parameters=transform->GetParameters();
    std::mt19937 random(42);std::uniform_real_distribution<double> perturb(-.18,.18);
    for(auto & p:parameters) p=perturb(random);transform->SetParameters(parameters);
    auto cpu=MakeMetric(fixed,moving,transform,false),gpu=MakeMetric(fixed,moving,transform,true);
    double cv,gv;Metric::DerivativeType cd,gd;
    cpu->GetValueAndDerivative(parameters,cv,cd);gpu->GetValueAndDerivative(parameters,gv,gd);
    double error=0;for(unsigned i=0;i<cd.Size();++i)error=std::max(error,std::abs(cd[i]-gd[i]));
    std::cout<<"oblique cropped metric value error "<<std::abs(cv-gv)<<", derivative max error "<<error<<'\n';
    Require(std::abs(cv-gv)<1e-12 && error<1e-12,"metric CPU/GPU parity");
    Metric::ParametersType directionVector(parameters.Size());
    for(auto & d:directionVector)d=perturb(random);
    directionVector/=directionVector.two_norm();double analytic=dot_product(gd,directionVector);
    for(double h:{1e-3,1e-4,1e-5})
    {
      auto plus=parameters,minus=parameters;
      for(unsigned i=0;i<parameters.Size();++i){plus[i]+=h*directionVector[i];minus[i]-=h*directionVector[i];}
      const double numerical=(gpu->GetValue(plus)-gpu->GetValue(minus))/(2*h);
      std::cout<<"h "<<h<<" derivative FD error "<<std::abs(numerical-analytic)<<'\n';
      Require(std::abs(numerical-analytic)<1e-8,"GPU metric finite difference");
    }
    // Knot convention, zero displacement and cache invalidation (same object).
    auto zero=parameters;zero.Fill(0);
    cpu->GetValueAndDerivative(zero,cv,cd);gpu->GetValueAndDerivative(zero,gv,gd);
    error=0;for(unsigned i=0;i<cd.Size();++i)error=std::max(error,std::abs(cd[i]-gd[i]));
    Require(std::abs(cv-gv)<1e-12 && error<1e-12,"voxel-knot central derivative parity");
    moving->SetPixel(region.GetIndex(),.25);moving->Modified();
    cpu->GetValueAndDerivative(parameters,cv,cd);gpu->GetValueAndDerivative(parameters,gv,gd);
    Require(std::abs(cv-gv)<1e-12,"moving image cache invalidation");
    const double unmaskedReference=cv;
    const auto before=gpu->CudaStatistics();gpu->GetValueAndDerivative(parameters,gv,gd);
    const auto after=gpu->CudaStatistics();
    Require(before.allocations==after.allocations,"allocation during evaluation");
    Require(after.uploadedBytes-before.uploadedBytes==parameters.Size()*sizeof(double),"unexpected evaluation upload");
    Require(after.downloadedBytes-before.downloadedBytes==(parameters.Size()+2)*sizeof(double),"unexpected evaluation download");

    using Mask=itk::ImageMaskSpatialObject<3>;
    auto maskImage=Mask::ImageType::New();maskImage->CopyInformation(fixed);maskImage->SetRegions(region);
    maskImage->Allocate();maskImage->FillBuffer(1);
    for(itk::ImageRegionIteratorWithIndex<Mask::ImageType> it(maskImage,region);!it.IsAtEnd();++it)
      if(it.GetIndex()[0]<8)it.Set(0);
    auto mask=Mask::New();mask->SetImage(maskImage);mask->Update();
    cpu->SetFixedImageMask(mask);gpu->SetFixedImageMask(mask);
    cpu->SetNumberOfWorkUnits(2);gpu->SetNumberOfWorkUnits(2);cpu->Initialize();gpu->Initialize();
    cpu->GetValueAndDerivative(parameters,cv,cd);gpu->GetValueAndDerivative(parameters,gv,gd);
    error=0;for(unsigned i=0;i<cd.Size();++i)error=std::max(error,std::abs(cd[i]-gd[i]));
    Require(std::abs(cv-gv)<1e-12 && error<1e-12,"masked two-thread CPU/GPU parity");

    // Low-level primitive: transformation/interpolation, including half-voxel
    // margins, outside-support identity and outside-moving-buffer points.
    std::vector<mplus::cuda::Sample> samples;
    for(double x:{2.75,3.,3.37,10.21,18.,18.25,18.5,50.})
    {
      itk::ContinuousIndex<double,3> ci;ci[0]=x;ci[1]=4.21;ci[2]=10.19;
      Image::PointType p;moving->TransformContinuousIndexToPhysicalPoint(ci,p);
      mplus::cuda::Sample s;for(int d=0;d<3;++d)s.point[d]=p[d];
      mplus::BSplineTransform::WeightsType w;mplus::BSplineTransform::ParameterIndexArrayType indices;
      Image::PointType mapped;bool inside;transform->TransformPoint(p,mapped,w,indices,inside);
      for(int k=0;k<64;++k){s.index[k]=inside?static_cast<int>(indices[k]):-1;s.weight[k]=inside?w[k]:0;}
      samples.push_back(s);
    }
    mplus::cuda::Geometry geometry;
    for(int i=0;i<3;++i)
    {
      geometry.size[i]=16;geometry.start[i]=region.GetIndex()[i];geometry.origin[i]=moving->GetOrigin()[i];
      for(int d=0;d<3;++d)geometry.physicalToIndex[3*i+d]=direction.GetTranspose()[i][d]/moving->GetSpacing()[i];
    }
    mplus::cuda::BSplineMSE primitive(moving->GetBufferPointer(),geometry,samples,parameters.Size()/3);
    primitive.Evaluate(parameters.data_block());auto probes=primitive.Probes();
    auto interpolator=itk::LinearInterpolateImageFunction<Image,double>::New();interpolator->SetInputImage(moving);
    double pointError=0,valueError=0;
    transform->SetParameters(parameters);
    for(std::size_t i=0;i<samples.size();++i)
    {
      Image::PointType p;for(int d=0;d<3;++d)p[d]=samples[i].point[d];auto q=transform->TransformPoint(p);
      for(int d=0;d<3;++d)pointError=std::max(pointError,std::abs(q[d]-probes[i].point[d]));
      Require(interpolator->IsInsideBuffer(q)==static_cast<bool>(probes[i].valid),"moving-buffer validity mismatch");
      if(probes[i].valid)valueError=std::max(valueError,std::abs(interpolator->Evaluate(q)-probes[i].value));
    }
    std::cout<<"transform max error "<<pointError<<", interpolation max error "<<valueError<<'\n';
    Require(pointError<1e-12 && valueError<1e-12,"GPU transform/interpolation primitives");

    // Memory/error/concurrency infrastructure. Separate contexts can execute
    // concurrently; reuse of one held context is refused, never serialized silently.
    mplus::cuda::Context limited({0,16});limited.Allocate(16);
    bool refused=false;try{limited.Allocate(1);}catch(const std::runtime_error &){refused=true;}Require(refused,"memory budget ignored");
    auto lock=limited.Acquire();auto other=std::async(std::launch::async,[&]{try{auto x=limited.Acquire();return false;}catch(const std::runtime_error &){return true;}});
    Require(other.get(),"concurrent shared-context use accepted");
    auto parallel=std::async(std::launch::async,[&]{auto t=mplus::MakeBSplineTransform(fixed.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);auto metric=MakeMetric(fixed,moving,t,true);return metric->GetValue(parameters);});
    Require(std::abs(parallel.get()-unmaskedReference)<1e-12,"independent concurrent contexts");
    auto fallback=MakeMetric(fixed,moving,transform,false);fallback->SetCudaExecution(true,true,{99999,0});fallback->GetValue(parameters);
    Require(fallback->ExecutionDescription().find("unavailable")!=std::string::npos,"auto device failure not reported");
    Require(std::isfinite(gpu->GetValue(parameters)),"auto fallback poisoned later GPU work");
    std::cout<<"resident peak "<<after.peakOwnedBytes<<" bytes, allocations "<<after.allocations<<'\n';
#else
    auto f=flow_phantom::Image(true),m=flow_phantom::Image(false);auto t=mplus::MakeBSplineTransform(f.GetPointer(),12,1);
    auto automatic=MakeMetric(f,m,t,false);automatic->SetCudaExecution(false,true,{});automatic->GetValue(t->GetParameters());
    Require(automatic->ExecutionDescription().find("auto: CPU")!=std::string::npos,"CPU auto report");
#endif
    std::cout<<"PASS\n";return 0;
  }
  catch(const std::exception & error){std::cerr<<error.what()<<'\n';return 1;}
}
