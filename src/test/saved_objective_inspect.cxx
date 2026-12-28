#include <array>
// Read-only fixed-parameter diagnostic. No optimizer is constructed.
#include "mplus/Config.h"
#include "flow_phantom.h"
#include <filesystem>
#include <fstream>
#include <iostream>
using Image=phantom::ImageType;
using Metric=itk::Mplus<Image,Image>;
namespace fs=std::filesystem;
using Json=mplus::Json;
Json Read(const fs::path & p){std::ifstream in(p);if(!in)throw std::runtime_error("missing "+p.string());Json j;in>>j;return j;}
template<class A,class B> Json Difference(const A & a,const B & b)
{
  if(a.size()!=b.size())throw std::runtime_error("diagnostic vector size mismatch");
  double maximum=0,squared=0;std::size_t index=0;
  for(std::size_t i=0;i<a.size();++i){double delta=std::abs(double(a[i])-double(b[i]));squared+=delta*delta;if(delta>maximum){maximum=delta;index=i;}}
  return {{"max",maximum},{"rms",a.empty()?0:std::sqrt(squared/a.size())},{"worst_index",index}};
}
int main(int argc,char ** argv)
{
  try
  {
    if(argc!=1 && argc!=4)throw std::invalid_argument("usage: saved_objective_inspect [BATCH initialization|cpu|cuda|control|bone OUTPUT.json]");
    const bool synthetic=argc==1;const std::string point=synthetic?"phantom":argv[2];
    const bool anatomical=point=="control" || point=="bone";
    Image::Pointer fixed,moving; mplus::BSplineTransform::Pointer bs;
    mplus::MetricSettings settings; mplus::RegularizationSettings reg;
    mplus::BSplineRegularizer::LabelImage::Pointer labels;
    Json report={{"point",point},{"optimization",false},{"parameter_units","physical mm"}};
    if(synthetic)
    {
      fixed=flow_phantom::Image(true);moving=flow_phantom::Image(false);
      auto direction=fixed->GetDirection();direction[0][0]=direction[1][1]=-1;
      direction[0][1]=4.897e-12;direction[1][0]=-4.897e-12;
      for(auto image:{fixed,moving})image->SetDirection(direction);
      bs=mplus::MakeBSplineTransform(fixed.GetPointer(),12,1,0,mplus::BSplineGridGeometry::ExactSpacing);
      auto p=bs->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.2*std::sin(.13*i);bs->SetParameters(p);
      settings.mi={0,0,0};settings.ngf={1,1,1};settings.ngfSpacing={2,2,2};settings.overlapPaddingMM=2;
    }
    else
    {
      fs::path root=argv[1];
      const std::string job=anatomical?(point=="control"?"mi_approx_control":"mi_bone_rigidity"):"bspline_ngf_cuda";
      auto config=mplus::ParseConfig(Read(root/job/"requested_config.json"));
      if(config.stages.size()!=1 || config.stages[0].levels.size()!=1 || config.stages[0].levels[0].shrinkFactor!=1)
        throw std::invalid_argument("inspection supports this frozen single-level batch only");
      settings=config.stages[0].metric;reg=config.stages[0].regularization;
      fixed=mplus::ReadImage<Image>((root/"fixed/image.nii.gz").string());
      moving=mplus::ReadImage<Image>((root/"moving/image.nii.gz").string());
      fs::path transform=anatomical?root/job/"transform.h5":point=="cpu"?root/"reference/bspline_ngf_cpu/transform.h5":root/"bspline_ngf_cuda/transform.h5";
      if(!anatomical && point!="cpu" && point!="cuda" && point!="initialization")throw std::invalid_argument("unknown point");
      auto saved=mplus::ReadTransform(transform.string());
      auto composite=dynamic_cast<itk::CompositeTransform<double,3>*>(saved.GetPointer());
      if(!composite || !composite->GetNumberOfTransforms())throw std::runtime_error("expected saved composite");
      bs=const_cast<mplus::BSplineTransform*>(dynamic_cast<const mplus::BSplineTransform*>(composite->GetBackTransform()));
      if(!bs)throw std::runtime_error("expected cubic back transform");
      if(anatomical)
      {
        if(composite->GetNumberOfTransforms()!=1)throw std::runtime_error("approximate pair should have absorbed upstream");
        labels=mplus::ReadImage<mplus::BSplineRegularizer::LabelImage>((root/"fixed/roi.nii.gz").string());
      }
      else
      {
        if(composite->GetNumberOfTransforms()!=2)throw std::runtime_error("expected linear upstream and residual B-spline");
        auto upstream=composite->GetNthTransformConstPointer(0);
        auto cached=mplus::ReadTransform((root/"similarity/transform.h5").string());
        double error=0;
        for(int z=0;z<4;++z)for(int y=0;y<4;++y)for(int x=0;x<4;++x){Image::IndexType i={{x*20,y*20,z*12}};Image::PointType p;fixed->TransformIndexToPhysicalPoint(i,p);error=std::max(error,upstream->TransformPoint(p).EuclideanDistanceTo(cached->TransformPoint(p)));}
        report["upstream_saved_vs_cached_max_mm"]=error;
        if(error>1e-10)throw std::runtime_error("upstream mismatch");
        // Same reference-grid prewarp as Registration::RunBSplineStage.
        auto warp=itk::ResampleImageFilter<Image,Image>::New();warp->SetInput(moving);warp->SetTransform(cached);
        warp->SetReferenceImage(fixed);warp->UseReferenceImageOn();warp->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());warp->SetDefaultPixelValue(0);warp->Update();
        moving=warp->GetOutput();moving->DisconnectPipeline();
        if(point=="initialization"){auto p=bs->GetParameters();p.Fill(0);bs->SetParameters(p);}
      }
    }
    settings.diagnostics=true;settings.cudaAutomatic=false;settings.cudaHybrid=false;settings.backends.clear();
    itk::MultiThreaderBase::SetGlobalDefaultNumberOfThreads(settings.threads);
    const auto params=bs->GetParameters();
    Metric::Pointer cpu,gpu;
    double cv=0,gv=0;Metric::DerivativeType cd,gd;
    for(bool useGpu:{false,true})
    {
      if(anatomical && useGpu)continue;
      auto metric=Metric::New();settings.cuda=useGpu;
      mplus::ConfigureMetric(metric.GetPointer(),settings,fixed->GetLargestPossibleRegion().GetNumberOfPixels(),fixed->GetSpacing());
      metric->SetNGFSpacing(Image::SpacingType(std::array<double,3>{{settings.ngfSpacing[0],settings.ngfSpacing[1],settings.ngfSpacing[2]}}));
      metric->SetFixedImage(fixed);metric->SetMovingImage(moving);metric->SetTransform(bs);
      metric->SetFixedImageRegion(fixed->GetBufferedRegion());metric->SetInterpolator(itk::LinearInterpolateImageFunction<Image,double>::New());metric->Initialize();
      metric->GetValueAndDerivative(params,useGpu?gv:cv,useGpu?gd:cd);
      if(useGpu)gpu=metric;else cpu=metric;
    }
    report["parameters"]=params.Size();report["cpu_value"]=cv;report["cpu_gradient_norm"]=cd.two_norm();report["cpu_terms"]=cpu->GetMetricDiagnosticTerms();
    if(anatomical)
    {
      mplus::BSplineRegularizer prior;prior.Initialize(bs,fixed,reg,nullptr,labels);
      auto derivative=cd;derivative.Fill(0);const auto energy=prior.Evaluate(params,&derivative);
      report["regularization_value"]=energy;report["regularization_gradient_norm"]=derivative.two_norm();
      report["gradient_norm_ratio_regularization_to_metric"]=cd.two_norm()?derivative.two_norm()/cd.two_norm():0;
      report["gradient_dot_product"]=dot_product(cd,derivative);report["regularizer_cached_bytes"]=prior.CachedBytes();
    }
    else
    {
      report["gpu_value"]=gv;report["value_abs_error"]=std::abs(cv-gv);report["gpu_gradient_norm"]=gd.two_norm();
      report["gradient_difference"]=Difference(std::vector<double>(cd.begin(),cd.end()),std::vector<double>(gd.begin(),gd.end()));
      report["gpu_execution"]=gpu->GetExecutionDescription();
      auto c=cpu->GetNGFMetricForDiagnostics()->InspectDynamicNGF(),g=gpu->GetNGFMetricForDiagnostics()->InspectDynamicNGF();
      report["noise_cpu_gpu"]={c.noise,g.noise};report["effective_eta_cpu_gpu"]={c.effectiveEta,g.effectiveEta};
      report["warped_float_difference"]=Difference(c.warped,g.warped);report["raw_physical_gradient_difference"]=Difference(c.raw,g.raw);
      if(synthetic && (std::abs(cv-gv)>1e-12 || report["gradient_difference"]["max"].get<double>()>1e-12))throw std::runtime_error("synthetic fixed-parameter parity failed");
    }
    if(synthetic)std::cout<<report.dump(2)<<'\n';else{std::ofstream out(argv[3]);if(!out)throw std::runtime_error("cannot create report");out<<report.dump(2)<<'\n';}
  }
  catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
