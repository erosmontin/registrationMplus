#pragma once
#include "mplus/TransformOps.h"
#include "itkCommand.h"
#include "itkIdentityTransform.h"
#include "itkNearestNeighborInterpolateImageFunction.h"
#include <map>
#include "itkLBFGSBOptimizer.h"
#include "itkRegularStepGradientDescentOptimizer.h"
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <functional>
#include <chrono>
#include <iostream>
#include <memory>
namespace mplus
{
using DebugObserver=std::function<void(const TransformType *,const std::string &,unsigned,unsigned,double,const std::string &)>;
struct DebugSettings
{
  bool enabled=false;
  std::string directory;
  unsigned maximumFrames=24,everyIterations=10;
  double spacingMM=4,motionMM=1,improvement=0,maximumSeconds=60,gridMM=10;
  void Validate() const
  {
    if(!enabled)return;
    if(directory.empty()||maximumFrames<4)throw std::invalid_argument("debug requires directory and maximum_frames >= 4");
    for(double v:{spacingMM,motionMM,improvement,maximumSeconds,gridMM})if(!std::isfinite(v)||v<0)throw std::invalid_argument("invalid debug threshold");
    if(spacingMM<=0||gridMM<=0)throw std::invalid_argument("debug spacing_mm and grid_mm must be positive");
  }
};
// ITK function/gradient events derive from IterationEvent. Filter exact event type:
// only LBFGSB NEW_X and RSGD completed steps count, never line-search evaluations.
class AcceptedDebugObserver : public itk::Command
{
public:
  using Self=AcceptedDebugObserver;using Pointer=itk::SmartPointer<Self>;itkNewMacro(Self);
  std::function<void(const itk::OptimizerParameters<double> &,double,unsigned)> callback;
  unsigned accepted=0;
  void Execute(itk::Object * caller,const itk::EventObject & event) override
  {
    if(typeid(event)!=typeid(itk::IterationEvent))return;
    if(auto * o=dynamic_cast<itk::LBFGSBOptimizer *>(caller))callback(o->GetCachedCurrentPosition(),o->GetCachedValue(),++accepted);
    else if(auto * o=dynamic_cast<itk::RegularStepGradientDescentOptimizer *>(caller))callback(o->GetCurrentPosition(),std::numeric_limits<double>::quiet_NaN(),++accepted);
    // ITK LBFGS exposes cost-evaluation events, not accepted NEW_X events.
  }
  void Execute(const itk::Object * caller,const itk::EventObject & event) override {Execute(const_cast<itk::Object *>(caller),event);}
};
template<class TImage> class DebugSnapshots
{
  using Json=nlohmann::ordered_json;using Labels=itk::Image<short,3>;
  struct Domain
  {
    typename TImage::ConstPointer moving;typename Labels::ConstPointer labels;
    ScalarMap::Pointer reference;std::vector<PhysicalPoint> probes,last;
    double value=std::numeric_limits<double>::quiet_NaN();
    std::chrono::steady_clock::time_point time=std::chrono::steady_clock::now();
  };
  DebugSettings settings;std::map<std::string,Domain> domains;
  Json manifest={{"schema","mplus.debug.v1"},{"frames",Json::array()},{"warnings",Json::array()}};
  unsigned frames=0,finals=0;bool failed=false;
  std::chrono::steady_clock::time_point start=std::chrono::steady_clock::now();
  void Save(){std::ofstream f(settings.directory+"/index.json.tmp");f<<manifest.dump(2)<<'\n';f.close();if(!f)throw std::runtime_error("cannot write debug index");std::filesystem::rename(settings.directory+"/index.json.tmp",settings.directory+"/index.json");}
public:
  DebugSnapshots(const DebugSettings & s):settings(s)
  {
    s.Validate();std::filesystem::create_directories(s.directory);
    if(std::filesystem::exists(s.directory+"/index.json"))throw std::invalid_argument("debug directory already has index.json; choose a new directory");
    manifest["notes"]="physical fixed-to-moving maps; accepted LBFGSB/RSGD iterations; LBFGS level-only; sampled Jacobians are not topology proof";
  }
  void AddDomain(const std::string & name,const TImage * fixed,const TImage * moving,const Labels * fixedLabels,const Labels * movingLabels)
  {
    Domain d;d.moving=moving;d.labels=movingLabels;d.reference=ScalarMap::New();auto size=fixed->GetLargestPossibleRegion().GetSize();auto spacing=fixed->GetSpacing();PhysicalPoint origin;fixed->TransformIndexToPhysicalPoint(fixed->GetLargestPossibleRegion().GetIndex(),origin);
    for(int a=0;a<3;++a){const double extent=(size[a]-1)*spacing[a];spacing[a]=std::max(spacing[a],settings.spacingMM);size[a]=std::size_t(std::floor(extent/spacing[a]))+1;}
    d.reference->SetRegions(size);d.reference->SetSpacing(spacing);d.reference->SetOrigin(origin);d.reference->SetDirection(fixed->GetDirection());
    // Bound displacement probes and prefer anatomical support when ROIs exist.
    const auto count=fixed->GetLargestPossibleRegion().GetNumberOfPixels();const auto stride=std::max<std::size_t>(1,count/512);
    auto label=itk::NearestNeighborInterpolateImageFunction<Labels,double>::New();if(fixedLabels)label->SetInputImage(fixedLabels);
    for(std::size_t i=0;i<count;i+=stride){PhysicalPoint p;fixed->TransformIndexToPhysicalPoint(fixed->ComputeIndex(i),p);if(!fixedLabels||(label->IsInsideBuffer(p)&&label->Evaluate(p)!=0))d.probes.push_back(p);}
    if(d.probes.empty()){d.probes.push_back(origin);manifest["warnings"].push_back(name+": no anatomical probes; using reference origin");}
    auto identity=itk::IdentityTransform<double,3>::New();auto image=WarpImage<TImage>(fixed,identity,d.reference);
    WriteImage(settings.directory+"/"+name+"_fixed.nii.gz",image.GetPointer());domains[name]=std::move(d);Save();
  }
  void Emit(const std::string & direction,const TransformType * transform,const std::string & stage,unsigned level,unsigned iteration,double value,const std::string & event)
  {
    if(failed||!transform)return;
    try
    {
      auto & d=domains.at(direction);const auto now=std::chrono::steady_clock::now();const bool final=event=="termination";
      // Reserve one termination frame per domain. Global frame budget is strict.
      if(frames>=settings.maximumFrames||(!final&&frames>=settings.maximumFrames-domains.size()+finals))return;
      double squared=0;std::vector<PhysicalPoint> points;for(const auto & p:d.probes){points.push_back(transform->TransformPoint(p));if(!d.last.empty())squared+=points.back().SquaredEuclideanDistanceTo(d.last[points.size()-1]);}
      const double rms=d.last.empty()?0:std::sqrt(squared/points.size());
      const double elapsed=std::chrono::duration<double>(now-d.time).count();const double gain=d.value-value;
      if(event=="iteration" && !(settings.everyIterations&&iteration%settings.everyIterations==0) && !(settings.motionMM>0&&rms>=settings.motionMM) && !(settings.improvement>0&&gain>=settings.improvement) && !(settings.maximumSeconds>0&&elapsed>=settings.maximumSeconds))return;
      const std::string stem=direction+"_"+std::to_string(frames);
      auto warped=WarpImage<TImage>(d.moving,transform,d.reference);WriteImage(settings.directory+"/"+stem+"_warped.nii.gz",warped.GetPointer());
      if(d.labels){auto labels=WarpLabels(d.labels.GetPointer(),transform,d.reference);WriteImage(settings.directory+"/"+stem+"_labels.nii.gz",labels.GetPointer());}
      auto displacement=DisplacementField(transform,d.reference);WriteImage(settings.directory+"/"+stem+"_displacement.nii.gz",displacement.GetPointer());
      auto jacobian=JacobianDeterminants(transform,d.reference);WriteImage(settings.directory+"/"+stem+"_jacobian.nii.gz",jacobian.GetPointer());
      auto grid=MapLike<itk::Image<unsigned char,3>>(d.reference);
      for(itk::ImageRegionIteratorWithIndex<itk::Image<unsigned char,3>> it(grid,grid->GetLargestPossibleRegion());!it.IsAtEnd();++it){PhysicalPoint x;grid->TransformIndexToPhysicalPoint(it.GetIndex(),x);auto p=transform->TransformPoint(x);auto q=d.moving->template TransformPhysicalPointToContinuousIndex<double>(p);bool line=false;for(int a=0;a<3;++a)line=line||std::abs(std::remainder(q[a]*d.moving->GetSpacing()[a],settings.gridMM))<=.3*grid->GetSpacing()[a];it.Set(line?1:0);}
      WriteImage(settings.directory+"/"+stem+"_grid.nii.gz",grid.GetPointer());
      manifest["frames"].push_back({{"stem",stem},{"direction",direction},{"stage",stage},{"level",level},{"accepted_iteration",iteration},{"event",event},{"objective",std::isfinite(value)?Json(value):Json(nullptr)},{"rms_motion_since_snapshot_mm",rms},{"seconds",std::chrono::duration<double>(now-start).count()}});
      ++frames;if(final)++finals;d.last=std::move(points);d.value=value;d.time=now;Save();
    }
    catch(const std::exception & e){failed=true;std::cerr<<"Mplus debug output disabled: "<<e.what()<<'\n';manifest["warnings"].push_back(e.what());try{Save();}catch(...){} }
  }
  DebugObserver Observer(const std::string & direction)
  {return [this,direction](const TransformType * t,const std::string & stage,unsigned l,unsigned i,double v,const std::string & event){Emit(direction,t,stage,l,i,v,event);};}
};
} // namespace mplus
