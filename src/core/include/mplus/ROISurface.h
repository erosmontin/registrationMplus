#pragma once

#include "mplus/BSplineInit.h"
#include "mplus/ROIQuality.h"
#include "mplus/DebugSnapshots.h"
#include "itkLabelContourImageFilter.h"
#include "itkPointsLocator.h"
#include <set>

namespace mplus
{
// Label-aware surface-point ICP followed by one global B-spline fit. This is
// an initializer/provider, not an image metric or an invertible polyrigid model.
struct ROISurfaceSettings
{
  std::vector<short> labels;
  std::string onMissing="error";
  unsigned pointsPerLabel=256,iterations=20,fitIterations=200,anchorGrid=7;
  double maximumDistanceMM=20,maximumMotionMM=20,maximumRotationDegrees=30;
  double trimFraction=.8,motionToleranceMM=.05,fitDamping=.001,maximumFitErrorMM=5;
  void Validate() const
  {
    if(onMissing!="error"&&onMissing!="skip")throw std::invalid_argument("roi_surface.on_missing must be error or skip");
    if(pointsPerLabel<12||pointsPerLabel>1024||iterations<1||iterations>100||fitIterations<1||fitIterations>1000||anchorGrid<3||anchorGrid>9)
      throw std::invalid_argument("roi_surface: points_per_label 12..1024, iterations 1..100, fit_iterations 1..1000, anchor_grid 3..9 required");
    for(double v:{maximumDistanceMM,maximumMotionMM,maximumRotationDegrees,motionToleranceMM,fitDamping,maximumFitErrorMM})
      if(!std::isfinite(v)||v<=0)throw std::invalid_argument("roi_surface: distances, rotation, tolerance and damping must be finite and positive");
    if(maximumRotationDegrees>180||!std::isfinite(trimFraction)||trimFraction<.25||trimFraction>1)
      throw std::invalid_argument("roi_surface: rotation <=180 degrees and trim_fraction in [.25,1] required");
    std::set<short> unique;
    for(short label:labels)if(label<=0||!unique.insert(label).second)throw std::invalid_argument("roi_surface.labels must be unique positive int16 IDs");
    if(labels.size()>16)throw std::invalid_argument("roi_surface supports at most 16 labels per stage");
  }
};

struct ROIRigidMap
{
  short label=0;
  LinearTransform::Pointer correction;
  TransformType::Pointer complete;
  bool completeIsRigid=false;
};
struct ROISurfaceResult
{
  BSplineTransform::Pointer transform;
  LinearTransform::Pointer global;
  std::vector<ROIRigidMap> pieces;
  FitReport fit;
  HistoryJson report=HistoryJson::object();
  bool skipped=false;
  unsigned iterations=0;
};

namespace roi_surface_detail
{
using Container=itk::VectorContainer<itk::IdentifierType,PointType>;
using Locator=itk::PointsLocator<Container>;
inline Locator::Pointer Tree(const std::vector<PointType> & points)
{
  auto container=Container::New();
  for(std::size_t i=0;i<points.size();++i)container->InsertElement(i,points[i]);
  auto tree=Locator::New();tree->SetPoints(container);tree->Initialize();return tree;
}
inline void Finite(const PointType & p)
{
  for(double x:p)if(!std::isfinite(x))throw std::invalid_argument("roi_surface: nonfinite physical point/map");
}
// Boundary voxel centres in world mm; a triangle mesh is unnecessary for ICP.
// Two passes give bounded deterministic sampling without retaining a full mesh.
inline std::map<short,std::vector<PointType>> Surfaces(const QualityLabels * labels,const itk::ImageBase<3> * image,unsigned maximum)
{
  using Filter=itk::LabelContourImageFilter<QualityLabels,QualityLabels>;
  auto filter=Filter::New();filter->SetInput(labels);filter->SetBackgroundValue(0);filter->SetFullyConnected(false);filter->Update();
  const auto * contour=filter->GetOutput();std::map<short,std::size_t> counts,seen;
  for(itk::ImageRegionConstIteratorWithIndex<QualityLabels> it(contour,contour->GetBufferedRegion());!it.IsAtEnd();++it)if(it.Get()){
    if(it.Get()<0)throw std::invalid_argument("roi_surface: negative ROI IDs unsupported");
    ++counts[it.Get()];if(counts.size()>16)throw std::invalid_argument("roi_surface supports at most 16 nonempty labels; supply a separate guidance image");
    PointType p;contour->TransformIndexToPhysicalPoint(it.GetIndex(),p);Finite(p);itk::ContinuousIndex<double,3> q;image->TransformPhysicalPointToContinuousIndex(p,q);
    for(unsigned a=0;a<3;++a)if(q[a]<image->GetLargestPossibleRegion().GetIndex()[a]-.5-1e-8||q[a]>image->GetLargestPossibleRegion().GetUpperIndex()[a]+.5+1e-8)
      throw std::invalid_argument("roi_surface: ROI support outside associated image physical domain");
  }
  std::map<short,std::vector<PointType>> result;
  for(itk::ImageRegionConstIteratorWithIndex<QualityLabels> it(contour,contour->GetBufferedRegion());!it.IsAtEnd();++it)if(it.Get()){
    const short label=it.Get();auto & points=result[label];const auto count=counts[label],target=std::min<std::size_t>(maximum,count),index=seen[label]++;
    if(points.size()<target&&index==(target==1?0:points.size()*(count-1)/(target-1))){PointType p;contour->TransformIndexToPhysicalPoint(it.GetIndex(),p);points.push_back(p);}
  }
  return result;
}
inline PointType Centre(const std::vector<PointType> & points)
{
  PointType c;c.Fill(0);for(const auto & p:points)for(unsigned a=0;a<3;++a)c[a]+=p[a]/points.size();return c;
}
inline double RMS(const std::vector<PointType> & points,const std::vector<PointType> & targets,const Locator * tree,const TransformType * map)
{
  double sum=0;for(const auto & p:points){const auto q=map->TransformPoint(p);Finite(q);sum+=q.SquaredEuclideanDistanceTo(targets[tree->FindClosestPoint(q)]);}return std::sqrt(sum/points.size());
}
inline void Reject(const std::string & reason){throw std::runtime_error("ROI surface rejected: "+reason);}
}

inline ROISurfaceResult RegisterROISurfaces(const itk::ImageBase<3> * fixed,const itk::ImageBase<3> * moving,
  const QualityLabels * fixedLabels,const QualityLabels * movingLabels,const TransformType * upstream,
  BSplineTransform * spline,const ROISurfaceSettings & settings,TransformKind globalKind=TransformKind::Rigid)
{
  using namespace roi_surface_detail;settings.Validate();
  if(!fixed||!moving||!upstream)throw std::invalid_argument("roi_surface requires image geometry and accepted map");
  ROISurfaceResult result;result.report={{"method","roi_surface"},{"execution","CPU ITK label contours, k-d trees, rigid landmark ICP and native B-spline fit"},
    {"surface_representation","deterministically sampled boundary voxel centres in physical mm"},{"status","running"},{"labels",HistoryJson::array()}};
  const auto missing=[&](const std::string & reason){if(settings.onMissing=="error")throw std::invalid_argument("roi_surface: "+reason);result.skipped=true;result.report["status"]="skipped";result.report["reason"]=reason;return result;};
  if(!fixedLabels||!movingLabels)return missing("paired ROIs unavailable");
  auto fs=Surfaces(fixedLabels,fixed,settings.pointsPerLabel),ms=Surfaces(movingLabels,moving,settings.pointsPerLabel);
  std::vector<short> ids=settings.labels;
  if(ids.empty()){
    if(fs.empty()||fs.size()!=ms.size())return missing("empty or mismatched ROI label sets");
    for(const auto & item:fs){if(!ms.count(item.first))return missing("mismatched ROI label sets");ids.push_back(item.first);}
  }
  for(short id:ids)if(!fs.count(id)||!ms.count(id))return missing("required corresponding label absent: "+std::to_string(id));
  if(globalKind!=TransformKind::Rigid&&globalKind!=TransformKind::Similarity)
    throw std::invalid_argument("roi_surface global output requires rigid or similarity");
  std::vector<PointType> fitFixed,fitMoving,globalFixed,globalMoving;
  std::size_t balanced=1024;for(short id:ids)balanced=std::min(balanced,fs.at(id).size());
  result.report["convention"]="fixed to moving physical mm; correction(upstream(x)); never negative coefficients for inverse";
  result.report["upstream"]=HistoryTransformIdentity(upstream);
  result.report["bounds"]={{"maximum_motion_mm",settings.maximumMotionMM},{"maximum_rotation_degrees",settings.maximumRotationDegrees},{"maximum_distance_mm",settings.maximumDistanceMM}};
  for(short id:ids){
    CheckExecutionBudget();
    const auto & source=fs.at(id);const auto & target=ms.at(id);
    if(source.size()<12||target.size()<12)Reject("insufficient surface support for label "+std::to_string(id));
    std::vector<PointType> mapped;roi_quality_detail::Moments moments;
    for(const auto & p:source){const auto q=upstream->TransformPoint(p);Finite(q);mapped.push_back(q);moments.Add(q);}
    if(moments.Shape()[1]<1e-4)Reject("underconstrained surface geometry");
    auto tree=Tree(target);auto rigid=itk::VersorRigid3DTransform<double>::New();rigid->SetIdentity();
    rigid->SetCenter(Centre(mapped));rigid->SetTranslation(Centre(target)-Centre(mapped));
    const auto identity=itk::IdentityTransform<double,3>::New();const double before=RMS(mapped,target,tree,identity);
    double best=RMS(mapped,target,tree,rigid);unsigned iterations=0;
    if(best>before){rigid->SetIdentity();best=before;}
    for(;iterations<settings.iterations;++iterations){
      CheckExecutionBudget();
      struct Pair{double distance;std::size_t source,target;};std::vector<Pair> pairs;
      for(std::size_t i=0;i<mapped.size();++i){auto q=rigid->TransformPoint(mapped[i]);auto j=tree->FindClosestPoint(q);const double d=q.EuclideanDistanceTo(target[j]);if(d<=settings.maximumDistanceMM)pairs.push_back({d,i,j});}
      std::stable_sort(pairs.begin(),pairs.end(),[](const Pair & a,const Pair & b){return a.distance<b.distance;});
      pairs.resize(static_cast<std::size_t>(std::floor(pairs.size()*settings.trimFraction)));
      if(pairs.size()<12)Reject("too few inlier correspondences for label "+std::to_string(id));
      std::vector<PointType> a,b;roi_quality_detail::Moments inliers,targetMoments;
      for(const auto & pair:pairs){a.push_back(mapped[pair.source]);b.push_back(target[pair.target]);inliers.Add(a.back());targetMoments.Add(b.back());}
      if(inliers.Shape()[1]<1e-4||targetMoments.Shape()[1]<1e-4)Reject("underconstrained inlier correspondences");
      auto candidate=LandmarkLinearTransform(TransformKind::Rigid,a,b);const double score=RMS(mapped,target,tree,candidate);
      if(score>best+1e-9)break;
      double change=0;for(const auto & p:mapped)change=std::max(change,rigid->TransformPoint(p).EuclideanDistanceTo(candidate->TransformPoint(p)));
      CopyLinearTransform(candidate,rigid);best=score;
      if(change<settings.motionToleranceMM){++iterations;break;}
    }
    const auto matrix=rigid->GetMatrix();double trace=0;for(unsigned a=0;a<3;++a)trace+=matrix[a][a];
    const double degrees=std::acos(std::clamp((trace-1)/2,-1.,1.))*180/std::acos(-1.);double motion=0;
    for(const auto & p:mapped)motion=std::max(motion,p.EuclideanDistanceTo(rigid->TransformPoint(p)));
    if(motion>settings.maximumMotionMM||degrees>settings.maximumRotationDegrees||best>before+1e-6||best>settings.maximumDistanceMM)Reject("surface motion/rotation bound or distance regression for label "+std::to_string(id));
    for(std::size_t i=0;i<source.size();++i){fitFixed.push_back(source[i]);fitMoving.push_back(rigid->TransformPoint(mapped[i]));}
    ROIRigidMap piece;piece.label=id;piece.correction=rigid;piece.complete=Compose(rigid,upstream);
    piece.completeIsRigid=true;
    for(const auto & p:source){const auto j=SpatialJacobian(piece.complete,p);const auto gram=j.GetVnlMatrix().transpose()*j.GetVnlMatrix();
      for(unsigned a=0;a<3;++a)for(unsigned b=0;b<3;++b)if(std::abs(gram[a][b]-(a==b?1.:0.))>1e-5)piece.completeIsRigid=false;
      if(std::abs(vnl_det(j.GetVnlMatrix())-1)>1e-5)piece.completeIsRigid=false;
    }
    result.pieces.push_back(piece);
    // Same count per label: large ROIs must not dominate global alignment.
    for(std::size_t j=0;j<balanced;++j){const auto i=j*(source.size()-1)/(balanced-1);globalFixed.push_back(source[i]);globalMoving.push_back(piece.complete->TransformPoint(source[i]));}
    result.iterations+=iterations;
    result.report["labels"].push_back({{"id",id},{"status","bounded_candidate"},{"map_role","proper rigid correction after upstream"},{"complete_map_is_rigid_on_samples",piece.completeIsRigid},{"complete_map",HistoryTransformIdentity(piece.complete)},{"fixed_points",source.size()},{"moving_points",target.size()},
      {"iterations",iterations},{"nearest_surface_rms_before_mm",before},{"nearest_surface_rms_after_mm",best},
      {"maximum_correction_mm",motion},{"rotation_degrees",degrees},{"rigid_parameters",std::vector<double>(rigid->GetParameters().begin(),rigid->GetParameters().end())},
      {"rigid_fixed_parameters",std::vector<double>(rigid->GetFixedParameters().begin(),rigid->GetFixedParameters().end())}});
  }
  result.global=LandmarkLinearTransform(globalKind,globalFixed,globalMoving);
  if(vnl_det(result.global->GetMatrix().GetVnlMatrix())<=0)Reject("improper global anatomical map");
  double globalError=0,upstreamError=0;
  for(std::size_t i=0;i<globalFixed.size();++i){globalError+=result.global->TransformPoint(globalFixed[i]).SquaredEuclideanDistanceTo(globalMoving[i]);upstreamError+=upstream->TransformPoint(globalFixed[i]).SquaredEuclideanDistanceTo(globalMoving[i]);}
  result.report["global"]={{"type",ToString(globalKind)},{"label_balanced",true},{"points_per_label",balanced},
    {"parameters",std::vector<double>(result.global->GetParameters().begin(),result.global->GetParameters().end())},
    {"fixed_parameters",std::vector<double>(result.global->GetFixedParameters().begin(),result.global->GetFixedParameters().end())},
    {"correspondence_rms_mm",std::sqrt(globalError/globalFixed.size())},{"upstream_correspondence_rms_mm",std::sqrt(upstreamError/globalFixed.size())}};
  if(!spline){result.report["execution"]="CPU ITK contours, per-label rigid ICP and label-balanced global landmark fit";result.report["status"]="candidate";result.report["output"]="complete global anatomical map; QC required";return result;}
  const std::size_t surfaceCount=fitFixed.size();const auto region=fixed->GetLargestPossibleRegion();
  for(unsigned z=0;z<settings.anchorGrid;++z)for(unsigned y=0;y<settings.anchorGrid;++y)for(unsigned x=0;x<settings.anchorGrid;++x){
    const unsigned coordinate[3]={x,y,z};itk::ContinuousIndex<double,3> index;
    for(unsigned a=0;a<3;++a)index[a]=region.GetIndex()[a]+double(region.GetSize()[a]-1)*coordinate[a]/(settings.anchorGrid-1);
    PointType p;fixed->TransformContinuousIndexToPhysicalPoint(index,p);QualityLabels::IndexType li;
    if(fixedLabels->TransformPhysicalPointToIndex(p,li)&&fixedLabels->GetBufferedRegion().IsInside(li)&&fixedLabels->GetPixel(li))continue;
    const auto q=upstream->TransformPoint(p);Finite(q);fitFixed.push_back(p);fitMoving.push_back(q);
  }
  if(spline->GetNumberOfParameters()>300000)throw std::invalid_argument("roi_surface: grid exceeds 300000 coefficient parameter limit; use a coarser grid");
  std::vector<VectorType> displacements;for(std::size_t i=0;i<fitFixed.size();++i)displacements.push_back(fitMoving[i]-fitFixed[i]);
  result.fit=FitBSplineDisplacements(spline,fitFixed,displacements,settings.fitDamping,settings.fitIterations);
  for(double value:spline->GetParameters())if(!std::isfinite(value))Reject("nonfinite fitted coefficients");
  if(result.fit.maxErrorMM>settings.maximumFitErrorMM)Reject("B-spline fit exceeds maximum_fit_error_mm");
  result.transform=spline;result.report["status"]="candidate";result.report["surface_constraints"]=surfaceCount;
  result.report["anchor_constraints"]=fitFixed.size()-surfaceCount;result.report["fit_rms_mm"]=result.fit.rmsErrorMM;result.report["fit_max_mm"]=result.fit.maxErrorMM;
  result.report["fit_iterations"]=result.fit.iterations;result.report["anchors"]="soft constraints retaining upstream map outside nonzero ROIs; no exact exterior or rigidity guarantee";
  return result;
}
} // namespace mplus
