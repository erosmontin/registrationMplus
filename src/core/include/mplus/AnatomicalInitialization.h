#pragma once
#include "mplus/Registration.h"
#include "mplus/DeformationQuality.h"
namespace mplus {
struct AnatomicalInitializationSettings {
 // Legacy is the unchanged explicit registration path. Auto is used by calibration.
 std::string strategy="legacy";
 bool roiSurfaceSeed=false;
 double seedGridSpacingMM=30;
 unsigned iterations=12,maximumSide=48;
 double minimumDice=.1,maximumASSDMM=10,maximumHD95MM=30,maximumMotionMM=200,maximumRotationDegrees=45;
 void Validate()const{
  if(strategy!="legacy"&&strategy!="auto"&&strategy!="roi"&&strategy!="image")throw std::invalid_argument("initialization strategy: legacy, auto, roi or image required");
  if(!std::isfinite(seedGridSpacingMM)||seedGridSpacingMM<=0)throw std::invalid_argument("seed_grid_spacing_mm must be positive finite");
  if(iterations>64||maximumSide<8||maximumSide>96)throw std::invalid_argument("initialization requires <=64 iterations and maximum_side 8..96");
  for(double x:{minimumDice,maximumASSDMM,maximumHD95MM,maximumMotionMM,maximumRotationDegrees})if(!std::isfinite(x)||x<0)throw std::invalid_argument("invalid anatomical initialization threshold");
  if(minimumDice>1||maximumRotationDegrees>180||maximumMotionMM<=0)throw std::invalid_argument("invalid anatomical initialization range");
 }
};
struct AnatomicalInitializationResult {
 LinearTransform::Pointer transform;
 HistoryJson report=HistoryJson::object();
 bool guidanceUsable=false;
 QualityLabels::ConstPointer fixedLabels,movingLabels;
};
inline HistoryJson InitializationTransformJson(const LinearTransform * t){return {{"type",t->GetTransformTypeAsString()},{"parameters",std::vector<double>(t->GetParameters().begin(),t->GetParameters().end())},{"fixed_parameters",std::vector<double>(t->GetFixedParameters().begin(),t->GetFixedParameters().end())},{"convention","fixed to moving physical mm"}};}
namespace anatomical_initialization_detail {
inline auto LabelMoments(const QualityLabels * labels,const itk::ImageBase<3> * image){
 std::map<short,roi_quality_detail::Moments> result;
 if(!labels)return result;
 const auto area=image->GetLargestPossibleRegion();
 for(itk::ImageRegionConstIteratorWithIndex<QualityLabels> it(labels,labels->GetBufferedRegion());!it.IsAtEnd();++it)if(it.Get()){
  if(it.Get()<0)throw std::invalid_argument("negative anatomical ROI labels are unsupported");
  PhysicalPoint point;labels->TransformIndexToPhysicalPoint(it.GetIndex(),point);itk::ContinuousIndex<double,3> q;image->TransformPhysicalPointToContinuousIndex(point,q);
  for(unsigned a=0;a<3;++a)if(!std::isfinite(q[a])||q[a]<area.GetIndex()[a]-.5-1e-8||q[a]>area.GetUpperIndex()[a]+.5+1e-8)throw std::invalid_argument("ROI support lies outside its associated image physical domain");
  result[it.Get()].Add(point);
 }
 return result;
}
inline PhysicalPoint Centre(const roi_quality_detail::Moments & moments){PhysicalPoint p;for(unsigned a=0;a<3;++a)p[a]=moments.mean[a];return p;}
inline bool Constrained(const std::vector<PhysicalPoint> & points){
 if(points.size()<3)return false;
 roi_quality_detail::Moments moments;for(const auto & p:points)moments.Add(p);const auto shape=moments.Shape();return shape[1]>1e-4; // two independent centroid directions; never guess a principal-axis sign
}
}
template<class Image> AnatomicalInitializationResult SelectAnatomicalInitializer(const Image * fixed,const Image * moving,const QualityLabels * fixedLabels,const QualityLabels * movingLabels,const AnatomicalInitializationSettings & settings){
 settings.Validate();if(!fixed||!moving)throw std::invalid_argument("initialization requires images");
 AnatomicalInitializationResult result;result.transform=MakeLinearTransform(TransformKind::Rigid);InitializeLinearTransform(result.transform.GetPointer(),Initializer::Geometry,fixed,moving);
 result.report={{"requested",settings.strategy},{"selected","image_geometry"},{"guidance_usable",false},{"fallback_reason",""},{"attempts",HistoryJson::array()},{"scores_are_guidance",true},{"execution","CPU physical ROI statistics, ITK rigid initialization and native label-distance refinement"}};
 const auto finish=[&](){result.report["guidance_usable"]=result.guidanceUsable;result.report["transform"]=InitializationTransformJson(result.transform);if(settings.strategy=="roi"&&result.report["selected"].template get<std::string>().find("roi_")!=0)throw std::runtime_error("required ROI initialization failed: "+result.report.value("fallback_reason",std::string()));return result;};
 if(!fixedLabels||!movingLabels){result.report["fallback_reason"]="paired ROIs unavailable";return finish();}
 std::map<short,roi_quality_detail::Moments> fm,mm;
 try{fm=anatomical_initialization_detail::LabelMoments(fixedLabels,fixed);mm=anatomical_initialization_detail::LabelMoments(movingLabels,moving);if(fm.empty()||fm.size()!=mm.size())throw std::invalid_argument("empty or mismatched corresponding ROI labels");for(const auto & p:fm)if(p.second.count<4||!mm.count(p.first)||mm.at(p.first).count<4)throw std::invalid_argument("missing corresponding ROI or insufficient nonempty support");}
 catch(const std::invalid_argument & e){result.report["fallback_reason"]=e.what();return finish();}
 const auto normalize=[](const QualityLabels * labels,const itk::ImageBase<3> * image)->QualityLabels::ConstPointer{if(labels->GetLargestPossibleRegion()==image->GetLargestPossibleRegion()&&labels->GetOrigin()==image->GetOrigin()&&labels->GetSpacing()==image->GetSpacing()&&labels->GetDirection()==image->GetDirection())return labels;return WarpLabels(labels,itk::IdentityTransform<double,3>::New(),image).GetPointer();};
 result.fixedLabels=normalize(fixedLabels,fixed);result.movingLabels=normalize(movingLabels,moving);
 auto normalizedFixed=anatomical_initialization_detail::LabelMoments(result.fixedLabels,fixed),normalizedMoving=anatomical_initialization_detail::LabelMoments(result.movingLabels,moving);
 if(normalizedFixed.size()!=fm.size()||normalizedMoving.size()!=mm.size()||std::any_of(normalizedFixed.begin(),normalizedFixed.end(),[](const auto & p){return p.second.count<4;})||std::any_of(normalizedMoving.begin(),normalizedMoving.end(),[](const auto & p){return p.second.count<4;})){result.report["fallback_reason"]="ROI disappears on associated image grid";return finish();}
 fm=std::move(normalizedFixed);mm=std::move(normalizedMoving);fixedLabels=result.fixedLabels;movingLabels=result.movingLabels;
 result.guidanceUsable=true;
 if(settings.strategy=="image"){result.report["reason"]="explicit image initialization override";return finish();}
 unsigned shrink=1;for(const Image * image:{fixed,moving})for(unsigned a=0;a<3;++a)shrink=std::max(shrink,unsigned(std::ceil(double(image->GetLargestPossibleRegion().GetSize()[a])/settings.maximumSide)));
 auto reference=MakeLevelImage<Image>(fixed,Level{shrink,0});result.report["evaluation_geometry"]=HistoryGeometry(reference);result.report["label_weighting"]="equal mean contribution per corresponding label";
 std::map<short,TissueQualityCriteria> criteria;for(const auto & entry:fm){auto & c=criteria[entry.first];c.minimumDice=settings.minimumDice;c.maximumASSDMM=settings.maximumASSDMM;c.maximumHD95MM=settings.maximumHD95MM;}
 double best=-std::numeric_limits<double>::infinity();bool anatomical=false;
 const auto assess=[&](const std::string & name,const LinearTransform * candidate,bool isAnatomical){
  HistoryJson attempt={{"name",name}};double motion=0;for(const auto & p:ConvergenceProbes(reference.GetPointer(),27))motion=std::max(motion,p.EuclideanDistanceTo(candidate->TransformPoint(p)));
  const auto matrix=candidate->GetMatrix();double trace=0;for(unsigned a=0;a<3;++a)trace+=matrix[a][a];const double degrees=std::acos(std::clamp((trace-1)/2,-1.,1.))*180/std::acos(-1.);
  bool valid=motion<=settings.maximumMotionMM&&degrees<=settings.maximumRotationDegrees&&std::abs(vnl_det(matrix.GetVnlMatrix())-1)<1e-6;double score=0;
  const auto reports=EvaluateROIs(candidate,reference,fixedLabels,movingLabels,criteria);
  for(const auto & item:reports){const auto & q=item.second;valid=valid&&q.defined&&q.dice>=settings.minimumDice&&q.assdMM<=settings.maximumASSDMM&&q.hd95MM<=settings.maximumHD95MM;score+=(q.dice-.005*q.assdMM-.001*q.hd95MM)/reports.size();attempt["tissues"][std::to_string(item.first)]={{"defined",q.defined},{"dice",q.dice},{"assd_mm",q.assdMM},{"hd95_mm",q.hd95MM}};}
  attempt["acceptable"]=valid;attempt["score"]=score;attempt["maximum_probe_motion_mm"]=motion;attempt["rotation_degrees"]=degrees;result.report["attempts"].push_back(attempt);
  if((valid&&score>best+1e-12)||(valid&&isAnatomical&&!anatomical&&score>=best-1e-12)){best=score;result.transform=candidate->Clone();result.report["selected"]=name;anatomical=isAnatomical;}
 };
 assess("image_geometry",result.transform,false);
 std::vector<PhysicalPoint> fp,mp;PhysicalPoint fc,mc;fc.Fill(0);mc.Fill(0);for(const auto & entry:fm){const auto f=anatomical_initialization_detail::Centre(entry.second),m=anatomical_initialization_detail::Centre(mm.at(entry.first));fp.push_back(f);mp.push_back(m);for(unsigned a=0;a<3;++a){fc[a]+=f[a]/fm.size();mc[a]+=m[a]/fm.size();}}
 auto translation=itk::VersorRigid3DTransform<double>::New();translation->SetIdentity();translation->SetCenter(fc);translation->SetTranslation(mc-fc);assess("roi_centroids_translation",translation,true);
 if(anatomical_initialization_detail::Constrained(fp)&&anatomical_initialization_detail::Constrained(mp)){auto rotation=LandmarkLinearTransform(TransformKind::Rigid,fp,mp);assess("roi_centroids_rigid",rotation,true);}
 else result.report["orientation_note"]="centroid directions underconstrained; no ambiguous principal-axis rotation proposed";
 if(settings.iterations){
  auto stage=Stage{};stage.name="roi_initialization_refinement";stage.kind=TransformKind::Rigid;stage.levels={{shrink,0}};stage.metric.mi={0,0,0};stage.metric.label.kappa=stage.metric.label.kappaDerivative=1;stage.metric.label.sampling=1;stage.metric.consistentSpatialDerivatives=true;stage.metric.threads=1;stage.linear.scales=ParameterScales::PhysicalShift;stage.linear.iterations=settings.iterations;stage.linear.maximumStep=.5;stage.linear.minimumStep=.01;
  double total=0;for(const auto & p:fm)total+=p.second.count;for(const auto & p:fm)stage.metric.label.kappaWeights[p.first]=total/(fm.size()*p.second.count);
  Registration<Image> registration;registration.SetFixedImage(fixed);registration.SetMovingImage(moving);registration.SetFixedLabels(fixedLabels);registration.SetMovingLabels(movingLabels);registration.SetInitialTransform(result.transform);registration.AddStage(stage);
  try{const auto refined=registration.Run();auto rigid=MakeLinearTransform(TransformKind::Rigid);const auto * part=dynamic_cast<const LinearTransform *>(refined.transform->GetNthTransformConstPointer(0));if(!part)throw std::runtime_error("ROI rigid refinement returned unexpected transform");CopyLinearTransform(part,rigid);assess("roi_distance_rigid",rigid,true);for(const auto & r:refined.reports)result.report["refinement_reports"].push_back({{"stop",r.stopCondition},{"evaluations",r.evaluations},{"seconds",r.seconds},{"execution",r.execution}});}
  catch(const itk::ExceptionObject & e){result.report["refinement_error"]=e.GetDescription();}
 }
 if(settings.roiSurfaceSeed){
  try{ROISurfaceSettings surface;const auto pieces=RegisterROISurfaces(fixed,moving,fixedLabels,movingLabels,result.transform,nullptr,surface);
    result.report["per_roi_rigid"]=pieces.report;assess("roi_surfaces_global",pieces.global,true);}
  catch(const BudgetExhausted &){throw;}
  catch(const std::runtime_error & e){if(std::string(e.what()).find("ROI surface rejected:")!=0)throw;result.report["surface_fallback_reason"]=e.what();}
 }
 if(!anatomical)result.report["fallback_reason"]=std::isfinite(best)?"ROI candidates did not improve an acceptable image reference":"no ROI candidate passed initialization overlap/surface/motion checks";
 result.report["acceptable_on_screening_grid"]=std::isfinite(best);return finish();
}
}
