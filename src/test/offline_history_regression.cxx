#include <array>
#include "mplus/Config.h"
#include "mplus/HistoryReplay.h"
#include "core_phantom.h"
#include <iostream>
#include <set>
void Require(bool x,const char * message){if(!x)throw std::runtime_error(message);}
mplus::HistoryJson Load(const std::string & path){std::ifstream in(path);mplus::HistoryJson j;in>>j;return j;}
// Affected-only continuation: reuse saved native states and original tiny inputs.
// No optimizer or registration is invoked. The source manifest stays untouched.
void TestAsyncReplay(const std::string & reference,const std::string & output){
 namespace fs=std::filesystem;
 Require(!fs::exists(output),"use a new async replay output directory");
 auto source=Load(reference+"/index.json");
 Require(source["status"]=="completed"&&source["frames"].size()<60,"expected bounded complete tiny reference history");
 auto fixed=mplus::ReadImage<phantom::ImageType>((fs::path(reference)/source["inputs"]["fixed"]["snapshot"].get<std::string>()).string());
 auto moving=mplus::ReadImage<phantom::ImageType>((fs::path(reference)/source["inputs"]["moving"]["snapshot"].get<std::string>()).string());
 std::vector<mplus::TransformType::Pointer> states;
 for(const auto & frame:source["frames"]){Require(frame["direction"]=="forward","tiny replay expects forward history");states.push_back(mplus::ReplayHistoryCheckpoint(reference,frame));}
 Require(source["frames"].back()["event"]=="termination","reference returned state missing");
 for(bool constrained:{false,true}){
  mplus::DebugSettings settings;settings.enabled=settings.asynchronous=settings.snapshotInputs=true;
  settings.maximumFrames=64;settings.maximumQueuedFrames=constrained?4:64;
  settings.maximumQueuedBytes=32*1024*1024;settings.everyIterations=1;
  settings.directory=output+(constrained?"/constrained":"/complete");
  mplus::RegistrationHistory<phantom::ImageType> recorder(settings);recorder.AddDomain("forward",fixed,moving,nullptr,nullptr);
  const auto emit=[&](unsigned i){const auto & frame=source["frames"][i];recorder.Emit("forward",states[i],frame["stage"],frame["level"],frame["reported_iteration"],frame["objective"].is_number()?frame["objective"].get<double>():NAN,frame["event"],frame["metadata"]);};
  // Deliberately prevent the writer from draining during the entire burst;
  // completeness no longer depends on disk/CPU scheduling winning a race.
  {std::lock_guard<std::recursive_mutex> hold(mplus::TransformIOMutex());for(unsigned i=0;i+1<states.size();++i)emit(i);}
  emit(states.size()-1);recorder.Finish();
  auto result=Load(settings.directory+"/index.json");const auto & queue=result["asynchronous"];
  Require(queue["peak_queued_frames"].get<unsigned>()<=settings.maximumQueuedFrames,"queue frame bound exceeded");
  Require(queue["peak_charged_queue_bytes"].get<std::size_t>()<=settings.maximumQueuedBytes,"queue byte bound exceeded");
  if(constrained)Require(result["status"]=="incomplete"&&queue["lost_required"].get<unsigned>()>0,"essential loss hidden");
  else Require(result["status"]=="completed"&&queue["lost_required"]==0,"sufficient bounded queue lost essential history");
  Require(result["frames"].back()["event"]=="termination"&&result["frames"].back()["replayable"],"exact returned state missing");
  auto final=mplus::ReplayHistoryCheckpoint(settings.directory,result["frames"].back());
  for(const auto & p:mplus::ConvergenceProbes(fixed.GetPointer(),27))Require(final->TransformPoint(p).EuclideanDistanceTo(states.back()->TransformPoint(p))<1e-12,"async returned map changed");
  std::cout<<(constrained?"constrained":"complete")<<" async replay: status="<<result["status"]<<" lost_required="<<queue["lost_required"]<<" frames_peak="<<queue["peak_queued_frames"]<<" final map exact\n";
 }
}
int main(int argc,char ** argv){try{
 if(argc==4&&std::string(argv[1])=="--async-replay"){TestAsyncReplay(argv[2],argv[3]);return 0;}
 const std::string root=argc>1?argv[1]:"offline-history-test";std::filesystem::remove_all(root);std::filesystem::create_directories(root);
 auto moving=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);auto known=itk::AffineTransform<double,3>::New();known->SetIdentity();itk::Vector<double,3> shift;shift.Fill(.15);known->SetTranslation(shift);known->Rotate3D(itk::Vector<double,3>(std::array<double,3>{{0,0,1}}),.03);auto fixed=phantom::Sample<phantom::ImageType>(16,2,[&](auto p){return known->TransformPoint(p);},phantom::Intensity);
 mplus::PairRegistration<> registration;registration.SetFixedImage(fixed);registration.SetMovingImage(moving);registration.SetInitialTransform(known);
 for(auto family:{mplus::TransformKind::Rigid,mplus::TransformKind::Affine,mplus::TransformKind::Rigid,mplus::TransformKind::Similarity,mplus::TransformKind::BSpline}){auto stage=mplus::DefaultStage(family);stage.name="repeated";stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.threads=1;stage.metric.overlapPaddingMM=2;stage.linear.iterations=family==mplus::TransformKind::Affine?0:1;stage.levels=registration.GetStages().empty()?std::vector<mplus::Level>{{2,0},{1,0}}:std::vector<mplus::Level>{{1,0}};stage.bspline.iterations=1;stage.bspline.evaluations=3;stage.bspline.gridSpacingMM=12;stage.bspline.borderKnots=1;stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;registration.AddStage(stage);}
 const auto begin=std::chrono::steady_clock::now();auto off=registration.Run();const double offSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();mplus::PairSettings settings;settings.debug.enabled=true;settings.debug.snapshotInputs=true;settings.debug.directory=root+"/history";settings.debug.everyIterations=1;settings.debug.maximumFrames=40;registration.SetPairSettings(settings);const auto onStart=std::chrono::steady_clock::now();auto on=registration.Run();const double onSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-onStart).count();Require(on.reports.size()==off.reports.size(),"report count changed");for(unsigned i=0;i<on.reports.size();++i)Require(on.reports[i].evaluations==off.reports[i].evaluations&&on.reports[i].value==off.reports[i].value,"recording changed optimizer trajectory");
 auto manifest=Load(root+"/history/index.json");Require(manifest["status"]=="completed","history incomplete");Require(manifest["frames"].back()["event"]=="termination","final checkpoint missing");auto replay=mplus::ReplayHistoryCheckpoint(root+"/history",manifest["frames"].back());double error=0,mapping=0;for(double x:{-8.,0.,8.})for(double y:{-8.,0.,8.})for(double z:{-8.,0.,8.}){phantom::Point p;p[0]=x;p[1]=y;p[2]=z;error=std::max({error,replay->TransformPoint(p).EuclideanDistanceTo(on.transform->TransformPoint(p)),off.transform->TransformPoint(p).EuclideanDistanceTo(on.transform->TransformPoint(p))});mapping+=on.transform->TransformPoint(p).SquaredEuclideanDistanceTo(known->TransformPoint(p));}Require(error<1e-12,"full final replay/trajectory mismatch");std::set<unsigned> stages;unsigned id=0;for(const auto & r:manifest["frames"]){Require(r["id"]==id++,"history chronology");if(r["event"]=="stage_start")stages.insert(r["stage_id"].get<unsigned>());Require(r.value("replayable",false),"unexpected missing state");mplus::ReplayHistoryCheckpoint(root+"/history",r);}Require(stages.size()==5,"repeated stages not uniquely identified");for(const auto & p:std::filesystem::directory_iterator(root+"/history"))Require(p.path().extension()!=".gz","engine generated compressed debug images");
 // One matched asynchronous run reuses exactly the same tiny pipeline.
 // This fixture requires complete chronology. Cover its entire finite burst
 // even when serialization cannot drain until optimization has finished.
 // Production's bounded nonblocking drop/incomplete policy stays unchanged.
 settings.debug.maximumQueuedFrames=64;
 settings.debug.asynchronous=true;settings.debug.directory=root+"/async";registration.SetPairSettings(settings);
 const auto asyncStart=std::chrono::steady_clock::now();auto asynchronous=registration.Run();const double asyncSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-asyncStart).count();
 for(unsigned i=0;i<off.reports.size();++i)Require(asynchronous.reports[i].evaluations==off.reports[i].evaluations&&asynchronous.reports[i].value==off.reports[i].value,"async changed evaluations/objective");
 auto asynchronousManifest=Load(root+"/async/index.json");Require(asynchronousManifest["status"]=="completed","async history incomplete");
 auto asyncReturned=mplus::ReplayHistoryCheckpoint(root+"/async",asynchronousManifest["frames"].back());
 for(const auto & probe:mplus::ConvergenceProbes(fixed.GetPointer(),27))Require(asyncReturned->TransformPoint(probe).EuclideanDistanceTo(off.transform->TransformPoint(probe))<1e-12,"async final map/replay changed");
 Require(asynchronousManifest["asynchronous"]["peak_charged_queue_bytes"].get<std::size_t>()<=settings.debug.maximumQueuedBytes,"async queue RAM unbounded");
 std::cout<<"matched async_seconds "<<asyncSeconds<<" queue "<<asynchronousManifest["asynchronous"]<<'\n';
 // Hold only the serialization mutex to force bounded backpressure. Optional
 // frames may drop, but immutable initial and exact returned maps must survive.
 auto saturation=settings.debug;saturation.snapshotInputs=false;saturation.maximumQueuedFrames=4;saturation.maximumQueuedBytes=65536;saturation.directory=root+"/saturation";
 mplus::RegistrationHistory<phantom::ImageType> queued(saturation);queued.AddDomain("forward",fixed,moving,nullptr,nullptr);
 auto mutableState=itk::AffineTransform<double,3>::New();mutableState->SetIdentity();
 {std::lock_guard<std::recursive_mutex> hold(mplus::TransformIOMutex());queued.Emit("forward",mutableState,"queue",0,0,NAN,"initialization");
 for(unsigned i=1;i<=100;++i){itk::Vector<double,3> t;t.Fill(i*.01);mutableState->SetTranslation(t);queued.Emit("forward",mutableState,"queue",0,i,NAN,"iteration");}}
 queued.Emit("forward",mutableState,"returned",0,0,NAN,"termination");queued.Finish();auto saturated=Load(root+"/saturation/index.json");
 Require(saturated["asynchronous"]["dropped_optional"].get<unsigned>()>0,"queue saturation not exercised");
 auto queuedInitial=mplus::ReplayHistoryCheckpoint(root+"/saturation",saturated["frames"].front());auto queuedFinal=mplus::ReplayHistoryCheckpoint(root+"/saturation",saturated["frames"].back());
 for(const auto & probe:mplus::ConvergenceProbes(fixed.GetPointer(),8)){Require(queuedInitial->TransformPoint(probe).EuclideanDistanceTo(probe)<1e-12,"writer retained mutable transform state");Require(queuedFinal->TransformPoint(probe).EuclideanDistanceTo(mutableState->TransformPoint(probe))<1e-12,"queue lost final flush");}
 auto broken=settings.debug;broken.snapshotInputs=false;broken.directory=root+"/writer_failure";mplus::RegistrationHistory<phantom::ImageType> brokenWriter(broken);brokenWriter.AddDomain("forward",fixed,moving,nullptr,nullptr);
 std::filesystem::create_directory(broken.directory+"/checkpoint_000000.h5.tmp.h5");brokenWriter.Emit("forward",mutableState,"failure",0,0,NAN,"initialization");brokenWriter.Finish();
 Require(Load(broken.directory+"/index.json")["status"]=="incomplete","writer failure masqueraded as complete replay");
 // Noncommuting composed maps, both directions and SVF coefficients use native replay.
 mplus::DebugSettings s;s.enabled=true;s.directory=root+"/states";s.maximumFrames=20;s.maximumQueuedFrames=64;mplus::RegistrationHistory<phantom::ImageType> recorder(s);recorder.AddDomain("forward",fixed,moving,nullptr,nullptr);recorder.AddDomain("backward",moving,fixed,nullptr,nullptr);auto translation=itk::AffineTransform<double,3>::New();translation->SetIdentity();translation->Translate(itk::Vector<double,3>(std::array<double,3>{{2,0,0}}));auto total=mplus::Compose(known,translation);recorder.Emit("forward",total,"compose",0,0,NAN,"level");auto reverse=mplus::InvertTransform(total,fixed,moving);recorder.Emit("backward",reverse.transform,"compose",0,0,NAN,"level");
 mplus::Stage flow;flow.kind=mplus::TransformKind::SVF;flow.metric.mi={0,0,0};flow.metric.mse={1,1,1};flow.metric.threads=1;flow.bspline.gridSpacingMM=12;flow.bspline.borderKnots=1;flow.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;flow.svf.squaringSteps=3;mplus::FlowDirection<phantom::ImageType> direction;direction.Initialize(fixed,moving,flow,nullptr,nullptr,nullptr,nullptr,known);auto p=direction.velocity.spline->GetParameters();for(unsigned i=0;i<p.Size();++i)p[i]=.17+.02*std::sin(.73*i);direction.Integrate(p);auto state=mplus::Compose(known,direction.velocity.spline);mplus::HistoryJson metadata={{"representation","svf_velocity"},{"svf_grid",mplus::HistoryGeometry(direction.velocity.grid.geometry)},{"squaring_steps",3}};recorder.Emit("forward",state,"svf",0,0,NAN,"level",metadata);auto states=Load(root+"/states/index.json");auto integrated=mplus::ReplayHistoryCheckpoint(root+"/states",states["frames"].back());for(double x:{-8.,0.,8.}){phantom::Point q;q.Fill(x);Require(integrated->TransformPoint(q).EuclideanDistanceTo(direction.transform->TransformPoint(q))<1e-12,"SVF coefficient replay differs");}auto backwards=mplus::ReplayHistoryCheckpoint(root+"/states",states["frames"][3]);phantom::Point q;q.Fill(0);Require(backwards->TransformPoint(total->TransformPoint(q)).EuclideanDistanceTo(q)<1e-10,"directional composed replay");
 // The existing SVF state also supplies the compact exact final native payload.
 auto inverseKnown=itk::AffineTransform<double,3>::New();known->GetInverse(inverseKnown);
 auto finishedFlow=mplus::FinishFlow(direction,moving.GetPointer(),inverseKnown,true);
 Require(bool(finishedFlow.nativeHistory),"SVF compact final state missing");
 recorder.Emit("forward",finishedFlow.nativeHistory,"svf_returned",0,0,NAN,"termination",finishedFlow.historyMetadata);
 auto flowManifest=Load(root+"/states/index.json");auto flowReplay=mplus::ReplayHistoryCheckpoint(root+"/states",flowManifest["frames"].back());
 for(const auto & probe:mplus::ConvergenceProbes(fixed.GetPointer(),8))Require(flowReplay->TransformPoint(probe).EuclideanDistanceTo(finishedFlow.forward->TransformPoint(probe))<1e-12,"SVF compact final replay differs");
 // Rollback event references the last accepted complete map, not rejected residuals.
 recorder.Emit("forward",total,"rejected",0,0,NAN,"rejected_stage");recorder.Emit("forward",known,"rejected",0,0,NAN,"rollback");recorder.Emit("forward",known,"returned",0,0,NAN,"termination");recorder.Finish();states=Load(root+"/states/index.json");auto returned=mplus::ReplayHistoryCheckpoint(root+"/states",states["frames"].back());Require(returned->TransformPoint(q).EuclideanDistanceTo(known->TransformPoint(q))<1e-12,"rollback replay");
 // Config validation and honest insufficient-budget histories require no optimization.
 bool negativeRejected=false;try{mplus::ParseConfig(mplus::Json{{"registration",{{"debug",{{"maximum_queued_bytes",-1}}}}}});}catch(const mplus::ConfigError &){negativeRejected=true;}Require(negativeRejected,"negative queue budget accepted");
 auto config=mplus::ParseConfig(mplus::Json{{"registration",{{"debug",{{"enabled",true},{"directory",root+"/config_only"},{"snapshot_inputs",true},{"maximum_bytes",1048576}}}}}});Require(config.registration.debug.snapshotInputs&&config.registration.debug.maximumBytes==1048576,"history JSON options");mplus::DebugSettings small=s;small.directory=root+"/limited";small.maximumFrames=4;mplus::RegistrationHistory<phantom::ImageType> limited(small);limited.AddDomain("forward",fixed,moving,nullptr,nullptr);for(unsigned i=0;i<6;++i){auto state=itk::AffineTransform<double,3>::New();state->SetIdentity();state->Translate(itk::Vector<double,3>(std::array<double,3>{{double(i),0,0}}));limited.Emit("forward",state,"budget",0,0,NAN,"stage_start");}limited.Emit("forward",known,"returned",0,0,NAN,"termination");limited.Finish();auto budget=Load(root+"/limited/index.json");Require(budget["status"]=="incomplete"&&budget["checkpoint_files"].get<unsigned>()<=4,"budget misreported");Require(budget["frames"].back().value("replayable",false),"final checkpoint reservation lost");
 // Exercise native symmetric capture and real QC-driven rollback with this same phantom.
 auto stage=mplus::DefaultStage(mplus::TransformKind::BSpline);stage.name="guarded";stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.threads=1;stage.bspline.gridSpacingMM=12;stage.bspline.borderKnots=1;stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;stage.bspline.iterations=1;stage.bspline.evaluations=3;stage.levels={{1,0}};
 mplus::PairRegistration<> joint;joint.SetFixedImage(moving);joint.SetMovingImage(moving);joint.AddStage(stage);mplus::PairSettings pair;pair.symmetric=true;pair.debug=s;pair.debug.snapshotInputs=false;pair.debug.asynchronous=true;pair.debug.directory=root+"/symmetric";joint.SetPairSettings(pair);auto symmetric=joint.Run();auto symmetry=Load(root+"/symmetric/index.json");Require(symmetry["status"]=="completed","symmetric history incomplete");for(const auto & r:symmetry["frames"])if(r["event"]=="termination"){auto t=mplus::ReplayHistoryCheckpoint(root+"/symmetric",r);Require(t->TransformPoint(q).EuclideanDistanceTo(q)<1e-12,"native symmetric replay");}
 mplus::PairRegistration<> rollback;rollback.SetFixedImage(moving);rollback.SetMovingImage(moving);pair.symmetric=false;pair.quality.enabled=true;pair.quality.rollback=true;pair.quality.minimumMappedFraction=.95;pair.debug.directory=root+"/rollback";rollback.SetPairSettings(pair);stage.bspline.bound=2;stage.bspline.lowerBound=0;stage.bspline.upperBound=1e-12;rollback.AddStage(stage);stage.bsplineInit=mplus::BSplineInit::Refine;stage.bspline.lowerBound=5;stage.bspline.upperBound=5.000001;rollback.AddStage(stage);auto accepted=rollback.Run();auto rejection=Load(root+"/rollback/index.json");bool seenRollback=false,seenRejected=false;for(const auto & r:rejection["frames"]){seenRollback|=r["event"]=="rollback";seenRejected|=r["event"]=="rejected_stage";}Require(seenRollback&&seenRejected&&!accepted.fallbacks.empty(),"real rollback chronology missing");auto checkpoint=mplus::ReplayHistoryCheckpoint(root+"/rollback",rejection["frames"].back());Require(checkpoint->TransformPoint(q).EuclideanDistanceTo(accepted.transform->TransformPoint(q))<1e-12,"real rollback final checkpoint differs");
 std::cout<<"history full composition, repeated stages, on/off trajectory, directional/SVF replay PASS\n"<<"off_seconds "<<offSeconds<<" on_seconds "<<onSeconds<<" recording_seconds "<<manifest["recording_seconds"]<<" artifact_bytes "<<manifest["artifact_bytes"]<<" mapping_rms_mm "<<std::sqrt(mapping/27)<<'\n';return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
