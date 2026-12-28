#pragma once
// Registration records native state only. All image rendering is offline.
#include "mplus/TransformOps.h"
#include "mplus/HistoryState.h"
#include <condition_variable>
#include <deque>
#include <thread>
#include "itkCommand.h"
#include "itkIdentityTransform.h"
#include "itkLBFGSBOptimizer.h"
#include "itkRegularStepGradientDescentOptimizer.h"
#include <nlohmann/json.hpp>
#include <filesystem>
#include <fstream>
#include <functional>
#include <chrono>
#include <iostream>
#include <memory>
#include <sstream>
#include <iomanip>
#include <type_traits>
#include <map>
namespace mplus {
using HistoryJson=nlohmann::ordered_json;
// Six-argument observers remain source compatible; recorders also receive metadata.
class DebugObserver {
 using Function=std::function<void(const TransformType *,const std::string &,unsigned,unsigned,double,const std::string &,const HistoryJson &)>;
 Function callback;
public:
 DebugObserver()=default;
 template<class F,std::enable_if_t<!std::is_same_v<std::decay_t<F>,DebugObserver>,int> =0> DebugObserver(F f){
  callback=[f=std::move(f)](auto t,const auto & s,unsigned l,unsigned i,double v,const auto & e,const HistoryJson & m){if constexpr(std::is_invocable_v<F,decltype(t),decltype(s),unsigned,unsigned,double,decltype(e),const HistoryJson &>)f(t,s,l,i,v,e,m);else f(t,s,l,i,v,e);};
 }
 explicit operator bool() const {return bool(callback);}
 void operator()(const TransformType * t,const std::string & s,unsigned l,unsigned i,double v,const std::string & e,const HistoryJson & m=HistoryJson::object()) const {if(callback)callback(t,s,l,i,v,e,m);}
};
struct DebugSettings {
 bool enabled=false,snapshotInputs=false,asynchronous=false;
 unsigned maximumQueuedFrames=16;std::size_t maximumQueuedBytes=32*1024*1024;
 std::string directory;
 unsigned maximumFrames=24,everyIterations=10;
 std::size_t maximumBytes=256*1024*1024;
 double spacingMM=4,motionMM=1,improvement=0,maximumSeconds=60,gridMM=10;
 HistoryJson configuration=HistoryJson::object();
 std::map<std::string,std::string> inputPaths; // provenance only; verified during replay
 void Validate() const {if(!enabled)return;if(asynchronous&&(maximumQueuedFrames<4||maximumQueuedFrames>256||maximumQueuedBytes<16384))throw std::invalid_argument("async history requires maximum_queued_frames 4..256 and maximum_queued_bytes >=16384");if(directory.empty()||maximumFrames<4||maximumBytes<16384)throw std::invalid_argument("debug requires directory, maximum_frames >= 4 and maximum_bytes >= 16384");for(double v:{spacingMM,motionMM,improvement,maximumSeconds,gridMM})if(!std::isfinite(v)||v<0)throw std::invalid_argument("invalid debug threshold");if(spacingMM<=0||gridMM<=0)throw std::invalid_argument("debug spacing_mm and grid_mm must be positive");}
};
inline HistoryJson HistoryGeometry(const itk::ImageBase<3> * image){HistoryJson j;for(unsigned a=0;a<3;++a){j["size"].push_back(image->GetLargestPossibleRegion().GetSize()[a]);j["index"].push_back(image->GetLargestPossibleRegion().GetIndex()[a]);j["spacing"].push_back(image->GetSpacing()[a]);j["origin"].push_back(image->GetOrigin()[a]);for(unsigned b=0;b<3;++b)j["direction"].push_back(image->GetDirection()[a][b]);}return j;}
inline std::string HistoryHash(const void * data,std::size_t n){std::uint64_t h=14695981039346656037ull;auto p=static_cast<const unsigned char *>(data);for(std::size_t i=0;i<n;++i){h^=p[i];h*=1099511628211ull;}std::ostringstream o;o<<std::hex<<h;return o.str();}
inline std::string HistoryFileHash(const std::string & path){std::ifstream in(path,std::ios::binary);if(!in)throw std::runtime_error("cannot read history artifact: "+path);std::uint64_t h=14695981039346656037ull;char buf[8192];while(in){in.read(buf,sizeof(buf));for(std::streamsize i=0;i<in.gcount();++i){h^=static_cast<unsigned char>(buf[i]);h*=1099511628211ull;}}std::ostringstream o;o<<std::hex<<h;return o.str();}
inline HistoryJson HistoryTransformIdentity(const TransformType * t){HistoryJson j={{"type",t->GetTransformTypeAsString()}};if(auto c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t)){for(unsigned i=0;i<c->GetNumberOfTransforms();++i)j["parts"].push_back(HistoryTransformIdentity(c->GetNthTransformConstPointer(i)));}else{auto & p=t->GetParameters();auto & f=t->GetFixedParameters();j["parameters"]=p.Size();j["fixed_parameters"]=f.Size();j["parameter_fingerprint"]=HistoryHash(p.data_block(),p.Size()*sizeof(double));j["fixed_fingerprint"]=HistoryHash(f.data_block(),f.Size()*sizeof(double));}return j;}
template<class Metric,class Params> void HistoryMetricMetadata(const Metric * metric,const Params & p,HistoryJson & out){out["sampling"]=metric->GetFixedSamplingDescription();const bool matches=metric->GetMetricDiagnosticParameters()==p;out["scalar_diagnostics_match_state"]=matches;if(matches&&metric->GetMetricDiagnostics()){out["metric_diagnostics"]=metric->GetMetricDiagnosticTerms();const auto & c=metric->GetCachedCompositionReport();for(const auto & item:c.weights)out["effective_weights"][item.first]={{"value",item.second.value},{"derivative",item.second.derivative},{"factor",item.second.factor}};for(const auto & item:c.cosines)out["gradient_cosines"][item.first]=item.second.defined?HistoryJson(item.second.value):HistoryJson(nullptr);}}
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

template<class TImage> class RegistrationHistory {
 using Labels=itk::Image<short,3>;
 struct Domain {std::vector<PhysicalPoint> probes,last;double value=NAN;unsigned stage=0,captureSequence=0;bool started=false,initialized=false;std::chrono::steady_clock::time_point time=std::chrono::steady_clock::now();};
 DebugSettings settings;std::map<std::string,Domain> domains;
 struct Pending {HistoryState state;std::string direction,stage,event;unsigned level=0,iteration=0;double value=NAN;HistoryJson metadata;std::size_t charge=0;bool essential=false;};
 std::unique_ptr<RegistrationHistory> synchronous;
 std::thread writer;
 std::mutex queueMutex,writerMutex;
 std::condition_variable ready;
 std::deque<Pending> pending;
 std::size_t queueBytes=0,peakQueueBytes=0;unsigned inFlight=0,peakQueueFrames=0,captureSequence=0,droppedOptional=0,lostRequired=0;
 bool closing=false,threadStarted=false;std::string writerError;
 HistoryJson gaps=HistoryJson::array();double captureSeconds=0,writerSeconds=0;
 void Gap(unsigned sequence,const std::string & reason,bool required){
   if(required)++lostRequired;else ++droppedOptional;
   if(gaps.size()<1024)gaps.push_back({{"capture_sequence",sequence},{"reason",reason},{"essential",required}});
 }
 void Work(){
   for(;;){Pending job;{
     std::unique_lock<std::mutex> lock(queueMutex);ready.wait(lock,[&](){return closing||!pending.empty();});
     if(pending.empty()){if(closing)return;continue;}job=std::move(pending.front());pending.pop_front();inFlight=1;
   }
   const auto begin=std::chrono::steady_clock::now();
   try{auto state=job.state.Restore();std::lock_guard<std::mutex> lock(writerMutex);
     synchronous->Emit(job.direction,state,job.stage,job.level,job.iteration,job.value,job.event,job.metadata,true);
     if(synchronous->failed)throw std::runtime_error("serialized history writer failed; see manifest warnings");
   }catch(const std::exception & e){std::lock_guard<std::mutex> lock(queueMutex);writerError=e.what();Gap(job.metadata["history_capture"]["sequence"].template get<unsigned>(),"writer failure: "+writerError,job.essential);}
   {std::lock_guard<std::mutex> lock(queueMutex);queueBytes-=job.charge;inFlight=0;ready.notify_all();writerSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();}
   }
 }
 void Enqueue(const std::string & direction,const TransformType * transform,const std::string & stage,unsigned level,unsigned iteration,double value,const std::string & event,const HistoryJson & metadata){
   const auto begin=std::chrono::steady_clock::now();
   try{
     auto & domain=domains.at(direction);
     if(!domain.initialized&&event!="initialization")Enqueue(direction,transform,stage,level,0,NAN,"initialization",metadata);
     domain.initialized=true;const auto now=std::chrono::steady_clock::now();
     const bool velocity=metadata.value("representation",std::string())=="svf_velocity";
     std::vector<PhysicalPoint> points;double squared=0;
     if(!velocity)for(const auto & p:domain.probes){points.push_back(transform->TransformPoint(p));if(!domain.last.empty())squared+=points.back().SquaredEuclideanDistanceTo(domain.last[points.size()-1]);}
     const double rms=points.empty()||domain.last.empty()?0:std::sqrt(squared/points.size());
     if(event=="iteration"&&!(settings.everyIterations&&iteration%settings.everyIterations==0)&&!(settings.motionMM>0&&rms>=settings.motionMM)&&!(settings.improvement>0&&std::isfinite(value)&&domain.value-value>=settings.improvement)&&!(settings.maximumSeconds>0&&std::chrono::duration<double>(now-domain.time).count()>=settings.maximumSeconds))return;
     if(event=="stage_start"){if(domain.started)++domain.stage;domain.started=true;}
     Pending job;job.direction=direction;job.stage=stage;job.level=level;job.iteration=iteration;job.value=value;job.event=event;job.essential=event!="iteration";job.metadata=metadata;
     const unsigned sequence=captureSequence++;
     job.metadata["history_capture"]={{"sequence",sequence},{"direction_sequence",domain.captureSequence++},{"seconds",std::chrono::duration<double>(now-start).count()},{"stage_id",domain.stage}};
     // Charge three native buffers (payload/restored state/serialization clone)
     // plus conservative metadata overhead. HDF5/allocator scratch is separate.
     job.charge=3*HistoryState::Estimate(transform)+16*job.metadata.dump().size()+4096;
     {
       std::unique_lock<std::mutex> lock(queueMutex);
       if(event=="termination"&&job.charge<=settings.maximumQueuedBytes)ready.wait(lock,[&](){return !writerError.empty()||queueBytes+job.charge<=settings.maximumQueuedBytes&&pending.size()+inFlight<settings.maximumQueuedFrames;});
       const std::size_t byteCapacity=event=="termination"?settings.maximumQueuedBytes:settings.maximumQueuedBytes/(1+std::min<unsigned>(2,domains.size()));
       const unsigned reserve=event=="termination"?0:std::min<unsigned>(2,domains.size());
       const unsigned capacity=settings.maximumQueuedFrames-reserve;
       if(job.essential)for(auto it=pending.begin();it!=pending.end()&&(pending.size()+inFlight+1>capacity||queueBytes+job.charge>byteCapacity);){
         if(!it->essential){Gap(it->metadata["history_capture"]["sequence"].template get<unsigned>(),"optional checkpoint coalesced for essential boundary",false);queueBytes-=it->charge;it=pending.erase(it);}else ++it;
       }
       if(!writerError.empty()||pending.size()+inFlight+1>capacity||job.charge>byteCapacity-std::min(queueBytes,byteCapacity)){
         Gap(sequence,writerError.empty()?"bounded history queue exhausted":"writer unavailable",job.essential);return;
       }
       // Snapshot only after selection and capacity checks. No mutable references
       // survive this call; the optimizer may change its parameters immediately.
       job.state=HistoryState::Capture(transform);queueBytes+=job.charge;
       peakQueueBytes=std::max(peakQueueBytes,queueBytes);peakQueueFrames=std::max<unsigned>(peakQueueFrames,pending.size()+inFlight+1);
       pending.push_back(std::move(job));
     }
     domain.last=std::move(points);domain.value=value;domain.time=now;ready.notify_one();
     captureSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
   }catch(const std::exception & e){std::lock_guard<std::mutex> lock(queueMutex);writerError=e.what();Gap(captureSequence++,"history capture failure: "+writerError,true);}
 }
 void CloseAsync(const std::string & failure={}) noexcept {
   if(finished)return;const auto begin=std::chrono::steady_clock::now();
   {std::lock_guard<std::mutex> lock(queueMutex);closing=true;}ready.notify_one();if(writer.joinable())writer.join();
   try{
     synchronous->manifest["asynchronous"]={{"requested",settings.asynchronous},{"writer_threads",threadStarted?1:0},{"maximum_queue_bytes",settings.maximumQueuedBytes},{"peak_charged_queue_bytes",peakQueueBytes},{"peak_queued_frames",peakQueueFrames},{"dropped_optional",droppedOptional},{"lost_required",lostRequired},{"gaps",gaps},{"capture_seconds",captureSeconds},{"writer_seconds",writerSeconds},{"drain_seconds",std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()},{"memory_scope","charged native payload/restoration/serialization buffers plus conservative metadata; excludes allocator/HDF5 scratch"}};
     if(lostRequired||!writerError.empty()){synchronous->failed=true;synchronous->manifest["warnings"].push_back(writerError.empty()?"essential asynchronous checkpoints missing":writerError);}
     if(failure.empty())synchronous->Finish();else synchronous->Fail(failure);
   }catch(...){}finished=true;
 }

 HistoryJson manifest={{"schema","mplus.history.v1"},{"status","recording"},{"coordinate_convention","fixed-to-moving physical millimeters; outer(inner(x)); ITK last-added-first"},{"fingerprint_algorithm","FNV1a64 native component bytes; geometry checked separately"},{"inputs",HistoryJson::object()},{"domains",HistoryJson::object()},{"frames",HistoryJson::array()},{"warnings",HistoryJson::array()},{"gaps",HistoryJson::array()}};
 std::map<std::string,std::pair<std::string,std::string>> states;
 std::size_t bytes=0;unsigned files=0,iterationRecords=0;bool failed=false,finished=false;
 unsigned skippedOptional=0,manifestLostRequired=0,manifestDroppedOptional=0;
 std::size_t ArtifactCapacity() const {return settings.maximumBytes-settings.maximumBytes/4;}
 void OptionalGap(const std::string & direction,const std::string & stage,unsigned iteration,const std::string & reason){
   ++skippedOptional;manifest["dropped_optional_checkpoints"]=skippedOptional;
   if(manifest["gaps"].size()<1024)manifest["gaps"].push_back({{"direction",direction},{"stage",stage},{"accepted_iteration",iteration},{"reason",reason}});
 }
 double recordingSeconds=0;
 std::chrono::steady_clock::time_point start=std::chrono::steady_clock::now();
 void Save(){
  manifest["checkpoint_files"]=files;manifest["artifact_bytes"]=bytes;manifest["recording_seconds"]=recordingSeconds;
  // Reserve one quarter for bounded metadata. Atomic .tmp replacement can
  // transiently use a second metadata block; recorded artifacts stay bounded.
  const auto limit=settings.maximumBytes/4;
  auto serialized=manifest.dump(2);
  while(serialized.size()+1>limit){
   auto & frames=manifest["frames"];auto optional=std::find_if(frames.begin(),frames.end(),[](const auto & r){return r.at("event")=="iteration";});
   if(optional!=frames.end()){frames.erase(optional);++manifestDroppedOptional;}
   else{auto removable=std::find_if(frames.begin(),frames.end(),[](const auto & r){return r.at("event")!="termination";});if(removable!=frames.end()){frames.erase(removable);++manifestLostRequired;}
    else if(!manifest["gaps"].empty())manifest["gaps"].erase(manifest["gaps"].begin());
    else if(manifest.contains("asynchronous")&&!manifest["asynchronous"].value("gaps",HistoryJson::array()).empty())manifest["asynchronous"]["gaps"].erase(manifest["asynchronous"]["gaps"].begin());
    else throw std::runtime_error("history byte budget cannot retain required manifest metadata");}
   manifest["manifest_truncation"]={{"optional_records_removed",manifestDroppedOptional},{"required_records_lost",manifestLostRequired},{"reason","reserved manifest byte budget exhausted; no interpolation across removed records"}};
   if(manifestLostRequired)manifest["status"]="incomplete";
   serialized=manifest.dump(2);
  }
  auto path=settings.directory+"/index.json";std::ofstream out(path+".tmp");out<<serialized<<'\n';out.close();if(!out)throw std::runtime_error("cannot write history manifest");std::filesystem::rename(path+".tmp",path);
 }
 template<class Image> void Input(const std::string & key,const Image * image){if(!image)return;const auto begin=std::chrono::steady_clock::now();const auto n=image->GetLargestPossibleRegion().GetNumberOfPixels()*sizeof(typename Image::PixelType);HistoryJson r={{"geometry",HistoryGeometry(image)},{"component_bytes",sizeof(typename Image::PixelType)},{"pixel_fingerprint",HistoryHash(image->GetBufferPointer(),n)},{"source","external input required unless referenced path validates"}};
  if(settings.inputPaths.count(key)&&!settings.inputPaths.at(key).empty())r["path"]=std::filesystem::absolute(settings.inputPaths.at(key)).string();
  if(settings.snapshotInputs){if(n+16384<=ArtifactCapacity()-std::min(bytes,ArtifactCapacity())){const std::string name="input_"+key+".mha";auto writer=itk::ImageFileWriter<Image>::New();writer->SetInput(image);writer->SetFileName(settings.directory+"/"+name);writer->UseCompressionOff();writer->Update();r["snapshot"]=name;r["source"]="one uncompressed original input snapshot";bytes+=std::filesystem::file_size(settings.directory+"/"+name);}else manifest["warnings"].push_back(key+": input snapshot exceeds byte budget; supply matching input offline");}
  manifest["inputs"][key]=r;recordingSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
 }
public:
 RegistrationHistory(const DebugSettings & s):settings(s){s.Validate();
   if(s.asynchronous){auto serial=s;serial.asynchronous=false;synchronous=std::make_unique<RegistrationHistory>(serial);try{writer=std::thread([this](){Work();});threadStarted=true;}catch(const std::exception & e){synchronous->manifest["warnings"].push_back(std::string("async unavailable; synchronous fallback: ")+e.what());}return;}
std::filesystem::create_directories(s.directory);if(std::filesystem::exists(s.directory+"/index.json"))throw std::invalid_argument("history directory already contains index.json");manifest["configuration"]=s.configuration;manifest["render_defaults"]={{"spacing_mm",s.spacingMM},{"grid_mm",s.gridMM}};manifest["limits"]={{"maximum_checkpoints",s.maximumFrames},{"maximum_artifact_bytes",ArtifactCapacity()},{"maximum_total_bytes",s.maximumBytes},{"maximum_manifest_bytes",s.maximumBytes/4},{"disk_scope","persisted native artifacts plus manifest; atomic manifest replacement may transiently add one manifest block"}};Save();}
 ~RegistrationHistory(){if(synchronous){CloseAsync(finished?std::string():"history recorder destroyed before explicit completion");return;}if(!finished)try{manifest["status"]="interrupted";Save();}catch(...){} }
 template<class Image> void AddInput(const std::string & name,const Image * image) noexcept {if(!image)return;if(synchronous){std::lock_guard<std::mutex> lock(writerMutex);synchronous->AddInput(name,image);return;}try{Input(name,image);Save();}catch(const std::exception & e){failed=true;manifest["warnings"].push_back(e.what());std::cerr<<"Mplus history input capture disabled: "<<e.what()<<'\n';}}
 void AddDomain(const std::string & name,const TImage * fixed,const TImage * moving,const Labels * fixedLabels,const Labels * movingLabels){Domain d;const auto n=fixed->GetLargestPossibleRegion().GetNumberOfPixels();const auto stride=std::max<std::size_t>(1,(n+511)/512);for(std::size_t i=0;i<n;i+=stride){PhysicalPoint p;fixed->TransformIndexToPhysicalPoint(fixed->ComputeIndex(i),p);if(fixedLabels){itk::Index<3> q;fixedLabels->TransformPhysicalPointToIndex(p,q);if(!fixedLabels->GetBufferedRegion().IsInside(q)||!fixedLabels->GetPixel(q))continue;}d.probes.push_back(p);}if(d.probes.empty()){PhysicalPoint p;fixed->TransformIndexToPhysicalPoint(fixed->GetLargestPossibleRegion().GetIndex(),p);d.probes.push_back(p);}domains[name]=d;
  if(synchronous){std::lock_guard<std::mutex> lock(writerMutex);synchronous->AddDomain(name,fixed,moving,fixedLabels,movingLabels);return;}
  if(name=="forward"){Input("fixed",fixed);Input("moving",moving);Input("fixed_labels",fixedLabels);Input("moving_labels",movingLabels);}manifest["domains"][name]={{"fixed",name=="forward"?"fixed":"moving"},{"moving",name=="forward"?"moving":"fixed"},{"moving_labels",name=="forward"?"moving_labels":"fixed_labels"}};Save();}
 void Fail(const std::string & message) noexcept {if(synchronous){CloseAsync(message);return;}try{manifest["warnings"].push_back(message);manifest["status"]="interrupted";finished=true;Save();}catch(...){} }
 void Finish() noexcept {if(synchronous){CloseAsync();return;}try{bool missing=failed||manifestLostRequired;for(const auto & r:manifest["frames"])if(!r.value("replayable",false))missing=true;manifest["status"]=missing?"incomplete":"completed";finished=true;Save();}catch(const std::exception & e){std::cerr<<"Mplus history manifest incomplete: "<<e.what()<<'\n';} }
 void Emit(const std::string & direction,const TransformType * transform,const std::string & stage,unsigned level,unsigned iteration,double value,const std::string & event,const HistoryJson & metadata=HistoryJson::object(),bool preselected=false){
  if(synchronous){if(finished||!transform)return;if(writer.joinable())Enqueue(direction,transform,stage,level,iteration,value,event,metadata);else synchronous->Emit(direction,transform,stage,level,iteration,value,event,metadata);return;}
  if(failed||finished||!transform)return;if(event=="iteration"&&(iterationRecords>=settings.maximumFrames||files+domains.size()>=settings.maximumFrames)){if(domains.count(direction))++domains.at(direction).captureSequence;OptionalGap(direction,stage,iteration,"optional checkpoint count budget exhausted");return;}const auto begin=std::chrono::steady_clock::now();
  try{auto & d=domains.at(direction);if(!preselected&&!d.initialized&&event!="initialization"){auto initialMetadata=metadata;initialMetadata["initialization_kind"]="first available full directional state";Emit(direction,transform,stage,level,0,NAN,"initialization",initialMetadata);}d.initialized=true;const bool velocity=metadata.value("representation",std::string())=="svf_velocity";const auto now=std::chrono::steady_clock::now();double squared=0;std::vector<PhysicalPoint> points;if(!velocity)for(const auto & p:d.probes){points.push_back(transform->TransformPoint(p));if(!d.last.empty())squared+=points.back().SquaredEuclideanDistanceTo(d.last[points.size()-1]);}const double rms=points.empty()||d.last.empty()?0:std::sqrt(squared/points.size());const double elapsed=std::chrono::duration<double>(now-d.time).count();
   if(!preselected&&event=="iteration"&&!(settings.everyIterations&&iteration%settings.everyIterations==0)&&!(settings.motionMM>0&&!points.empty()&&rms>=settings.motionMM)&&!(settings.improvement>0&&std::isfinite(value)&&d.value-value>=settings.improvement)&&!(settings.maximumSeconds>0&&elapsed>=settings.maximumSeconds))return;
   if(event=="stage_start"){if(d.started)++d.stage;d.started=true;}
   const auto directionSequence=d.captureSequence++;
   const auto id=captureSequence++;std::ostringstream number;number<<std::setw(6)<<std::setfill('0')<<id;
   HistoryJson r={{"id",id},{"direction_sequence",directionSequence},{"stem",direction+"_"+number.str()},{"direction",direction},{"stage",stage},{"stage_id",d.stage},{"level",level},{"accepted_iteration",event=="iteration"?HistoryJson(iteration):HistoryJson(nullptr)},{"reported_iteration",iteration},{"event",event},{"objective",std::isfinite(value)?HistoryJson(value):HistoryJson(nullptr)},{"seconds",std::chrono::duration<double>(now-start).count()},{"rms_motion_since_checkpoint_mm",velocity?HistoryJson(nullptr):HistoryJson(rms)},{"metadata",metadata},{"replayable",false},{"acceptance_scope","optimizer chronology; anatomical acceptance is assessed separately"}};
   if(metadata.contains("history_capture")){const auto & capture=metadata["history_capture"];r["capture_sequence"]=capture["sequence"];r["direction_sequence"]=capture["direction_sequence"];r["seconds"]=capture["seconds"];r["stage_id"]=capture["stage_id"];}
   const auto identity=HistoryTransformIdentity(transform);const auto key=identity.dump()+metadata.value("representation",std::string("native"))+ (velocity?metadata.at("svf_grid").dump()+metadata.at("squaring_steps").dump():"");auto saved=states.find(key);
   if(saved!=states.end()){r["transform"]=saved->second.first;r["transform_fingerprint"]=saved->second.second;r["replayable"]=true;}
   else{const bool final=event=="termination";const std::size_t reserve=final?0:domains.size();std::size_t estimate=16384;std::function<void(const TransformType *)> count=[&](const TransformType * t){if(auto c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t)){for(unsigned i=0;i<c->GetNumberOfTransforms();++i)count(c->GetNthTransformConstPointer(i));}else estimate+=8*(t->GetParameters().Size()+t->GetFixedParameters().Size());};count(transform);
    const std::size_t reserveBytes=final?0:std::min(settings.maximumBytes/3,settings.maximumQueuedBytes);
    if(files+reserve<settings.maximumFrames&&estimate+reserveBytes<=ArtifactCapacity()-std::min(bytes,ArtifactCapacity())){const auto file="checkpoint_"+number.str()+".h5";const auto path=settings.directory+"/"+file;auto composite=itk::CompositeTransform<double,3>::New();composite->AddTransform(transform->Clone());composite->FlattenTransformQueue();WriteTransform(path+".tmp.h5",composite);const auto size=std::filesystem::file_size(path+".tmp.h5");if(size<=ArtifactCapacity()-std::min(bytes,ArtifactCapacity())){std::filesystem::rename(path+".tmp.h5",path);const auto hash=HistoryFileHash(path);states[key]={file,hash};r["transform"]=file;r["transform_fingerprint"]=hash;r["replayable"]=true;bytes+=size;++files;}else std::filesystem::remove(path+".tmp.h5");}
    if(!r["replayable"].template get<bool>()){r["missing_state_reason"]="checkpoint count/byte budget exhausted";manifest["warnings"].push_back("state "+std::to_string(id)+": insufficient checkpoint budget");}
   }
   if(event=="iteration"){if(!r["replayable"].template get<bool>()){OptionalGap(direction,stage,iteration,"optional checkpoint byte budget exhausted");return;}++iterationRecords;}r["native_state"]=identity;manifest["frames"].push_back(r);d.last=std::move(points);d.value=value;d.time=now;recordingSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();Save();
  }catch(const std::exception & e){failed=true;std::cerr<<"Mplus history disabled: "<<e.what()<<'\n';manifest["warnings"].push_back(e.what());try{Save();}catch(...){} }
 }
 DebugObserver Observer(const std::string & direction){return [this,direction](const TransformType * t,const std::string & s,unsigned l,unsigned i,double v,const std::string & e,const HistoryJson & m){Emit(direction,t,s,l,i,v,e,m);};}
};
template<class TImage> using DebugSnapshots=RegistrationHistory<TImage>;
} // namespace mplus
