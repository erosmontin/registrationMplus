#pragma once
// Registration records native state only. All image rendering is offline.
#include "mplus/TransformOps.h"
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
 bool enabled=false,snapshotInputs=false;
 std::string directory;
 unsigned maximumFrames=24,everyIterations=10;
 std::size_t maximumBytes=256*1024*1024;
 double spacingMM=4,motionMM=1,improvement=0,maximumSeconds=60,gridMM=10;
 HistoryJson configuration=HistoryJson::object();
 std::map<std::string,std::string> inputPaths; // provenance only; verified during replay
 void Validate() const {if(!enabled)return;if(directory.empty()||maximumFrames<4||maximumBytes<16384)throw std::invalid_argument("debug requires directory, maximum_frames >= 4 and maximum_bytes >= 16384");for(double v:{spacingMM,motionMM,improvement,maximumSeconds,gridMM})if(!std::isfinite(v)||v<0)throw std::invalid_argument("invalid debug threshold");if(spacingMM<=0||gridMM<=0)throw std::invalid_argument("debug spacing_mm and grid_mm must be positive");}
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
 struct Domain {std::vector<PhysicalPoint> probes,last;double value=NAN;unsigned stage=0;bool started=false,initialized=false;std::chrono::steady_clock::time_point time=std::chrono::steady_clock::now();};
 DebugSettings settings;std::map<std::string,Domain> domains;
 HistoryJson manifest={{"schema","mplus.history.v1"},{"status","recording"},{"coordinate_convention","fixed-to-moving physical millimeters; outer(inner(x)); ITK last-added-first"},{"fingerprint_algorithm","FNV1a64 native component bytes; geometry checked separately"},{"inputs",HistoryJson::object()},{"domains",HistoryJson::object()},{"frames",HistoryJson::array()},{"warnings",HistoryJson::array()}};
 std::map<std::string,std::pair<std::string,std::string>> states;
 std::size_t bytes=0;unsigned files=0,iterationRecords=0;bool failed=false,finished=false;
 double recordingSeconds=0;
 std::chrono::steady_clock::time_point start=std::chrono::steady_clock::now();
 void Save(){manifest["checkpoint_files"]=files;manifest["artifact_bytes"]=bytes;manifest["recording_seconds"]=recordingSeconds;auto path=settings.directory+"/index.json";std::ofstream out(path+".tmp");out<<manifest.dump(2)<<'\n';out.close();if(!out)throw std::runtime_error("cannot write history manifest");std::filesystem::rename(path+".tmp",path);}
 template<class Image> void Input(const std::string & key,const Image * image){if(!image)return;const auto begin=std::chrono::steady_clock::now();const auto n=image->GetLargestPossibleRegion().GetNumberOfPixels()*sizeof(typename Image::PixelType);HistoryJson r={{"geometry",HistoryGeometry(image)},{"component_bytes",sizeof(typename Image::PixelType)},{"pixel_fingerprint",HistoryHash(image->GetBufferPointer(),n)},{"source","external input required unless referenced path validates"}};
  if(settings.inputPaths.count(key)&&!settings.inputPaths.at(key).empty())r["path"]=std::filesystem::absolute(settings.inputPaths.at(key)).string();
  if(settings.snapshotInputs){if(n+16384<=settings.maximumBytes-bytes){const std::string name="input_"+key+".mha";auto writer=itk::ImageFileWriter<Image>::New();writer->SetInput(image);writer->SetFileName(settings.directory+"/"+name);writer->UseCompressionOff();writer->Update();r["snapshot"]=name;r["source"]="one uncompressed original input snapshot";bytes+=std::filesystem::file_size(settings.directory+"/"+name);}else manifest["warnings"].push_back(key+": input snapshot exceeds byte budget; supply matching input offline");}
  manifest["inputs"][key]=r;recordingSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
 }
public:
 RegistrationHistory(const DebugSettings & s):settings(s){s.Validate();std::filesystem::create_directories(s.directory);if(std::filesystem::exists(s.directory+"/index.json"))throw std::invalid_argument("history directory already contains index.json");manifest["configuration"]=s.configuration;manifest["render_defaults"]={{"spacing_mm",s.spacingMM},{"grid_mm",s.gridMM}};manifest["limits"]={{"maximum_checkpoints",s.maximumFrames},{"maximum_artifact_bytes",s.maximumBytes}};Save();}
 ~RegistrationHistory(){if(!finished)try{manifest["status"]="interrupted";Save();}catch(...){} }
 template<class Image> void AddInput(const std::string & name,const Image * image) noexcept {if(!image)return;try{Input(name,image);Save();}catch(const std::exception & e){failed=true;manifest["warnings"].push_back(e.what());std::cerr<<"Mplus history input capture disabled: "<<e.what()<<'\n';}}
 void AddDomain(const std::string & name,const TImage * fixed,const TImage * moving,const Labels * fixedLabels,const Labels * movingLabels){Domain d;const auto n=fixed->GetLargestPossibleRegion().GetNumberOfPixels();const auto stride=std::max<std::size_t>(1,(n+511)/512);for(std::size_t i=0;i<n;i+=stride){PhysicalPoint p;fixed->TransformIndexToPhysicalPoint(fixed->ComputeIndex(i),p);if(fixedLabels){itk::Index<3> q;fixedLabels->TransformPhysicalPointToIndex(p,q);if(!fixedLabels->GetBufferedRegion().IsInside(q)||!fixedLabels->GetPixel(q))continue;}d.probes.push_back(p);}if(d.probes.empty()){PhysicalPoint p;fixed->TransformIndexToPhysicalPoint(fixed->GetLargestPossibleRegion().GetIndex(),p);d.probes.push_back(p);}domains[name]=d;
  if(name=="forward"){Input("fixed",fixed);Input("moving",moving);Input("fixed_labels",fixedLabels);Input("moving_labels",movingLabels);}manifest["domains"][name]={{"fixed",name=="forward"?"fixed":"moving"},{"moving",name=="forward"?"moving":"fixed"},{"moving_labels",name=="forward"?"moving_labels":"fixed_labels"}};Save();}
 void Fail(const std::string & message) noexcept {try{manifest["warnings"].push_back(message);manifest["status"]="interrupted";finished=true;Save();}catch(...){} }
 void Finish() noexcept {try{bool missing=failed;for(const auto & r:manifest["frames"])if(!r.value("replayable",false))missing=true;manifest["status"]=missing?"incomplete":"completed";finished=true;Save();}catch(const std::exception & e){std::cerr<<"Mplus history manifest incomplete: "<<e.what()<<'\n';} }
 void Emit(const std::string & direction,const TransformType * transform,const std::string & stage,unsigned level,unsigned iteration,double value,const std::string & event,const HistoryJson & metadata=HistoryJson::object()){
  if(failed||finished||!transform)return;if(event=="iteration"&&(iterationRecords>=settings.maximumFrames||files+domains.size()>=settings.maximumFrames))return;const auto begin=std::chrono::steady_clock::now();
  try{auto & d=domains.at(direction);if(!d.initialized&&event!="initialization"){auto initialMetadata=metadata;initialMetadata["initialization_kind"]="first available full directional state";Emit(direction,transform,stage,level,0,NAN,"initialization",initialMetadata);}d.initialized=true;const bool velocity=metadata.value("representation",std::string())=="svf_velocity";const auto now=std::chrono::steady_clock::now();double squared=0;std::vector<PhysicalPoint> points;if(!velocity)for(const auto & p:d.probes){points.push_back(transform->TransformPoint(p));if(!d.last.empty())squared+=points.back().SquaredEuclideanDistanceTo(d.last[points.size()-1]);}const double rms=points.empty()||d.last.empty()?0:std::sqrt(squared/points.size());const double elapsed=std::chrono::duration<double>(now-d.time).count();
   if(event=="iteration"&&!(settings.everyIterations&&iteration%settings.everyIterations==0)&&!(settings.motionMM>0&&!points.empty()&&rms>=settings.motionMM)&&!(settings.improvement>0&&std::isfinite(value)&&d.value-value>=settings.improvement)&&!(settings.maximumSeconds>0&&elapsed>=settings.maximumSeconds))return;
   if(event=="stage_start"){if(d.started)++d.stage;d.started=true;}
   const auto id=manifest["frames"].size();std::ostringstream number;number<<std::setw(6)<<std::setfill('0')<<id;
   HistoryJson r={{"id",id},{"stem",direction+"_"+number.str()},{"direction",direction},{"stage",stage},{"stage_id",d.stage},{"level",level},{"accepted_iteration",event=="iteration"?HistoryJson(iteration):HistoryJson(nullptr)},{"reported_iteration",iteration},{"event",event},{"objective",std::isfinite(value)?HistoryJson(value):HistoryJson(nullptr)},{"seconds",std::chrono::duration<double>(now-start).count()},{"rms_motion_since_checkpoint_mm",velocity?HistoryJson(nullptr):HistoryJson(rms)},{"metadata",metadata},{"replayable",false},{"acceptance_scope","optimizer chronology; anatomical acceptance is assessed separately"}};
   const auto identity=HistoryTransformIdentity(transform);const auto key=identity.dump()+metadata.value("representation",std::string("native"))+ (velocity?metadata.at("svf_grid").dump()+metadata.at("squaring_steps").dump():"");auto saved=states.find(key);
   if(saved!=states.end()){r["transform"]=saved->second.first;r["transform_fingerprint"]=saved->second.second;r["replayable"]=true;}
   else{const bool final=event=="termination";const std::size_t reserve=final?0:domains.size();std::size_t estimate=16384;std::function<void(const TransformType *)> count=[&](const TransformType * t){if(auto c=dynamic_cast<const itk::CompositeTransform<double,3> *>(t)){for(unsigned i=0;i<c->GetNumberOfTransforms();++i)count(c->GetNthTransformConstPointer(i));}else estimate+=8*(t->GetParameters().Size()+t->GetFixedParameters().Size());};count(transform);
    if(files+reserve<settings.maximumFrames&&estimate<=settings.maximumBytes-bytes){const auto file="checkpoint_"+number.str()+".h5";const auto path=settings.directory+"/"+file;auto composite=itk::CompositeTransform<double,3>::New();composite->AddTransform(transform->Clone());composite->FlattenTransformQueue();WriteTransform(path+".tmp.h5",composite);const auto size=std::filesystem::file_size(path+".tmp.h5");if(size<=settings.maximumBytes-bytes){std::filesystem::rename(path+".tmp.h5",path);const auto hash=HistoryFileHash(path);states[key]={file,hash};r["transform"]=file;r["transform_fingerprint"]=hash;r["replayable"]=true;bytes+=size;++files;}else std::filesystem::remove(path+".tmp.h5");}
    if(!r["replayable"].template get<bool>()){r["missing_state_reason"]="checkpoint count/byte budget exhausted";manifest["warnings"].push_back("state "+std::to_string(id)+": insufficient checkpoint budget");}
   }
   if(event=="iteration"){if(!r["replayable"].template get<bool>())return;++iterationRecords;}r["native_state"]=identity;manifest["frames"].push_back(r);d.last=std::move(points);d.value=value;d.time=now;recordingSeconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();Save();
  }catch(const std::exception & e){failed=true;std::cerr<<"Mplus history disabled: "<<e.what()<<'\n';manifest["warnings"].push_back(e.what());try{Save();}catch(...){} }
 }
 DebugObserver Observer(const std::string & direction){return [this,direction](const TransformType * t,const std::string & s,unsigned l,unsigned i,double v,const std::string & e,const HistoryJson & m){Emit(direction,t,s,l,i,v,e,m);};}
};
template<class TImage> using DebugSnapshots=RegistrationHistory<TImage>;
} // namespace mplus
