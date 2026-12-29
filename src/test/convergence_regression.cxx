#include "mplus/Config.h"
#include "flow_phantom.h"
#include <iostream>
void Require(bool x,const char * m){if(!x)throw std::runtime_error(m);}
int main(){try{
 mplus::ConvergenceSettings settings;settings.enabled=true;settings.minimumIterations=2;settings.patience=2;settings.motionMM=.01;settings.maximumRecords=2;
 mplus::PhysicalPoint a;a.Fill(0);std::vector<mplus::PhysicalPoint> p{a};mplus::ConvergenceMonitor monitor(settings);monitor.Initialize(p);p[0][0]=1;Require(!monitor.Observe(p,3,1),"report-only stopped");p[0][0]=0;monitor.Observe(p,2,2);Require(monitor.Last()["step_cosine"]==-1,"reversal not measured");monitor.Observe(p,NAN,3);Require(monitor.Last()["objective"].is_null(),"unknown objective fabricated");Require(monitor.Report("fixture")["records_truncated"]==true,"unbounded trace");settings.earlyStop=true;mplus::ConvergenceMonitor stopping(settings);stopping.Initialize(p);Require(!stopping.Observe(p,2,1)&&stopping.Observe(p,2,2),"motion patience gate");
 // A window cannot stop on missing/stale objective or gradient observations.
 auto rolling=settings;rolling.maximumRecords=8;rolling.earlyStop=true;rolling.window=3;rolling.patience=1;rolling.minimumIterations=3;rolling.rules={"objective","gradient"};
 mplus::ConvergenceMonitor plateau(rolling);plateau.Initialize(p);
 Require(!plateau.Observe(p,2,1,{},.001,0)&&!plateau.Observe(p,2,2,{},NAN,1),"incomplete/unknown plateau stopped");
 Require(!plateau.Observe(p,2,3,{},NAN,2),"missing matching gradient fabricated");
 Require(plateau.Observe(p,2,4,{},0,3),"known objective/gradient window did not stop");
 // The opt-in step-energy rule needs a previous finite step, small physical
 // motion, non-increasing energy and patience. It is not a chaos estimator.
 auto energy=settings;energy.rules={"lyapunov"};energy.motionMM=.15;energy.minimumIterations=2;energy.patience=2;energy.maximumRecords=12;
 mplus::PhysicalPoint zero;zero.Fill(0);std::vector<mplus::PhysicalPoint> track{zero};mplus::ConvergenceMonitor stable(energy);stable.Initialize(track);
 for(unsigned i=0;i<4;++i){track[0][0]=std::vector<double>{.4,.6,.7,.75}[i];const bool hit=stable.Observe(track,2,i+1);Require(hit==(i==3),"step-energy patience or contraction incorrect");}
 Require(stable.Last()["lyapunov_motion_energy_mm2"].get<double>()>0&&stable.Last()["rules"]["lyapunov"]==true,"step-energy diagnostics missing");
 energy.motionMM=1;energy.patience=1;mplus::ConvergenceMonitor growing(energy);track[0][0]=0;growing.Initialize(track);track[0][0]=.1;Require(!growing.Observe(track,1,1),"first energy falsely known");track[0][0]=.3;Require(!growing.Observe(track,1,2),"growing energy stopped");
 auto lyapStage=mplus::DefaultStage(mplus::TransformKind::Rigid);lyapStage.convergence=energy;lyapStage.convergence.earlyStop=true;auto lyapConfig=mplus::ParseConfig({{"stages",{mplus::StageJson(lyapStage)}}});Require(lyapConfig.stages[0].convergence.rules==energy.rules,"Lyapunov rule JSON roundtrip");
 auto sparse=rolling;sparse.rules={"roi"};sparse.roiEvery=2;sparse.roiLabels={1,2};sparse.patience=2;
 mplus::ConvergenceMonitor anatomical(sparse);anatomical.Initialize(p);mplus::HistoryJson roi;
 for(const char * id:{"1","2"})roi[id]={{"defined",true},{"dice",.7},{"assd_mm",1.},{"hd95_mm",2.}};
 for(unsigned i=1;i<=5;++i)Require(!anatomical.Observe(p,NAN,i,{},NAN,i,i%2?mplus::HistoryJson::object():roi),"ROI cadence/window/patience ignored");
 Require(anatomical.Observe(p,NAN,6,{},NAN,6,roi),"per-label ROI plateau did not stop");
 auto fixed=flow_phantom::Image(true),moving=flow_phantom::Image(false);auto stage=mplus::DefaultStage(mplus::TransformKind::BSpline);stage.levels={{1,0}};stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.threads=1;stage.bspline.gridSpacingMM=12;stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;stage.bspline.borderKnots=1;stage.bspline.iterations=3;stage.bspline.evaluations=12;
 const auto run=[&](mplus::Stage s){mplus::Registration<> registration;registration.SetFixedImage(fixed);registration.SetMovingImage(moving);registration.AddStage(s);return registration.Run();};auto off=run(stage);stage.convergence.enabled=true;auto on=run(stage);Require(off.reports[0].evaluations==on.reports[0].evaluations,"reporting added evaluations");Require(off.reports[0].value==on.reports[0].value,"reporting changed objective");for(const auto & probe:mplus::ConvergenceProbes(fixed.GetPointer(),27))Require(off.transform->TransformPoint(probe).EuclideanDistanceTo(on.transform->TransformPoint(probe))<1e-12,"reporting changed map");Require(on.reports[0].convergence["accepted_steps"].get<unsigned>()>0,"native accepted steps absent");
 stage.convergence.earlyStop=true;stage.convergence.minimumIterations=2;stage.convergence.patience=1;stage.convergence.motionMM=100;stage.levels={{2,0},{1,0}};auto stopped=run(stage);Require(stopped.reports.size()==2,"early stop lost resolution");for(const auto & r:stopped.reports){Require(r.convergence["early_stop_requested"]==true,"native early stop not requested");Require(r.convergence["accepted_steps"].get<unsigned>()>=2,"native optimizer budget not restored between levels");Require(r.stopCondition.find("optional physical-motion early stop")!=std::string::npos,"stop reason missing");}
 stage.convergence.action="advance_stage";const auto advanced=run(stage);
 Require(advanced.reports.size()==1&&advanced.reports[0].convergence["action"]=="advance_stage","stage progression did not skip remaining level");
 stage.convergence.rules={"lyapunov"};stage.convergence.action="advance_level";stage.levels={{1,0}};stage.bspline.iterations=15;stage.bspline.evaluations=45;auto lyapRun=run(stage);Require(lyapRun.reports[0].convergence["early_stop_requested"]==true,"native Lyapunov-inspired stop not applied");Require(lyapRun.reports[0].convergence["accepted_steps"].get<unsigned>()>=2,"native step-energy stop too early");
 auto config=mplus::ParseConfig({{"stages",{mplus::StageJson(stage)}}});Require(config.stages[0].convergence.earlyStop,"convergence JSON roundtrip");stage.kind=mplus::TransformKind::SVF;bool failed=false;try{mplus::ValidateOptimizerCompatibility(stage);}catch(const std::invalid_argument &){failed=true;}Require(failed,"unsupported physical SVF stop accepted");std::cout<<"accepted motion, reversals, bounded records, report-only trajectory parity, native multilevel early stopping and JSON PASS\n";return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
