#include "mplus/Calibration.h"
#include <iostream>
int main(){try{
 mplus::Config base;base.backend="auto";base.registration.quality.minimumJacobian=.5;
 mplus::CalibrationOptions options;options.budgetSeconds=5;options.memoryLimitMB=1024;options.maximumCandidates=3;
 auto plan=mplus::CalibrationPlan(base,options,{{"cpu_threads",2},{"ram_available_bytes",512ull*1048576},{"cuda_available",false}});
 if(plan["candidates"].size()!=3||plan["memory_limit_mb"]!=512||plan["candidates"][0]["screen"]["backend"]!="cpu")throw std::runtime_error("calibration bounded resources/selection");
 auto quality=plan["candidates"][0]["screen"]["registration"]["deformation_quality"];
 if(quality["minimum_jacobian"]!=.5||quality["reject"]!=false||quality["rollback"]!=false)throw std::runtime_error("calibration weakened owner quality or hid rejection");
 if(std::isfinite(mplus::CalibrationScore({{"acceptable",false},{"overlap_score",1}})))throw std::runtime_error("failed anatomy ranked");
 if(std::isfinite(mplus::CalibrationScore({{"acceptable",true},{"fold_fraction",.1},{"overlap_score",1}})))throw std::runtime_error("folded Dice winner ranked");
 auto good=mplus::CalibrationScore({{"acceptable",true},{"overlap_score",.8},{"assd_mm",2},{"strain",.1},{"time_fraction",.5}});
 if(!(good>0&&good<.8))throw std::runtime_error("calibration multi-criterion score");
 mplus::MetricSettings metric;mplus::PhysicalMetricSettings term;term.weight=term.derivative=.1;metric.physical={term};mplus::Json override={{"metric",{{"huber",{{"weight",.2}}}}}};mplus::detail::Object object(override,"override");mplus::detail::ReadMetric(object,metric);object.Finish();if(metric.physical.size()!=1||metric.physical[0].weight!=.2)throw std::runtime_error("physical metric override duplicated term");
 itk::Point<double,3> point;point.Fill(0);auto identity=itk::IdentityTransform<double,3>::New();const auto jac=mplus::ExactSpatialJacobian(identity,point);if(jac[0][0]!=1||jac[1][1]!=1||jac[2][2]!=1)throw std::runtime_error("identity upstream Jacobian");
 options.considerOptimizers=options.considerBalancing=true;auto extended=mplus::CalibrationPlan(base,options,{{"cpu_threads",2},{"ram_available_bytes",512ull*1048576},{"cuda_available",false}});if(extended["candidates"].size()!=3||extended["candidates"][1]["name"]!="alternate_optimizer"||extended["candidates"][2]["name"]!="fixed_balance")throw std::runtime_error("finite optimizer/balancing profiles missing");if(!extended["candidates"][2]["screen"]["stages"][0]["metric"]["balancing"]["enabled"].get<bool>())throw std::runtime_error("balancing profile disabled");
 auto bounded=base;bounded.registration.quality.enabled=bounded.registration.quality.reject=bounded.registration.quality.rollback=true;
 bounded.registration.initialization.strategy="auto";bounded.registration.budget.enabled=true;bounded.registration.budget.maximumSeconds=2;bounded.registration.budget.maximumAttempts=12;bounded.registration.budget.maximumEvaluations=1000;
 const auto quotas=mplus::CalibrationPlan(bounded,options,{{"cpu_threads",2},{"ram_available_bytes",512ull*1048576},{"cuda_available",false}});
 if(quotas["budget_seconds"]!=2||quotas["execution_budget_policy"]["reserved_workers_including_initializer"]!=5||quotas["candidates"][0]["screen"]["registration"]["budget"]["maximum_attempts"]!=2||quotas["candidates"][0]["screen"]["registration"]["budget"]["maximum_evaluations"]!=200)throw std::runtime_error("calibration multiplied global attempt/evaluation caps");
 std::cout<<"bounded protocol, resources, quality rejection and multi-criterion ranking passed\n";return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
