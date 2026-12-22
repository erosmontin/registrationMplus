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
 std::cout<<"bounded protocol, resources, quality rejection and multi-criterion ranking passed\n";return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
