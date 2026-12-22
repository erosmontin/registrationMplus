#include "mplus/Config.h"
#include "core_phantom.h"
#include <filesystem>
#include <iostream>
int main(int argc,char **argv){try{
 const auto directory=std::string(argc>1?argv[1]:"debug-test");std::filesystem::remove_all(directory);
 auto image=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);
 mplus::Stage stage;stage.kind=mplus::TransformKind::BSpline;stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.threads=1;stage.bspline.gridSpacingMM=12;stage.bspline.borderKnots=1;stage.bspline.iterations=1;stage.bspline.evaluations=3;
 mplus::PairRegistration<> registration;registration.SetFixedImage(image);registration.SetMovingImage(image);registration.AddStage(stage);auto off=registration.Run();
 mplus::PairSettings settings;settings.debug.enabled=true;settings.debug.directory=directory;settings.debug.maximumFrames=5;settings.debug.everyIterations=1;registration.SetPairSettings(settings);auto on=registration.Run();
 if(off.reports[0].evaluations!=on.reports[0].evaluations || off.transform->GetNthTransform(0)->GetParameters()!=on.transform->GetNthTransform(0)->GetParameters())throw std::runtime_error("debug changed optimizer trajectory");
 std::ifstream stream(directory+"/index.json");mplus::Json index;stream>>index;const auto frames=index["frames"];
 if(frames.size()<3||frames.size()>5||frames.back()["event"]!="termination")throw std::runtime_error("snapshot triggers/budget");
 for(const auto & frame:frames){const auto stem=frame["stem"].get<std::string>();auto j=mplus::ReadImage<mplus::ScalarMap>(directory+"/"+stem+"_jacobian.nii.gz");for(itk::ImageRegionConstIterator<mplus::ScalarMap> it(j,j->GetLargestPossibleRegion());!it.IsAtEnd();++it)if(std::abs(it.Get()-1)>1e-8)throw std::runtime_error("identity snapshot Jacobian"); }
 std::ofstream(directory+"/blocked")<<"file";settings.debug.directory=directory+"/blocked/nested";registration.SetPairSettings(settings);auto fallback=registration.Run();if(fallback.reports[0].evaluations!=off.reports[0].evaluations)throw std::runtime_error("debug I/O failure altered optimization");
 mplus::PairRegistration<> typed;typed.SetFixedImage(image);typed.SetMovingImage(image);mplus::PairSettings symmetric;symmetric.symmetric=true;typed.SetPairSettings(symmetric);mplus::ImageChannel channel;channel.name="typed";channel.fixed=channel.moving=image;channel.metric.mi={0,0,0};channel.metric.mse={1,1,1};channel.metric.threads=1;typed.SetChannels({channel});typed.AddStage(stage);auto joint=typed.Run();if(joint.reports[0].execution.find("channel typed")==std::string::npos||joint.backwardReports[0].execution.find("channel typed")==std::string::npos)throw std::runtime_error("typed channels lost in symmetric driver");
 std::cout<<"debug output budget, termination and trajectory invariance passed "<<frames.size()<<" frames\n";return 0;
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
