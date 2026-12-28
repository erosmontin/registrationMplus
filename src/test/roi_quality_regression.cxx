#include <array>
#include "mplus/PairRegistration.h"
#include "core_phantom.h"
#include <iostream>
void Require(bool ok,const char * why){if(!ok)throw std::runtime_error(why);}
int main()
{
 try{
  auto image=phantom::Sample<phantom::ImageType>(16,2,[](auto p){return p;},phantom::Intensity);
  auto labels=phantom::LabelType::New();labels->CopyInformation(image);labels->SetRegions(image->GetLargestPossibleRegion());labels->Allocate();labels->FillBuffer(0);
  for(itk::ImageRegionIteratorWithIndex<phantom::LabelType> it(labels,labels->GetLargestPossibleRegion());!it.IsAtEnd();++it){const auto i=it.GetIndex();if(i[0]>=5&&i[0]<10&&i[1]>=5&&i[1]<10&&i[2]>=5&&i[2]<10)it.Set(1);}
  auto t=itk::AffineTransform<double,3>::New();t->SetIdentity();mplus::DeformationQualitySettings s;s.enabled=true;s.spacingMM=2;s.tissues[1].minimumDice=.9;
  auto r=mplus::EvaluateDeformationQuality(t,image,s,labels,"forward",labels);Require(r.accepted&&r.roi.at(1).dice==1&&r.roi.at(1).hd95MM==0&&r.roi.at(1).shapeChange<1e-12,"identity ROI metrics");
  t->Translate(itk::Vector<double,3>(std::array<double,3>{{2,0,0}}));r=mplus::EvaluateDeformationQuality(t,image,s,labels,"forward",labels);
  Require(!r.accepted&&std::abs(r.roi.at(1).dice-.8)<1e-12&&std::abs(r.roi.at(1).hd95MM-2)<1e-6&&r.roi.at(1).assdMM>0&&r.roi.at(1).shapeChange<1e-12&&r.roi.at(1).volumeRatio==1,"physical translation overlap/surface/shape");
  s.tissues[2]={};r=mplus::EvaluateDeformationQuality(t,image,s,labels,"forward",labels);Require(!r.roi.at(2).defined,"missing tissue ignored");s.tissues.erase(2);
  mplus::PairRegistration<> reg;reg.SetFixedImage(image);reg.SetMovingImage(image);reg.SetFixedLabels(labels);reg.SetMovingLabels(labels);
  mplus::PairSettings pair;pair.quality=s;pair.quality.rollback=true;reg.SetPairSettings(pair);
  mplus::Stage stage;stage.kind=mplus::TransformKind::BSpline;stage.metric.mi={0,0,0};stage.metric.mse={1,1,1};stage.metric.threads=1;
  stage.bspline.gridSpacingMM=12;stage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;stage.bspline.borderKnots=1;
  stage.bspline.iterations=1;stage.bspline.evaluations=3;stage.bspline.bound=2;stage.bspline.lowerBound=2;stage.bspline.upperBound=2;
  auto good=stage;good.bspline.lowerBound=good.bspline.upperBound=0;reg.AddStage(good);
  reg.AddStage(stage);auto result=reg.Run();Require(result.fallbacks.size()==1,"bad stage did not report rollback");
  phantom::Point p;p.Fill(0);Require(result.transform->TransformPoint(p).EuclideanDistanceTo(p)==0,"rollback lost last accepted transform");
  for(double x:{-10.,0.,10.})for(double y:{-10.,0.,10.})for(double z:{-10.,0.,10.}){p[0]=x;p[1]=y;p[2]=z;Require(result.transform->TransformPoint(p).EuclideanDistanceTo(p)==0,"rollback altered accepted mapping away from center");}
  Require(mplus::EvaluateDeformationQuality(result.transform,image,s,labels,"returned",labels).accepted,"returned rollback map fails quality");
  Require(result.quality.size()==3&&result.quality[1].accepted&&!result.quality.back().accepted,"rejected checkpoint missing from audit");
  Require(result.reports.size()==2&&!result.reports.front().checkpointRejected&&result.reports.back().checkpointRejected,"rejected optimizer work not retained");
  auto badInitial=itk::AffineTransform<double,3>::New();badInitial->SetIdentity();badInitial->Translate(itk::Vector<double,3>(std::array<double,3>{{12,12,12}}));
  mplus::PairRegistration<> noGood;noGood.SetFixedImage(image);noGood.SetMovingImage(image);noGood.SetFixedLabels(labels);noGood.SetMovingLabels(labels);noGood.SetPairSettings(pair);noGood.SetInitialTransform(badInitial);noGood.AddStage(stage);
  bool failed=false;try{noGood.Run();}catch(const std::runtime_error & e){failed=std::string(e.what()).find("no acceptable checkpoint")!=std::string::npos;}Require(failed,"unacceptable initial mapping silently returned");
  std::cout<<"ROI physical metrics, tissue criteria and explicit stage rollback checks passed\n";
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
