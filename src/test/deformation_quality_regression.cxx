#include <array>
#include "mplus/DeformationQuality.h"
#include "core_phantom.h"
#include "itkAffineTransform.h"
#include <iostream>
void Require(bool ok,const char * why){if(!ok)throw std::runtime_error(why);}
int main()
{
 try{
  auto image=phantom::Sample<phantom::ImageType>(8,2,[](auto p){return p;},phantom::Intensity);
  auto labels=phantom::LabelType::New();labels->CopyInformation(image);labels->SetRegions(image->GetLargestPossibleRegion());labels->Allocate();labels->FillBuffer(1);
  auto t=itk::AffineTransform<double,3>::New();t->SetIdentity();
  mplus::DeformationQualitySettings s;s.enabled=true;s.spacingMM=2;s.boneLabels={1};s.maximumBoneMeanStrain=.01;
  t->Rotate3D(itk::Vector<double,3>(std::array<double,3>{{0,0,1}}),.3);t->Translate(itk::Vector<double,3>(std::array<double,3>{{4,-3,2}}));
  auto r=mplus::EvaluateDeformationQuality(t,image,s,labels);Require(r.accepted && r.bones.at(1).MeanStrain()<1e-12,"rigid motion rejected");
  t->SetIdentity();t->Scale(.5);r=mplus::EvaluateDeformationQuality(t,image,s,labels);Require(!r.accepted && r.domain.folds==0,"compression not rejected independently of folds");
  s.maximumBoneMeanStrain=1e30;s.maximumBoneCompressedFraction=.1;
  r=mplus::EvaluateDeformationQuality(t,image,s,labels);Require(!r.accepted && r.bones.at(1).CompressedFraction()==1,"bone Jacobian threshold");
  bool rejected=false;try{mplus::RequireDeformationQuality(r);}catch(const std::runtime_error &){rejected=true;}Require(rejected,"rejected mapping exported");
  auto matrix=t->GetMatrix();matrix[0][0]*=-1;t->SetMatrix(matrix);s.maximumBoneCompressedFraction=1;
  r=mplus::EvaluateDeformationQuality(t,image,s);Require(!r.accepted && r.domain.FoldFraction()==1,"folding not rejected");
  s.maximumFoldFraction=1;r=mplus::EvaluateDeformationQuality(t,image,s);Require(r.accepted,"explicit fold allowance ignored");
  s.maximumBoneCompressedFraction=0;rejected=false;try{mplus::EvaluateDeformationQuality(t,image,s);}catch(const std::invalid_argument &){rejected=true;}Require(rejected,"missing bone labels ignored");
  labels->FillBuffer(0);r=mplus::EvaluateDeformationQuality(t,image,s,labels);Require(!r.accepted,"missing configured bones silently pass");
  s.maximumBoneCompressedFraction=1;s.maximumBoneMeanStrain=1e30;s.maximumFoldFraction=0;s.minimumMappedFraction=.5;t->SetIdentity();t->Translate(itk::Vector<double,3>(std::array<double,3>{{100,0,0}}));r=mplus::EvaluateDeformationQuality(t,image,s,nullptr,"forward",nullptr,image);Require(!r.accepted&&r.mappingInside==0&&r.domain.folds==0,"rigid escape from FOV accepted");
  std::cout<<"Physical rigid-motion, strain/compression, folds, missing labels and explicit rejection checks passed\n";
 }catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}
}
