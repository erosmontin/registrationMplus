#include "mplus/ROISurface.h"
#include "mplus/Convergence.h"
#include "itkTranslationTransform.h"
#include <iostream>

void Require(bool ok,const char * reason){if(!ok)throw std::runtime_error(reason);}
int main(){try{
  using Labels=mplus::QualityLabels;auto labels=Labels::New();Labels::SizeType size;size.Fill(25);labels->SetRegions(size);
  Labels::SpacingType spacing;spacing[0]=1.3;spacing[1]=1.5;spacing[2]=1.7;labels->SetSpacing(spacing);
  Labels::PointType origin;origin[0]=-14;origin[1]=-16;origin[2]=-18;labels->SetOrigin(origin);
  Labels::DirectionType direction;direction.SetIdentity();direction[0][0]=0;direction[0][1]=-1;direction[1][0]=1;direction[1][1]=0;labels->SetDirection(direction);labels->Allocate();
  for(itk::ImageRegionIteratorWithIndex<Labels> it(labels,labels->GetBufferedRegion());!it.IsAtEnd();++it){const auto i=it.GetIndex();short id=0;for(int n=0;n<2;++n){const double x=(i[0]-(7+10*n))/3.,y=(i[1]-12)/4.,z=(i[2]-12)/3.;if(x*x+y*y+z*z<1)id=n+1;}it.Set(id);}
  auto moving=Labels::New();moving->Graft(labels);itk::Vector<double,3> translation;translation[0]=.8;translation[1]=-.4;translation[2]=.2;moving->SetOrigin(origin+translation);
  auto initial=itk::TranslationTransform<double,3>::New();itk::Vector<double,3> initialOffset;initialOffset[0]=.2;initialOffset[1]=-.1;initialOffset[2]=.1;initial->SetOffset(initialOffset);
  auto spline=mplus::MakeBSplineTransform(labels.GetPointer(),8,1,0,mplus::BSplineGridGeometry::ExactSpacing);
  mplus::ROISurfaceSettings settings;settings.pointsPerLabel=128;settings.anchorGrid=3;settings.fitDamping=.0001;
  const auto result=mplus::RegisterROISurfaces(labels,moving,labels,moving,initial,spline,settings);
  Require(!result.skipped&&result.report["labels"].size()==2,"paired labels not registered");
  Require(result.pieces.size()==2&&result.global,"typed anatomical outputs missing");
  for(const auto & piece:result.pieces){Require(piece.completeIsRigid,"translation full map should be proper rigid");Require(std::abs(vnl_det(piece.correction->GetMatrix().GetVnlMatrix())-1)<1e-12,"improper piece correction");}
  for(const auto & probe:mplus::ConvergenceProbes(labels.GetPointer(),27))Require(result.global->TransformPoint(probe).EuclideanDistanceTo(probe+translation)<1e-8,"label-balanced global physical map incorrect");
  const auto reverse=mplus::RegisterROISurfaces(moving,labels,moving,labels,itk::IdentityTransform<double,3>::New(),nullptr,settings);
  for(const auto & probe:mplus::ConvergenceProbes(labels.GetPointer(),27))Require(reverse.global->TransformPoint(result.global->TransformPoint(probe)).EuclideanDistanceTo(probe)<1e-8,"independently fitted opposite map incorrect");
  auto surfaces=mplus::roi_surface_detail::Surfaces(labels,labels,128);double sum=0;std::size_t count=0;
  for(const auto & label:surfaces)for(const auto & p:label.second){sum+=result.transform->TransformPoint(p).EuclideanDistanceTo(p+translation);++count;}
  Require(sum/count<.2,"fixed-to-moving physical translation recovery failed");
  for(const auto & r:result.report["labels"])Require(r["nearest_surface_rms_after_mm"].get<double>()<1e-7,"rigid surface direction/translation differs");
  auto pieces=Labels::New();pieces->CopyInformation(labels);pieces->SetRegions(labels->GetLargestPossibleRegion());pieces->Allocate();pieces->FillBuffer(0);
  for(itk::ImageRegionConstIteratorWithIndex<Labels> it(labels,labels->GetBufferedRegion());!it.IsAtEnd();++it)if(it.Get()){auto i=it.GetIndex();i[1]+=it.Get()==1?1:-1;pieces->SetPixel(i,it.Get());}
  const auto identity=itk::IdentityTransform<double,3>::New();
  const auto local=mplus::RegisterROISurfaces(labels,pieces,labels,pieces,identity,spline,settings);double localError=0;
  for(const auto & label:surfaces)for(const auto & p:label.second){itk::Vector<double,3> delta;for(unsigned a=0;a<3;++a)delta[a]=direction[a][1]*spacing[1]*(label.first==1?1:-1);localError+=local.transform->TransformPoint(p).EuclideanDistanceTo(p+delta);}
  Require(localError/count<.35,"independent opposite ROI motions were lost in the global B-spline fit");
  for(const auto & label:surfaces)for(const auto & p:label.second)Require(vnl_det(mplus::SpatialJacobian(local.transform,p).GetVnlMatrix())>0,"known small local-motion fit folds at a surface sample");
  auto scaled=itk::Similarity3DTransform<double>::New();scaled->SetIdentity();scaled->SetScale(1.01);
  const auto scaledResult=mplus::RegisterROISurfaces(labels,moving,labels,moving,scaled,nullptr,settings);
  for(const auto & piece:scaledResult.pieces)Require(!piece.completeIsRigid,"scaled upstream misreported as complete rigid map");
  settings.onMissing="skip";auto skipped=mplus::RegisterROISurfaces(labels,moving,nullptr,nullptr,initial,spline,settings);Require(skipped.skipped&&!skipped.transform,"missing ROI skip produced a new map");
  settings.onMissing="error";bool missing=false;try{mplus::RegisterROISurfaces(labels,moving,nullptr,nullptr,initial,spline,settings);}catch(const std::invalid_argument &){missing=true;}Require(missing,"missing ROI error ignored");
  settings.maximumMotionMM=.1;bool rejected=false;try{mplus::RegisterROISurfaces(labels,moving,labels,moving,initial,spline,settings);}catch(const std::runtime_error & e){rejected=std::string(e.what()).find("ROI surface rejected:")==0;}Require(rejected,"motion limit ignored");
  std::cout<<"ROI surfaces: two labels, rotated/anisotropic physical geometry, upstream map, direction, bounded fit and missing/motion checks PASS; mean error "<<sum/count<<" mm\n";
  return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
