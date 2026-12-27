#include "mplus/Config.h"
#include "flow_phantom.h"
#include <iostream>
void Require(bool ok,const char * why){if(!ok)throw std::runtime_error(why);}
int main(){try{
  auto image=flow_phantom::Image(true);auto upstream=itk::AffineTransform<double,3>::New();
  auto matrix=upstream->GetMatrix();matrix[0][0]=1.1;matrix[1][1]=.95;matrix[0][1]=.03;upstream->SetMatrix(matrix);
  itk::Vector<double,3> offset;offset[0]=.2;offset[1]=-.1;offset[2]=.3;upstream->SetOffset(offset);
  mplus::Registration<> run;run.SetFixedImage(image);run.SetMovingImage(image);run.SetInitialTransform(upstream);
  const std::vector<mplus::TransformKind> sequence={mplus::TransformKind::Similarity,mplus::TransformKind::Rigid,
    mplus::TransformKind::Similarity,mplus::TransformKind::Rigid,mplus::TransformKind::Scale,
    mplus::TransformKind::Similarity,mplus::TransformKind::Affine};
  for(unsigned i=0;i<sequence.size();++i){auto s=mplus::DefaultStage(sequence[i]);s.name="step_"+std::to_string(i);s.linearHandoff="compose";s.linear.scales=mplus::ParameterScales::PhysicalShift;s.linear.iterations=0;s.metric.mi={0,0,0};s.metric.mse={1,1,1};s.metric.threads=1;s.levels={{1,0}};run.AddStage(s);
    auto roundtrip=mplus::ParseStage(mplus::StageJson(s),"stage");Require(roundtrip.linearHandoff=="compose","handoff JSON lost");}
  const auto result=run.Run();Require(result.reports.size()==sequence.size(),"repeated stage reports lost");
  for(const auto & p:mplus::ConvergenceProbes(image.GetPointer(),27))Require(result.transform->TransformPoint(p).EuclideanDistanceTo(upstream->TransformPoint(p))<1e-10,"lower-DOF stage lost scale/shear/offset");
  // Check active composite derivatives through a noncommuting upstream matrix.
  auto correction=itk::VersorRigid3DTransform<double>::New();correction->SetIdentity();
  auto chain=itk::CompositeTransform<double,3>::New();chain->AddTransform(upstream);chain->AddTransform(correction);chain->SetAllTransformsToOptimizeOff();chain->SetNthTransformToOptimizeOn(1);
  mplus::PointType p;p[0]=3;p[1]=-2;p[2]=1;
  const auto checkJacobian=[&](mplus::TransformType * t){auto base=t->GetParameters();mplus::TransformType::JacobianType j;t->ComputeJacobianWithRespectToParameters(p,j);const double h=1e-6;for(unsigned k=0;k<base.Size();++k){auto q=base;q[k]+=h;t->SetParameters(q);auto plus=t->TransformPoint(p);q=base;q[k]-=h;t->SetParameters(q);auto minus=t->TransformPoint(p);for(unsigned a=0;a<3;++a)Require(std::abs(j(a,k)-(plus[a]-minus[a])/(2*h))<1e-7,"composed correction Jacobian mismatch");}t->SetParameters(base);};
  checkJacobian(chain);
  auto scale=itk::ScaleLogarithmicTransform<double,3>::New();auto parameters=scale->GetParameters();parameters[0]=.1;parameters[1]=-.2;parameters[2]=.05;scale->SetParameters(parameters);
  chain=itk::CompositeTransform<double,3>::New();chain->AddTransform(upstream);chain->AddTransform(scale);chain->SetAllTransformsToOptimizeOff();chain->SetNthTransformToOptimizeOn(1);checkJacobian(chain);
  bool failed=false;try{mplus::CopyLinearTransform(upstream,correction);}catch(const std::invalid_argument &){failed=true;}
  Require(failed,"legacy replace must not silently discard affine components");
  std::cout<<"repeated lower-DOF stages preserve full map, scale-only stage, JSON and physical composed derivatives PASS\n";return 0;
}catch(const std::exception & e){std::cerr<<e.what()<<'\n';return 1;}}
