#include "mplus/SVFRegistration.h"
#include "flow_phantom.h"
#include <iostream>
#include <random>
int main()
{
 try {
  using Image=itk::Image<float,3>;auto image=Image::New();Image::SizeType size;size.Fill(5);image->SetRegions(size);Image::SpacingType h;h[0]=1.2;h[1]=1.6;h[2]=2.1;image->SetSpacing(h);Image::PointType o;o.Fill(-3);image->SetOrigin(o);Image::DirectionType d;d.SetIdentity();const double a=.3;d[0][0]=d[1][1]=std::cos(a);d[0][1]=-std::sin(a);d[1][0]=std::sin(a);image->SetDirection(d);image->Allocate();
  mplus::Stage velocityStage;velocityStage.kind=mplus::TransformKind::SVF;velocityStage.bspline.gridSpacingMM=6;velocityStage.bspline.borderKnots=3;velocityStage.bspline.geometry=mplus::BSplineGridGeometry::ExactSpacing;velocityStage.svf.paddingMM=3;
  mplus::VelocityBasis compact;compact.Initialize(image,velocityStage);mplus::FieldParameters parameters(compact.spline->GetNumberOfParameters());
  for(std::size_t i=0;i<parameters.Size();++i)parameters[i]=.1*std::sin(i*.73);compact.spline->SetParameters(parameters);const auto sampled=compact.Sample(parameters);
  double basisError=0;for(std::size_t i=0;i<compact.grid.Count();++i){const auto point=compact.grid.Point(i);const auto native=compact.spline->TransformPoint(point)-point;for(int c=0;c<3;++c)basisError=std::max(basisError,std::abs(sampled[3*i+c]-native[c]));}
  std::cout<<"compact velocity native evaluation error "<<basisError<<" cache bytes "<<compact.CachedBytes()<<" old payload "<<compact.grid.Count()*1024<<std::endl;
  if(basisError>2e-15 || compact.CachedBytes()>compact.grid.Count()*32+512)throw std::runtime_error("compact velocity cache mismatch");
  const auto grid=mplus::FlowGrid::Padded(image,3);mplus::FieldParameters v(3*grid.Count());itk::Array<double> force(v.Size());
  for(std::size_t i=0;i<grid.Count();++i)for(int c=0;c<3;++c){v[3*i+c]=.09*std::sin(.73*i+.2*c)+.025;force[3*i+c]=std::cos(.17*i+.3*c)/grid.Count();}
  mplus::FlowTrace trace;
  for(int sign:{1,-1})
  {
  trace.Integrate(grid,v,3,sign);auto g=trace.Adjoint(force);
  for(double step:{1e-3,1e-4,1e-5}){double max=0;for(unsigned int k=0;k<v.Size();k+=113){auto p=v;p[k]+=step;trace.Integrate(grid,p,3,sign);double plus=0;for(unsigned int j=0;j<v.Size();++j)plus+=trace.Displacement()[j]*force[j];p[k]-=2*step;trace.Integrate(grid,p,3,sign);double minus=0;for(unsigned int j=0;j<v.Size();++j)minus+=trace.Displacement()[j]*force[j];max=std::max(max,std::abs((plus-minus)/(2*step)-g[k]));}std::cout<<"integration adjoint sign "<<sign<<" step "<<step<<" "<<max<<std::endl;if(max>1e-6)throw std::runtime_error("integration derivative");}
  }
  // Boundary ties must be symmetric even after an oblique world/index round trip.
  auto affine=v;for(std::size_t i=0;i<grid.Count();++i){const auto x=grid.Point(i);affine[3*i]=.2*x[0]+.1*x[1];affine[3*i+1]=.05*x[2];affine[3*i+2]=.08*x[0];}
  double boundaryError=0;
  for(std::size_t i=0;i<grid.Count();++i){const auto x=grid.Point(i);const auto j=grid.Sample(affine,x).derivative;for(int a=0;a<3;++a){auto plus=x,minus=x;plus[a]+=1e-4;minus[a]-=1e-4;const auto numeric=(grid.Sample(affine,plus,false).value-grid.Sample(affine,minus,false).value)/2e-4;for(int c=0;c<3;++c)boundaryError=std::max(boundaryError,std::abs(numeric[c]-j[c][a]));}}
  std::cout<<"oblique boundary interpolation Jacobian FD error "<<boundaryError<<std::endl;if(boundaryError>1e-8)throw std::runtime_error("oblique boundary tie derivative");
  mplus::RegularizationSettings settings;settings.bending=.3;settings.rigidity=.2;settings.sampleSpacingMM=2;
  auto weights=mplus::MapLike<mplus::BSplineRegularizer::WeightImage>(image);auto labels=mplus::MapLike<mplus::BSplineRegularizer::LabelImage>(image);
  for(std::size_t i=0;i<125;++i){weights->GetBufferPointer()[i]=.4+.003*i;labels->GetBufferPointer()[i]=i<60?1:2;}settings.labelWeights[1]={2,3};settings.labelWeights[2]={.3,.1};
  mplus::FlowRegularizer regularizer;regularizer.Initialize(grid,image,settings,weights,labels);auto regularized=mplus::DenseFlowTransform::New();regularized->Configure(grid);regularized->SetParameters(v);itk::Array<double> rg(v.Size());rg.Fill(0);regularizer.Evaluate(regularized,&rg);
  std::cout<<"compact regularization cache bytes "<<regularizer.CachedBytes()<<" samples "<<regularizer.Samples()<<" old stencil payload "<<regularizer.Samples()*19*104<<std::endl;
  if(regularizer.CachedBytes()>48*regularizer.Samples()+4096)throw std::runtime_error("regularization cache unexpectedly large");
  double analytic=0;for(unsigned int j=0;j<v.Size();++j)analytic+=rg[j]*std::cos(.3*j);
  for(double step:{1e-3,1e-4,1e-5}){auto p=v;for(unsigned int j=0;j<v.Size();++j)p[j]+=step*std::cos(.3*j);regularized->SetParameters(p);const double plus=regularizer.Evaluate(regularized);for(unsigned int j=0;j<v.Size();++j)p[j]-=2*step*std::cos(.3*j);regularized->SetParameters(p);const double minus=regularizer.Evaluate(regularized);const double error=std::abs((plus-minus)/(2*step)-analytic);std::cout<<"oblique anisotropic weighted field regularizer "<<step<<" "<<error<<std::endl;if(error>1e-6)throw std::runtime_error("physical field regularizer derivative");}
  auto rigid=v;for(std::size_t i=0;i<grid.Count();++i){const auto x=grid.Point(i);auto y=x;y[0]=std::cos(.2)*x[0]-std::sin(.2)*x[1]+.5;y[1]=std::sin(.2)*x[0]+std::cos(.2)*x[1]-.3;for(int c=0;c<3;++c)rigid[3*i+c]=y[c]-x[c];}regularized->SetParameters(rigid);const auto rigidEnergy=regularizer.Evaluate(regularized);std::cout<<"finite rigid motion energy "<<rigidEnergy<<std::endl;if(rigidEnergy>1e-25)throw std::runtime_error("rigid motion penalized as deformation");
  auto reference=flow_phantom::Image(true);const auto common=mplus::FlowGrid::Padded(reference,0);mplus::FieldParameters sine(3*common.Count());
  for(std::size_t i=0;i<common.Count();++i){const auto x=common.Point(i);const double amplitude[3]={.8,-.5,.35};for(int c=0;c<3;++c)sine[3*i+c]=amplitude[c]*std::sin(itk::Math::pi*x[c]/15);}
  double first=0,last=0,previous=0,delta36=0;
  for(unsigned int steps:{1u,3u,6u,7u})
  {
    trace.Integrate(common,sine,steps);double squared=0;std::size_t count=0;
    for(double z=-11.5;z<=11.5;z+=1)for(double y=-11.5;y<=11.5;y+=1)for(double x=-11.5;x<=11.5;x+=1){mplus::PhysicalPoint q;q[0]=x;q[1]=y;q[2]=z;const auto estimated=q+common.Sample(trace.Displacement(),q,false).value;const auto exact=flow_phantom::Flow(q);squared+=(estimated-exact).GetSquaredNorm();++count;}
    last=std::sqrt(squared/count);if(steps==1)first=last;if(steps==6)delta36=std::abs(previous-last);if(steps==7 && std::abs(previous-last)>=delta36)throw std::runtime_error("SS refinement not converging");previous=last;
    auto dense=mplus::DenseFlowTransform::New();dense->Configure(common);dense->SetParameters(trace.Displacement());const auto topology=mplus::CheckTopology(dense,reference,1e-6);
    std::cout<<"analytic sine steps "<<steps<<" mapping RMS "<<last<<" minimum Jacobian "<<topology.minimum<<" samples "<<topology.samples<<std::endl;
  }
  if(last>=first || last>.03)throw std::runtime_error("analytic flow accuracy/refinement");
  mplus::FlowTrace negative;negative.Integrate(common,sine,7,-1);double rtSquared=0,rtMax=0;std::size_t rtCount=0;
  for(double z=-11.5;z<=11.5;z+=1)for(double y=-11.5;y<=11.5;y+=1)for(double x=-11.5;x<=11.5;x+=1){mplus::PhysicalPoint q;q[0]=x;q[1]=y;q[2]=z;const auto a=q+common.Sample(trace.Displacement(),q,false).value;const auto error=(a+common.Sample(negative.Displacement(),a,false).value-q).GetNorm();rtSquared+=error*error;rtMax=std::max(rtMax,error);++rtCount;}std::cout<<"analytic flow inverse round-trip RMS/max "<<std::sqrt(rtSquared/rtCount)<<"/"<<rtMax<<std::endl;if(rtMax>.05)throw std::runtime_error("negative velocity inverse accuracy");
  for(auto & x:sine)x=.2;trace.Integrate(common,sine,6);for(const auto & x:trace.Displacement())if(std::abs(x-.2)>1e-13)throw std::runtime_error("constant translation integration");
  for(std::size_t i=0;i<common.Count();++i){const auto x=common.Point(i);sine[3*i]=-2*x[0];sine[3*i+1]=sine[3*i+2]=0;}
  trace.Integrate(common,sine,0);auto folded=mplus::DenseFlowTransform::New();folded->Configure(common);folded->SetParameters(trace.Displacement());bool rejected=false;try{mplus::CheckTopology(folded,reference,1e-6);}catch(const std::runtime_error &){rejected=true;}if(!rejected)throw std::runtime_error("coarse smooth velocity fold accepted");std::cout<<"coarse smooth velocity fold rejected"<<std::endl;
  return 0;
 } catch(const std::exception & e){std::cerr<<e.what()<<std::endl;return 1;}
}
