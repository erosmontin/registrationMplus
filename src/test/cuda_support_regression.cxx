#include <array>
#include "mplus/Transforms.h"
#include "cuda/CubicSupport.h"
#include <itkImageRegionConstIteratorWithIndex.h>
#include <iostream>
#include <limits>
using Image=itk::Image<float,3>;
void Require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
int main(){try{
  auto image=Image::New();image->SetRegions(Image::SizeType({{16,16,16}}));
  image->SetSpacing(Image::SpacingType(std::array<double,3>{{3,3,3}}));image->SetOrigin(Image::PointType(std::array<double,3>{{145.0837707521588,117,-55.99397277832031}}));
  Image::DirectionType d;d.SetIdentity();d[0][0]=d[1][1]=-1;d[0][1]=4.896999906273125e-12;d[1][0]=-d[0][1];image->SetDirection(d);image->Allocate();
  auto t=mplus::MakeBSplineTransform(image.GetPointer(),24,1,0,mplus::BSplineGridGeometry::ExactSpacing);
  std::vector<mplus::cuda::Sample> samples;double minimum=0;unsigned negatives=0;
  for(itk::ImageRegionConstIteratorWithIndex<Image> it(image,image->GetBufferedRegion());!it.IsAtEnd();++it){
    Image::PointType point;image->TransformIndexToPhysicalPoint(it.GetIndex(),point);
    mplus::cuda::Sample s;mplus::BSplineTransform::WeightsType w;mplus::BSplineTransform::ParameterIndexArrayType indices;Image::PointType mapped;bool inside;
    t->TransformPoint(point,mapped,w,indices,inside);
    for(int c=0;c<3;++c)s.point[c]=point[c];
    for(int k=0;k<64;++k){s.index[k]=inside?indices[k]:-1;s.weight[k]=inside?w[k]:0;minimum=std::min(minimum,s.weight[k]);negatives+=s.weight[k]<0;}
    samples.push_back(s);
  }
  // Sample near coefficient knots: ITK's expanded cubic polynomial suffers
  // cancellation near |u|=2. Preserve actual native weights, not fabricated data.
  const auto coefficients=t->GetCoefficientImages()[0];
  for(int k=1;k<256;++k){itk::ContinuousIndex<double,3> q;q[0]=3-k*std::numeric_limits<double>::epsilon();q[1]=2.2;q[2]=2.8;
    Image::PointType point;coefficients->TransformContinuousIndexToPhysicalPoint(q,point);
    mplus::BSplineTransform::WeightsType w;mplus::BSplineTransform::ParameterIndexArrayType indices;Image::PointType mapped;bool inside;
    t->TransformPoint(point,mapped,w,indices,inside);if(!inside)continue;
    mplus::cuda::Sample s;for(int c=0;c<3;++c)s.point[c]=point[c];
    for(int j=0;j<64;++j){s.index[j]=indices[j];s.weight[j]=w[j];minimum=std::min(minimum,w[j]);negatives+=w[j]<0;}
    samples.push_back(s);
  }
  auto support=mplus::cuda::BuildCubicSupport(samples,t->GetNumberOfParametersPerDimension());
  double error=0;for(std::size_t i=0;i<samples.size();++i)for(int k=0;k<64;++k)error=std::max(error,std::abs(samples[i].weight[k]-support.Weight(i,k)));
  std::cout.precision(17);std::cout<<"native cubic negative weights="<<negatives<<" min="<<minimum<<" factored max error="<<error<<'\n';
  Require(negatives>0,"fixture must reproduce native signed boundary roundoff");Require(error<1e-14,"factorization error");
  for(int failure=0;failure<5;++failure){auto bad=samples;switch(failure){case 0:bad[0].weight[0]=-.001;break;case 1:bad[0].weight[0]=std::numeric_limits<double>::quiet_NaN();break;case 2:bad[0].index[2]+=1;break;case 3:bad[0].weight[20]+=.01;break;case 4:{const int shift=support.row-2-bad[0].index[0]%support.row;for(auto & index:bad[0].index)index+=shift;break;}}
    bool failed=false;try{mplus::cuda::BuildCubicSupport(bad,t->GetNumberOfParametersPerDimension());}catch(const std::invalid_argument&){failed=true;}Require(failed,"corrupt support accepted");}
#ifdef MPLUS_WITH_CUDA
  image->FillBuffer(0);
  mplus::cuda::Geometry geometry;for(int a=0;a<3;++a){geometry.size[a]=16;geometry.origin[a]=image->GetOrigin()[a];for(int c=0;c<3;++c)geometry.physicalToIndex[3*a+c]=image->GetInverseDirection()[a][c]/3;}
  mplus::cuda::BSplineMSE pipeline(image->GetBufferPointer(),geometry,samples,t->GetNumberOfParametersPerDimension(),{0,32*1048576});
  auto parameters=t->GetParameters();for(unsigned i=0;i<parameters.Size();++i)parameters[i]=.1*std::sin(i*.7);t->SetParameters(parameters);
  pipeline.Evaluate(parameters.data_block());const auto probes=pipeline.Probes();double mapping=0;
  for(std::size_t i=0;i<samples.size();++i){Image::PointType x;for(int c=0;c<3;++c)x[c]=samples[i].point[c];const auto mapped=t->TransformPoint(x);for(int c=0;c<3;++c)mapping=std::max(mapping,std::abs(mapped[c]-probes[i].point[c]));}
  std::cout<<"factored GPU mapping_error="<<mapping<<" owned_bytes="<<pipeline.Stats().peakOwnedBytes<<'\n';Require(mapping<1e-11,"factored transform parity");
#endif
  std::cout<<"support corruption checks passed\n";
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
