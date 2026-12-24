#pragma once
#include "mplus/SVFMath.h"
#include "mplus/Regularization.h"
namespace mplus
{
// Finite-difference bending and finite-strain rigidity of the integrated total
// deformation. Stencil transposes include every affected neighbor, not just the
// quadrature nodes. Derivatives follow oriented physical axes in millimeters.
class FlowRegularizer
{
  struct Stencil {std::ptrdiff_t index;std::array<double,3> first{};std::array<double,9> second{};};
  struct Sample {double bending,rigidity;std::size_t index;};
  FlowGrid grid;std::vector<Sample> samples;std::vector<Stencil> basis;
public:
  std::size_t Samples() const {return samples.size();}
  std::size_t CachedBytes() const {return samples.capacity()*sizeof(Sample)+basis.capacity()*sizeof(Stencil);}
  void Initialize(const FlowGrid & g,const itk::ImageBase<3> * reference,const RegularizationSettings & settings,
    const BSplineRegularizer::WeightImage * weights=nullptr,const BSplineRegularizer::LabelImage * labels=nullptr)
  {
    if(settings.folding!=0)throw std::invalid_argument("the folding penalty supports B-spline stages only");
    settings.Validate();grid=g;samples.clear();basis.clear();if(!settings.Enabled())return;
    const auto d=g.geometry->GetDirection();for(int a=0;a<3;++a)for(int b=0;b<3;++b){double dot=0;for(int c=0;c<3;++c)dot+=d[c][a]*d[c][b];if(std::abs(dot-(a==b?1:0))>1e-8)throw std::invalid_argument("SVF regularization requires orthonormal direction");}
    BSplineRegularizer::WeightImage::Pointer wf;BSplineRegularizer::LabelImage::Pointer lf;
    if(!settings.weightImage.empty()){if(weights)throw std::invalid_argument("regularization: duplicate weight image");wf=ReadImage<BSplineRegularizer::WeightImage>(settings.weightImage);weights=wf;}
    if(!settings.labelImage.empty()){if(labels)throw std::invalid_argument("regularization: duplicate label image");lf=ReadImage<BSplineRegularizer::LabelImage>(settings.labelImage);labels=lf;}
    if(!settings.labelWeights.empty() && !labels)throw std::invalid_argument("regularization.label_weights requires labels");
    if(weights)for(itk::ImageRegionConstIterator<BSplineRegularizer::WeightImage> it(weights,weights->GetLargestPossibleRegion());!it.IsAtEnd();++it)if(!std::isfinite(it.Get()) || it.Get()<0)throw std::invalid_argument("regularization weights must be finite nonnegative");
    auto wi=itk::LinearInterpolateImageFunction<BSplineRegularizer::WeightImage,double>::New();auto li=itk::NearestNeighborInterpolateImageFunction<BSplineRegularizer::LabelImage,double>::New();
    if(weights)wi->SetInputImage(weights);if(labels)li->SetInputImage(labels);
    for(const auto & x:PhysicalSamples(reference,settings.sampleSpacingMM))
    {
      double w=1;TissuePenalty tissue;
      if(weights){if(!wi->IsInsideBuffer(x))throw std::invalid_argument("regularization weights do not cover samples");w=wi->Evaluate(x);}
      if(labels){if(!li->IsInsideBuffer(x))throw std::invalid_argument("regularization labels do not cover samples");const auto it=settings.labelWeights.find(li->Evaluate(x));if(it!=settings.labelWeights.end())tissue=it->second;}
      Sample s;s.bending=settings.bending*w*tissue.bending;s.rigidity=settings.rigidity*w*tissue.rigidity;
      itk::Index<3> node;grid.geometry->TransformPhysicalPointToIndex(x,node);const auto size=grid.geometry->GetLargestPossibleRegion().GetSize();
      for(int a=0;a<3;++a)if(node[a]<1 || node[a]>=long(size[a])-1)throw std::invalid_argument("SVF regularization stencil outside field: increase padding_mm");
      s.index=grid.geometry->ComputeOffset(node);
      if(basis.empty())
      {
      std::map<std::size_t,Stencil> stencils;const auto h=grid.geometry->GetSpacing();
      auto add=[&](const itk::Index<3> & i,int a,int b,double v){const auto n=grid.geometry->ComputeOffset(i);auto & z=stencils[n];z.index=n;if(b<0)z.first[a]+=v;else z.second[3*a+b]+=v;};
      for(int a=0;a<3;++a)
      {
        for(int side:{-1,1}){auto i=node;i[a]+=side;add(i,a,-1,side/(2*h[a]));add(i,a,a,1/(h[a]*h[a]));}add(node,a,a,-2/(h[a]*h[a]));
        for(int b=0;b<3;++b)if(b!=a)for(int sa:{-1,1})for(int sb:{-1,1}){auto i=node;i[a]+=sa;i[b]+=sb;add(i,a,b,sa*sb/(4*h[a]*h[b]));}
      }
      for(const auto & z:stencils){auto stencil=z.second;stencil.index-=std::ptrdiff_t(s.index);basis.push_back(stencil);}
      }
      samples.push_back(s);
    }
  }
  double Evaluate(const DenseFlowTransform * transform,itk::Array<double> * gradient=nullptr) const
  {
    if(samples.empty())return 0;
    const auto & p=transform->GetParameters();FieldParameters displacement(p.Size());
    // Apply priors to total U(exp(v)(x)), so a rigid upstream remains strain-free.
    if(!transform->upstream)displacement=p;
    else for(std::size_t i=0;i<grid.Count();++i){const auto x=grid.Point(i);const auto v=transform->TransformPoint(x)-x;for(int c=0;c<3;++c)displacement[3*i+c]=v[c];}
    itk::Array<double> totalGradient;if(gradient){totalGradient.SetSize(p.Size());totalGradient.Fill(0);}
    double energy=0;const auto d=grid.geometry->GetDirection();const double scale=1./samples.size();
    for(const auto & s:samples)
    {
      double g[3][3],h[3][3][3]={},strain[3][3]={},stress[3][3]={};for(int c=0;c<3;++c)for(int a=0;a<3;++a)g[c][a]=d[c][a];
      for(const auto & b:basis)for(int c=0;c<3;++c)for(int a=0;a<3;++a){g[c][a]+=displacement[3*std::size_t(std::ptrdiff_t(s.index)+b.index)+c]*b.first[a];for(int z=0;z<3;++z)h[c][a][z]+=displacement[3*std::size_t(std::ptrdiff_t(s.index)+b.index)+c]*b.second[3*a+z];}
      for(int a=0;a<3;++a)for(int z=0;z<3;++z){strain[a][z]=a==z?-1:0;for(int c=0;c<3;++c)strain[a][z]+=g[c][a]*g[c][z];energy+=scale*s.rigidity*strain[a][z]*strain[a][z]/4;for(int c=0;c<3;++c)energy+=scale*s.bending*h[c][a][z]*h[c][a][z];}
      if(!gradient)continue;
      for(int c=0;c<3;++c)for(int a=0;a<3;++a)for(int z=0;z<3;++z)stress[c][a]+=g[c][z]*strain[z][a];
      for(const auto & b:basis)for(int c=0;c<3;++c){double v=0;for(int a=0;a<3;++a){v+=s.rigidity*stress[c][a]*b.first[a];for(int z=0;z<3;++z)v+=2*s.bending*h[c][a][z]*b.second[3*a+z];}totalGradient[3*std::size_t(std::ptrdiff_t(s.index)+b.index)+c]+=scale*v;}
    }
    if(gradient)for(std::size_t i=0;i<grid.Count();++i){auto y=grid.Point(i);for(int c=0;c<3;++c)y[c]+=p[3*i+c];const auto j=ExactSpatialJacobian(transform->upstream,y);for(int a=0;a<3;++a)for(int c=0;c<3;++c)(*gradient)[3*i+a]+=j[c][a]*totalGradient[3*i+c];}
    return energy;
  }
};
} // namespace mplus
