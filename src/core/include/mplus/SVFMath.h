#pragma once
#include <sstream>
#include "itkIdentityTransform.h"
#include "mplus/Consistency.h"
#include "mplus/TransformOps.h"
#include "itkSparseTransformJacobian.h"
#include <array>
#include <limits>
namespace mplus
{
using FieldParameters=itk::OptimizerParameters<double>;
// A dense physical grid with interleaved world-coordinate vectors. Constant
// displacement continuation is used only during integration; export has finite support.
struct FlowGrid
{
  DoubleField::Pointer geometry;
  std::size_t Count() const { return geometry->GetLargestPossibleRegion().GetNumberOfPixels(); }
  PhysicalPoint Point(std::size_t n) const { PhysicalPoint x;geometry->TransformIndexToPhysicalPoint(geometry->ComputeIndex(n),x);return x; }
  struct Basis { std::array<std::size_t,8> index;std::array<double,8> weight;SpatialMatrix derivative;ConsistencyVector value; };
  static FlowGrid Padded(const itk::ImageBase<3> * reference,double padding)
  {
    if(!reference || !std::isfinite(padding) || padding<0)throw std::invalid_argument("SVF: invalid grid/padding");
    FlowGrid g;g.geometry=DoubleField::New();auto size=reference->GetLargestPossibleRegion().GetSize();
    itk::Index<3> first=reference->GetLargestPossibleRegion().GetIndex();
    for(int a=0;a<3;++a){const auto p=static_cast<long>(std::ceil(padding/reference->GetSpacing()[a]));first[a]-=p;size[a]+=2*p;if(size[a]<3)throw std::invalid_argument("SVF: grid needs at least three nodes per axis");}
    PhysicalPoint origin;reference->TransformIndexToPhysicalPoint(first,origin);
    g.geometry->SetRegions(size);g.geometry->SetOrigin(origin);g.geometry->SetSpacing(reference->GetSpacing());g.geometry->SetDirection(reference->GetDirection());
    // ComputeOffset/ComputeIndex require a buffered region, but no pixel allocation.
    return g;
  }
  Basis Sample(const FieldParameters & p,const PhysicalPoint & x,bool derivatives=true) const
  {
    if(p.Size()!=3*Count())throw std::invalid_argument("SVF field parameter size mismatch");
    return SampleValues([&](std::size_t i){return p[i];},x,derivatives);
  }
  template<class TValues> Basis SampleValues(const TValues & value,const PhysicalPoint & x,bool derivatives=true) const
  {
    Basis b;b.value.Fill(0);b.derivative.Fill(0);
    for(int a=0;a<3;++a)if(!std::isfinite(x[a]))throw std::runtime_error("SVF nonfinite integration coordinate");
    itk::ContinuousIndex<double,3> q;geometry->TransformPhysicalPointToContinuousIndex(x,q);
    const auto sz=geometry->GetLargestPossibleRegion().GetSize();long lo[3];double t[3];
    for(int a=0;a<3;++a){const double v=std::clamp(q[a],0.,double(sz[a]-1));lo[a]=std::min<long>(sz[a]-2,std::floor(v));t[a]=v-lo[a];}
    for(int k=0;k<8;++k)
    {
      itk::Index<3> i;double w=1;for(int a=0;a<3;++a){const bool up=(k>>a)&1;i[a]=lo[a]+up;w*=up?t[a]:1-t[a];}
      b.index[k]=geometry->ComputeOffset(i);b.weight[k]=w;
      for(int c=0;c<3;++c)b.value[c]+=w*value(3*b.index[k]+c);
    }
    if(!derivatives)return b;
    // Exact derivative inside cells; symmetric one-sided slopes at knots. The
    // clamped extension has zero slope strictly outside and half slope at edges.
    SpatialMatrix local;local.Fill(0);
    for(int a=0;a<3;++a)
    {
      const double nearest=std::round(q[a]);const bool knot=std::abs(q[a]-nearest)<1e-10;
      // Canonicalize ties before the outside check: oblique index round trips
      // can put an exact boundary point a few ulps beyond the grid.
      const double coordinate=knot?nearest:q[a];
      if(coordinate<0 || coordinate>sz[a]-1)continue;
      const int patterns=knot?2:1;
      for(int side=0;side<patterns;++side)
      {
        const long l=knot?static_cast<long>(nearest)-1+side:lo[a];if(l<0 || l>=long(sz[a])-1)continue;
        for(int k=0;k<8;++k)
        {
          itk::Index<3> i;double dw=((k>>a)&1)?1:-1;
          for(int d=0;d<3;++d){const bool up=(k>>d)&1;i[d]=(d==a?l:lo[d])+up;if(d!=a)dw*=up?t[d]:1-t[d];}
          const auto n=geometry->ComputeOffset(i);for(int c=0;c<3;++c)local[c][a]+=value(3*n+c)*dw/(patterns*geometry->GetSpacing()[a]);
        }
      }
    }
    b.derivative=local*geometry->GetDirection().GetInverse();return b;
  }
  DoubleField::Pointer Image(const FieldParameters & p) const
  {
    auto image=MapLike<DoubleField>(geometry);for(std::size_t i=0;i<Count();++i){ConsistencyVector v;for(int c=0;c<3;++c)v[c]=p[3*i+c];image->GetBufferPointer()[i]=v;}return image;
  }
};
inline void Scatter(const FlowGrid::Basis & b,const ConsistencyVector & force,itk::Array<double> & g)
{for(int k=0;k<8;++k)for(int c=0;c<3;++c)g[3*b.index[k]+c]+=b.weight[k]*force[c];}

struct FlowTrace
{
  FlowGrid grid;int sign=1;unsigned int steps=0;std::vector<FieldParameters> fields;
  void Integrate(const FlowGrid & g,const FieldParameters & velocity,unsigned int squarings,int direction=1)
  {
    if(squarings>12 || (direction!=1 && direction!=-1))throw std::invalid_argument("SVF: squaring_steps must be 0..12 and sign +/-1");
    if(velocity.Size()!=3*g.Count())throw std::invalid_argument("SVF velocity/grid size mismatch");
    grid=g;sign=direction;steps=squarings;fields.clear();auto u=velocity;const double scale=direction/std::ldexp(1.,steps);
    for(auto & v:u){if(!std::isfinite(v))throw std::invalid_argument("SVF velocity must be finite");v*=scale;}fields.push_back(u);
    for(unsigned int s=0;s<steps;++s)
    {
      FieldParameters next(u.Size());
      for(std::size_t i=0;i<grid.Count();++i)
      {auto x=grid.Point(i);for(int c=0;c<3;++c)x[c]+=u[3*i+c];const auto b=grid.Sample(u,x,false);for(int c=0;c<3;++c)next[3*i+c]=u[3*i+c]+b.value[c];}
      fields.push_back(next);u=std::move(next);
    }
  }
  const FieldParameters & Displacement() const {return fields.back();}
  itk::Array<double> Adjoint(const itk::Array<double> & outputGradient) const
  {
    auto g=outputGradient;
    for(unsigned int s=steps;s>0;--s)
    {
      const auto & u=fields[s-1];itk::Array<double> previous(g.Size());previous.Fill(0);
      for(std::size_t i=0;i<grid.Count();++i)
      {
        auto x=grid.Point(i);ConsistencyVector force;for(int c=0;c<3;++c){x[c]+=u[3*i+c];force[c]=g[3*i+c];}
        const auto b=grid.Sample(u,x);
        Scatter(b,force,previous);
        for(int a=0;a<3;++a){previous[3*i+a]+=force[a];for(int c=0;c<3;++c)previous[3*i+a]+=b.derivative[c][a]*force[c];}
      }
      g=std::move(previous);
    }
    for(auto & v:g)v*=sign/std::ldexp(1.,steps);return g;
  }
};
inline SpatialMatrix ExactSpatialJacobian(const TransformType * transform,const PhysicalPoint & x)
{
  if(!transform||dynamic_cast<const itk::IdentityTransform<double,3> *>(transform)){SpatialMatrix j;j.SetIdentity();return j;}
  if(!DefinedAt(transform,x))throw std::invalid_argument("SVF upstream transform does not cover required physical domain");
  if(const auto * l=dynamic_cast<const LinearTransform *>(transform))return l->GetMatrix();
  if(const auto * b=dynamic_cast<const BSplineTransform *>(transform))return SplineDifferential{b}.Jacobian(x);
  if(const auto * f=dynamic_cast<const FieldTransform *>(transform))
  {
    const auto field=f->GetDisplacementField();const auto g=FlowGrid::Padded(field,0);
    auto j=g.SampleValues([&](std::size_t k){return field->GetBufferPointer()[k/3][k%3];},x).derivative;
    for(int c=0;c<3;++c)j[c][c]+=1;return j;
  }
  if(const auto * composite=dynamic_cast<const itk::CompositeTransform<double,3> *>(transform))
  {
    SpatialMatrix j;j.SetIdentity();auto y=x;for(std::size_t n=composite->GetNumberOfTransforms();n>0;--n){const auto t=composite->GetNthTransformConstPointer(n-1);j=ExactSpatialJacobian(t,y)*j;y=t->TransformPoint(y);}return j;
  }
  throw std::invalid_argument("SVF: unsupported upstream spatial derivative");
}
// ITK metric bridge parameterized by the actual integrated displacement. Its
// gradient is subsequently pulled through every scaling-and-squaring operation.
class DenseFlowTransform : public itk::Transform<double,3,3>,public itk::SparseTransformJacobian
{
public:
  using Self=DenseFlowTransform;using Superclass=itk::Transform<double,3,3>;using Pointer=itk::SmartPointer<Self>;
  itkNewMacro(Self);itkTypeMacro(DenseFlowTransform,Transform);
  FlowGrid grid;TransformType::ConstPointer upstream;
  void Configure(const FlowGrid & g,const TransformType * u=nullptr){grid=g;upstream=u;this->m_Parameters.SetSize(3*g.Count());this->m_Parameters.Fill(0);}
  void SetParameters(const ParametersType & p) override {this->m_Parameters=p;this->Modified();}
  void SetFixedParameters(const FixedParametersType & p) override {this->m_FixedParameters=p;}
  NumberOfParametersType GetNumberOfParameters() const override {return this->m_Parameters.Size();}
  void ValidatePoint(const InputPointType & x) const
  {
    itk::ContinuousIndex<double,3> q;grid.geometry->TransformPhysicalPointToContinuousIndex(x,q);const auto size=grid.geometry->GetLargestPossibleRegion().GetSize();
    for(int a=0;a<3;++a)if(!std::isfinite(q[a]) || q[a]<-1e-7 || q[a]>size[a]-1+1e-7)throw std::runtime_error("SVF objective outside finite field domain; increase padding_mm");
  }
  OutputPointType TransformPoint(const InputPointType & x) const override {ValidatePoint(x);const auto y=x+grid.Sample(this->m_Parameters,x,false).value;if(upstream && !DefinedAt(upstream,y))throw std::runtime_error("SVF upstream field does not cover mapped point");return upstream?upstream->TransformPoint(y):y;}
  void SparseJacobian(const itk::Point<double,3> & x,std::vector<Column> & columns) const override
  {
    ValidatePoint(x);const auto b=grid.Sample(this->m_Parameters,x,false);const auto j=ExactSpatialJacobian(upstream,x+b.value);columns.resize(24);
    for(int k=0;k<8;++k)for(int c=0;c<3;++c){auto & col=columns[3*k+c];col.index=3*b.index[k]+c;for(int a=0;a<3;++a)col.value[a]=j[a][c]*b.weight[k];}
  }
  void ComputeJacobianWithRespectToParameters(const InputPointType & x,JacobianType & j) const override
  {j.SetSize(3,GetNumberOfParameters());j.Fill(0);std::vector<Column> columns;SparseJacobian(x,columns);for(const auto & col:columns)for(int c=0;c<3;++c)j(c,col.index)+=col.value[c];}
  void ComputeJacobianWithRespectToPosition(const InputPointType & x,JacobianPositionType & j) const override
  {ValidatePoint(x);const auto b=grid.Sample(this->m_Parameters,x);auto local=b.derivative;for(int c=0;c<3;++c)local[c][c]+=1;j=(ExactSpatialJacobian(upstream,x+b.value)*local).GetVnlMatrix();}
protected:
  DenseFlowTransform()=default;
  itk::LightObject::Pointer InternalClone() const override {auto c=Self::New();c->Configure(grid,upstream);c->SetParameters(this->m_Parameters);return c.GetPointer();}
};
struct DenseDifferential
{
  const DenseFlowTransform * transform;
  PhysicalPoint Value(const PhysicalPoint & x) const {return transform->TransformPoint(x);}
  SpatialMatrix Jacobian(const PhysicalPoint & x) const {DenseFlowTransform::JacobianPositionType j;transform->ComputeJacobianWithRespectToPosition(x,j);return j;}
  void Accumulate(const PhysicalPoint & x,const ConsistencyVector & force,ConsistencyGradient & gradient) const
  {std::vector<itk::SparseTransformJacobian::Column> columns;transform->SparseJacobian(x,columns);for(const auto & col:columns)for(int c=0;c<3;++c)gradient[col.index]+=col.value[c]*force[c];}
};
struct TopologyReport {double minimum=std::numeric_limits<double>::infinity(),maximum=-std::numeric_limits<double>::infinity();std::size_t samples=0;};
// Check every trilinear cell at interior and one-sided corner positions. This is
// numerical evidence on the declared domain, not a global injectivity proof.
inline TopologyReport CheckTopology(const DenseFlowTransform * transform,const itk::ImageBase<3> * domain,double minimum)
{
  if(!std::isfinite(minimum) || minimum<=0)throw std::invalid_argument("SVF minimum_jacobian must be finite positive");
  TopologyReport report;const auto r=domain->GetLargestPossibleRegion();for(int a=0;a<3;++a)if(r.GetSize()[a]<2)throw std::invalid_argument("SVF topology requires at least two reference nodes per axis");itk::Index<3> i;
  for(i[2]=r.GetIndex()[2];i[2]<r.GetUpperIndex()[2];++i[2])for(i[1]=r.GetIndex()[1];i[1]<r.GetUpperIndex()[1];++i[1])for(i[0]=r.GetIndex()[0];i[0]<r.GetUpperIndex()[0];++i[0])
   for(int k=0;k<27;++k)
   {
     int v=k;itk::ContinuousIndex<double,3> q;for(int a=0;a<3;++a){const int t=v%3;v/=3;q[a]=i[a]+(t==0?1e-7:t==1?.5:1-1e-7);}
     PhysicalPoint x;domain->TransformContinuousIndexToPhysicalPoint(q,x);
     itk::ContinuousIndex<double,3> fieldIndex;transform->grid.geometry->TransformPhysicalPointToContinuousIndex(x,fieldIndex);
     const auto size=transform->grid.geometry->GetLargestPossibleRegion().GetSize();for(int a=0;a<3;++a)if(fieldIndex[a]<0 || fieldIndex[a]>size[a]-1)throw std::runtime_error("SVF topology domain outside field; increase padding_mm");
     const auto j=DenseDifferential{transform}.Jacobian(x);const double det=vnl_determinant(j.GetVnlMatrix());
     if(!std::isfinite(det) || det<=minimum)
     {
       std::ostringstream error;error.precision(17);error<<"SVF rejected: nonfinite/nonpositive or below-threshold discrete Jacobian: det="<<det<<" required>"<<minimum<<" physical_point="<<x<<" cell="<<i<<" probe="<<k;
       throw std::runtime_error(error.str());
     }
     report.minimum=std::min(report.minimum,det);report.maximum=std::max(report.maximum,det);++report.samples;
   }
  return report;
}
} // namespace mplus
