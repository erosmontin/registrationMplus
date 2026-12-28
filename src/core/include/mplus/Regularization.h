#pragma once
#include "mplus/ExecutionBudget.h"
#include "mplus/MetricBalancing.h"
#include <functional>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "mplus/Transforms.h"
#include "mplus/Outputs.h"
#include "mplus/PhysicalMetrics.h"
#include "mplus/SoftDice.h"
#include "itkImageRegionConstIterator.h"
#include "itkLinearInterpolateImageFunction.h"
#include "itkNearestNeighborInterpolateImageFunction.h"
#include "itkMplus.h"
#include "cuda/SpatialRegularizer.h"
#include <array>
#include <map>
#include <vector>

namespace mplus
{
struct TissuePenalty
{
  double bending = 1.0;
  double rigidity = 1.0;
};

// Reference-space priors; dimensionless relative tissue strengths, not measured elastic moduli.
// External ADC/mechanics/pathology models can supply weightImage without changing the objective.
struct RegularizationSettings
{
  double bending = 0.0; // mm^2: mean squared physical displacement Hessian has units mm^-2
  double rigidity = 0.0; // dimensionless: ||F^T F - I||_F^2 / 4
  // One-sided penalty: folding * mean(max(0, (foldingJacobian - J) / foldingJacobian)^2) over the
  // sampled Jacobian determinants J. Zero wherever J >= foldingJacobian and finite for folded maps.
  // Applies everywhere, regardless of tissue weights; no guarantee between samples.
  double folding = 0.0;
  double foldingJacobian = 0.3;
  double sampleSpacingMM = 4.0;
  std::string weightImage, labelImage;
  std::map<short, TissuePenalty> labelWeights;
  bool Enabled() const { return bending != 0.0 || rigidity != 0.0 || folding != 0.0; }
  void Validate() const
  {
    const auto valid = [](double x) { return std::isfinite(x) && x >= 0; };
    if (!valid(bending) || !valid(rigidity) || !std::isfinite(sampleSpacingMM) || sampleSpacingMM <= 0)
      throw std::invalid_argument("regularization: finite nonnegative strengths and positive sample_spacing_mm required");
    if (!valid(folding) || !(foldingJacobian > 0.0 && foldingJacobian < 1.0))
      throw std::invalid_argument("regularization: finite nonnegative folding and folding_jacobian in (0, 1) required");
    for (const auto & kv : labelWeights)
      if (!valid(kv.second.bending) || !valid(kv.second.rigidity))
        throw std::invalid_argument("regularization.label_weights: finite nonnegative strengths required");
  }
};

// Deterministic reference-space quadrature. Derivatives of the cubic basis are analytic,
// including mixed second derivatives. Coordinates q follow the orthonormal grid axes D;
// G = D + du/dq = F D. Frobenius norms are invariant under this change of basis.
class BSplineRegularizer
{
public:
  using WeightImage = itk::Image<float, 3>;
  using LabelImage = itk::Image<short, 3>;
  using Parameters = BSplineTransform::ParametersType;
  using Derivative = itk::Array<double>;

  void SetCudaExecution(bool requested,bool automatic,cuda::Options options={})
  { m_CudaRequested=requested;m_CudaAutomatic=automatic;m_CudaOptions=options; }
  // CPU work units; results are reproducible for a fixed count.
  void SetThreads(unsigned int n) { m_Threads = std::max(1u, n); }
  std::string ExecutionDescription() const{return m_Execution;}
  cuda::Statistics CudaStatistics() const
  {
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda)return m_Cuda->Stats();
#endif
    return {};
  }
  void Initialize(const BSplineTransform * transform, const itk::ImageBase<3> * fixed,
                  const RegularizationSettings & settings, const WeightImage * weights = nullptr,
                  const LabelImage * labels = nullptr)
  {
    settings.Validate();
    m_Settings = settings;m_SampleCount=0;
    m_Execution="CPU spatial regularization";
#ifdef MPLUS_WITH_CUDA
    m_Cuda.reset();
#endif
    std::vector<cuda::RegularizationSample> packed;
    m_Samples.clear();
    m_Bending.clear();
    m_Transform = transform;
    if(transform){const auto size=transform->GetCoefficientImages()[0]->GetLargestPossibleRegion().GetSize();m_Row=size[0];m_Plane=size[0]*size[1];}
    if (!settings.Enabled()) return;
    if (!transform || !fixed) throw std::invalid_argument("regularization requires a B-spline and fixed domain");
    const auto direction = transform->GetTransformDomainDirection();
    for (unsigned int a=0;a<3;++a) for (unsigned int b=0;b<3;++b)
    {
      double dot=0; for (unsigned int c=0;c<3;++c) dot += direction[c][a]*direction[c][b];
      if (std::abs(dot-(a==b ? 1.0 : 0.0))>1e-8)
        throw std::invalid_argument("regularization requires orthonormal B-spline grid direction");
    }
    WeightImage::Pointer weightFile;
    LabelImage::Pointer labelFile;
    if (!settings.weightImage.empty())
    {
      if (weights) throw std::invalid_argument("regularization: give weight_image or in-memory weights, not both");
      weightFile = ReadImage<WeightImage>(settings.weightImage); weights = weightFile;
    }
    if (!settings.labelImage.empty())
    {
      if (labels) throw std::invalid_argument("regularization: give label_image or in-memory labels, not both");
      labelFile = ReadImage<LabelImage>(settings.labelImage); labels = labelFile;
    }
    if (!settings.labelWeights.empty() && !labels)
      throw std::invalid_argument("regularization.label_weights requires a fixed-space label image");
    if (weights)
      for (itk::ImageRegionConstIterator<WeightImage> it(weights, weights->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
        if (!std::isfinite(it.Get()) || it.Get() < 0)
          throw std::invalid_argument("regularization weight image must be finite and nonnegative");
    auto wi = itk::LinearInterpolateImageFunction<WeightImage, double>::New();
    auto li = itk::NearestNeighborInterpolateImageFunction<LabelImage, double>::New();
    if (weights) wi->SetInputImage(weights);
    if (labels) li->SetInputImage(labels);
    const auto region = fixed->GetLargestPossibleRegion();
    itk::Index<3> i;
    unsigned int stride[3];
    for (unsigned int a = 0; a < 3; ++a)
      stride[a] = std::max(1u, static_cast<unsigned int>(std::floor(settings.sampleSpacingMM / fixed->GetSpacing()[a])));
    for (i[2] = region.GetIndex()[2]; i[2] <= region.GetUpperIndex()[2]; i[2] += stride[2])
      for (i[1] = region.GetIndex()[1]; i[1] <= region.GetUpperIndex()[1]; i[1] += stride[1])
        for (i[0] = region.GetIndex()[0]; i[0] <= region.GetUpperIndex()[0]; i[0] += stride[0])
        {
          itk::Point<double, 3> x; fixed->TransformIndexToPhysicalPoint(i, x);
          double w = 1.0;
          if (weights)
          {
            if (!wi->IsInsideBuffer(x)) throw std::invalid_argument("regularization weight image does not cover fixed samples");
            w = wi->Evaluate(x);
          }
          TissuePenalty tissue;
          if (labels)
          {
            if (!li->IsInsideBuffer(x)) throw std::invalid_argument("regularization label image does not cover fixed samples");
            const auto it = settings.labelWeights.find(li->Evaluate(x));
            if (it != settings.labelWeights.end()) tissue = it->second;
          }
          Sample s; s.bending = settings.bending * w * tissue.bending;
          s.rigidity = settings.rigidity * w * tissue.rigidity;
          double coordinate[3];BuildBasis(x,s,m_CudaRequested?coordinate:nullptr);
          if(m_CudaRequested){cuda::RegularizationSample gpu;
            for(int d=0;d<3;++d)gpu.coordinate[d]=coordinate[d];
            if(s.base>std::size_t(std::numeric_limits<int>::max()))throw std::invalid_argument("CUDA regularization grid exceeds index range");
            gpu.base=s.base;gpu.bending=s.bending;gpu.rigidity=s.rigidity;packed.push_back(gpu);
          }
          m_Samples.push_back(std::move(s));
        }
    if (m_Samples.empty()) throw std::invalid_argument("regularization: empty sampling domain");
    m_SampleCount=m_Samples.size();
    if (!m_CudaRequested) BuildBendingMatrix(transform->GetNumberOfParametersPerDimension());
    if(m_CudaRequested)
    {
#ifdef MPLUS_WITH_CUDA
      try
      {
        cuda::RegularizationGrid grid;grid.coefficients=transform->GetNumberOfParametersPerDimension();
        if(m_Row>std::size_t(std::numeric_limits<int>::max()) || m_Plane>std::size_t(std::numeric_limits<int>::max()))throw std::invalid_argument("CUDA regularization dimensions exceed index range");
        grid.row=m_Row;grid.plane=m_Plane;
        const auto spacing=transform->GetCoefficientImages()[0]->GetSpacing();
        for(int a=0;a<3;++a){grid.spacing[a]=spacing[a];for(int d=0;d<3;++d)grid.direction[3*a+d]=direction[a][d];}
        m_Cuda=std::make_unique<cuda::SpatialRegularizer>(grid,packed,m_CudaOptions);
        m_CudaGradient.resize(transform->GetNumberOfParameters());m_CudaGrid=transform->GetFixedParameters();
        m_Execution="CUDA spatial bending / finite-strain rigidity / sparse transpose on "+m_Cuda->Stats().deviceName;
        if (settings.folding == 0.0) std::vector<Sample>().swap(m_Samples); // no duplicate CPU basis cache after successful setup
      }
      catch(const std::exception & e){m_Cuda.reset();if(!m_CudaAutomatic)throw;m_Execution=std::string("CPU spatial regularization (CUDA unavailable: ")+e.what()+")";}
#else
      if(!m_CudaAutomatic)throw std::invalid_argument("CUDA regularization requires MPLUS_ENABLE_CUDA=ON");
      m_Execution+=" (CPU-only build; CUDA unavailable)";
#endif
    }
    else if(m_CudaAutomatic)m_Execution+=" (auto/hybrid CPU; CUDA performance not accepted)";
  }

  // Adds to an existing objective/gradient; does not rescale the image metric derivative.
  double Evaluate(const Parameters & p, Derivative * derivative = nullptr) const
  {
    return EvaluatePriors(p, derivative) + EvaluateFolding(p, derivative);
  }
  // Folding part alone; the samples stay on the CPU for every backend.
  double EvaluateFolding(const Parameters & p, Derivative * derivative = nullptr) const
  {
    if (m_Settings.folding == 0.0) return 0.0;
    const std::size_t n = m_Transform->GetNumberOfParametersPerDimension();
    const auto d = m_Transform->GetTransformDomainDirection();
    const double orientation = vnl_det(d.GetVnlMatrix()) < 0 ? -1.0 : 1.0; // F = G D^T
    const double limit = m_Settings.foldingJacobian, scale = m_Settings.folding / m_Samples.size();
    const int threads = static_cast<int>(m_Threads);
    std::vector<std::vector<double>> partial(derivative ? threads : 0);
    double energy = 0.0;
#pragma omp parallel for schedule(static) num_threads(threads) reduction(+:energy)
    for (long long sample = 0; sample < static_cast<long long>(m_Samples.size()); ++sample)
    {
      const auto & s = m_Samples[sample];
      double g[3][3];
      for (unsigned int c = 0; c < 3; ++c)
      {
        double sum[3] = {};
        for (int k = 0; k < 4; ++k)
        {
          double plane[3] = {}; // d/dx, d/dy, value
          for (int j = 0; j < 4; ++j)
          {
            const double * q = p.data_block() + c*n + s.base + m_Row*j + m_Plane*k;
            const double value = s.b[0][0]*q[0] + s.b[0][1]*q[1] + s.b[0][2]*q[2] + s.b[0][3]*q[3];
            const double slope = s.db[0][0]*q[0] + s.db[0][1]*q[1] + s.db[0][2]*q[2] + s.db[0][3]*q[3];
            plane[0] += s.b[1][j]*slope; plane[1] += s.db[1][j]*value; plane[2] += s.b[1][j]*value;
          }
          sum[0] += s.b[2][k]*plane[0]; sum[1] += s.b[2][k]*plane[1]; sum[2] += s.db[2][k]*plane[2];
        }
        for (unsigned int a = 0; a < 3; ++a) g[c][a] = d[c][a] + sum[a];
      }
      double cofactor[3][3];
      for (unsigned int c = 0; c < 3; ++c)
        for (unsigned int a = 0; a < 3; ++a)
        {
          const unsigned int c1=(c+1)%3, c2=(c+2)%3, a1=(a+1)%3, a2=(a+2)%3;
          cofactor[c][a] = orientation*(g[c1][a1]*g[c2][a2] - g[c1][a2]*g[c2][a1]);
        }
      const double jacobian = g[0][0]*cofactor[0][0] + g[0][1]*cofactor[0][1] + g[0][2]*cofactor[0][2];
      if (jacobian >= limit) continue;
      const double violation = (limit - jacobian) / limit;
      energy += scale*violation*violation;
      if (!derivative) continue;
      auto & gradient = partial[ThreadIndex()];
      if (gradient.empty()) gradient.assign(p.Size(), 0.0);
      const double factor = -2.0*scale*violation/limit;
      for (int k = 0; k < 4; ++k) for (int j = 0; j < 4; ++j) for (int i = 0; i < 4; ++i)
      {
        const double first[3] = { s.db[0][i]*s.b[1][j]*s.b[2][k], s.b[0][i]*s.db[1][j]*s.b[2][k], s.b[0][i]*s.b[1][j]*s.db[2][k] };
        for (unsigned int c = 0; c < 3; ++c)
          gradient[c*n + s.base + i + m_Row*j + m_Plane*k] +=
            factor*(cofactor[c][0]*first[0] + cofactor[c][1]*first[1] + cofactor[c][2]*first[2]);
      }
    }
    for (const auto & part : partial)
      for (std::size_t i = 0; i < part.size(); ++i) (*derivative)[i] += part[i];
    return energy;
  }
  double EvaluatePriors(const Parameters & p, Derivative * derivative = nullptr) const
  {
    if (!m_Settings.Enabled()) return 0.0;
    const std::size_t n = m_Transform->GetNumberOfParametersPerDimension();
    if (p.Size() != 3*n) throw std::invalid_argument("regularization parameter count mismatch");
    if (derivative && derivative->Size() != p.Size()) throw std::invalid_argument("regularization derivative size mismatch");
#ifdef MPLUS_WITH_CUDA
    if(m_Cuda)
    {
      if(m_CudaGrid!=m_Transform->GetFixedParameters())throw std::invalid_argument("CUDA regularization grid changed; reinitialize");
      std::unique_lock<std::mutex> lock(m_CudaMutex,std::try_to_lock);
      if(!lock.owns_lock())throw std::runtime_error("CUDA regularization context used concurrently");
      const double energy=m_Cuda->Evaluate(p.data_block(),derivative?m_CudaGradient.data():nullptr);
      if(derivative)for(unsigned int i=0;i<p.Size();++i)(*derivative)[i]+=m_CudaGradient[i];
      return energy;
    }
#endif
    if (m_Settings.bending == 0.0 && m_Settings.rigidity == 0.0) return 0.0;
    if (!m_Bending.empty()) return EvaluateBendingMatrix(p, derivative, n);
    double energy = 0.0;
    const double scale = 1.0 / m_Samples.size();
    const auto d = m_Transform->GetTransformDomainDirection();
    const int threads = static_cast<int>(m_Threads);
    std::vector<std::vector<double>> partial(derivative ? threads : 0, std::vector<double>(derivative ? p.Size() : 0, 0.0));
#pragma omp parallel for schedule(static) num_threads(threads) reduction(+:energy)
    for (long long sample = 0; sample < static_cast<long long>(m_Samples.size()); ++sample)
    {
      const auto & s = m_Samples[sample];
      const auto basis=ExpandBasis(s);
      double g[3][3], h[3][3][3] = {}, strain[3][3] = {}, stress[3][3] = {};
      for (unsigned int c=0; c<3; ++c)
        for (unsigned int a=0; a<3; ++a) g[c][a] = d[c][a];
      for (const auto & b : basis)
        for (unsigned int c=0; c<3; ++c)
          for (unsigned int a=0; a<3; ++a)
          {
            g[c][a] += p[c*n+b.index] * b.first[a];
            for (unsigned int z=0; z<3; ++z) h[c][a][z] += p[c*n+b.index] * b.second[3*a+z];
          }
      for (unsigned int a=0; a<3; ++a)
        for (unsigned int z=0; z<3; ++z)
        {
          strain[a][z] = a==z ? -1.0 : 0.0;
          for (unsigned int c=0; c<3; ++c) strain[a][z] += g[c][a]*g[c][z];
          energy += scale * s.rigidity * strain[a][z]*strain[a][z] / 4.0;
          for (unsigned int c=0; c<3; ++c) energy += scale * s.bending * h[c][a][z]*h[c][a][z];
        }
      if (!derivative) continue;
      for (unsigned int c=0; c<3; ++c)
        for (unsigned int a=0; a<3; ++a)
          for (unsigned int z=0; z<3; ++z) stress[c][a] += g[c][z]*strain[z][a];
      for (const auto & b : basis)
        for (unsigned int c=0; c<3; ++c)
        {
          double v=0;
          for (unsigned int a=0; a<3; ++a)
          {
            v += s.rigidity * stress[c][a] * b.first[a];
            for (unsigned int z=0; z<3; ++z) v += 2*s.bending*h[c][a][z]*b.second[3*a+z];
          }
          partial[ThreadIndex()][c*n+b.index] += scale*v;
        }
    }
    for (const auto & part : partial)
      for (std::size_t i = 0; i < part.size(); ++i) (*derivative)[i] += part[i];
    return energy;
  }
  std::size_t Samples() const { return m_SampleCount; }
  std::size_t CachedBytes() const { return m_Samples.capacity()*sizeof(Sample)+m_Bending.capacity()*sizeof(double); }
  bool UsesBendingMatrix() const { return !m_Bending.empty(); }
private:
  static int ThreadIndex()
  {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
  }
  // Bending is quadratic in the coefficients: R = sum_c p_c^T K p_c with a fixed K whose rows
  // couple the 7^3 neighbouring control points. K replaces the quadrature samples exactly
  // (up to rounding) when no rigidity term is active and it needs no more memory than they do.
  static constexpr std::size_t kNeighbours = 343;
  void BuildBendingMatrix(std::size_t n)
  {
    if (m_Settings.bending == 0.0 || kNeighbours*n*sizeof(double) > m_Samples.size()*sizeof(Sample)) return;
    for (const auto & s : m_Samples) if (s.rigidity != 0.0) return;
    const int threads = static_cast<int>(m_Threads);
    std::vector<std::vector<double>> partial(threads, std::vector<double>(kNeighbours*n, 0.0));
    const double scale = 1.0 / m_Samples.size();
#pragma omp parallel for schedule(static) num_threads(threads)
    for (long long sample = 0; sample < static_cast<long long>(m_Samples.size()); ++sample)
    {
      const auto & s = m_Samples[sample];
      if (s.bending == 0.0) continue;
      auto & k = partial[ThreadIndex()];
      const auto basis = ExpandBasis(s);
      double h[64][6]; // unique Hessian entries; mixed ones count twice
      const double mixed = std::sqrt(2.0);
      for (int i=0; i<64; ++i)
      {
        const auto & b = basis[i].second;
        h[i][0]=b[0]; h[i][1]=b[4]; h[i][2]=b[8]; h[i][3]=mixed*b[1]; h[i][4]=mixed*b[2]; h[i][5]=mixed*b[5];
      }
      const double w = scale*s.bending;
      for (int i=0; i<64; ++i)
        for (int j=i; j<64; ++j)
        {
          double v = 0.0;
          for (int e=0; e<6; ++e) v += h[i][e]*h[j][e];
          const int offset = (j%4-i%4) + 7*((j/4)%4-(i/4)%4) + 49*(j/16-i/16);
          k[kNeighbours*basis[i].index+171+offset] += w*v;
          if (j != i) k[kNeighbours*basis[j].index+171-offset] += w*v;
        }
    }
    m_Bending = std::move(partial[0]);
    for (int t=1; t<threads; ++t)
      for (std::size_t i=0; i<m_Bending.size(); ++i) m_Bending[i] += partial[t][i];
    if (m_Settings.folding == 0.0) std::vector<Sample>().swap(m_Samples);
  }
  double EvaluateBendingMatrix(const Parameters & p, Derivative * derivative, std::size_t n) const
  {
    const long nx = m_Row, ny = m_Plane/m_Row, nz = n/m_Plane;
    const int threads = static_cast<int>(m_Threads);
    double energy = 0.0;
#pragma omp parallel for schedule(static) num_threads(threads) reduction(+:energy)
    for (long long row = 0; row < static_cast<long long>(n); ++row)
    {
      const long x = row%nx, y = (row/nx)%ny, z = row/(nx*ny);
      const double * k = &m_Bending[kNeighbours*row];
      double product[3] = {};
      for (long dz=std::max(-3L,-z); dz<=std::min(3L,nz-1-z); ++dz)
        for (long dy=std::max(-3L,-y); dy<=std::min(3L,ny-1-y); ++dy)
          for (long dx=std::max(-3L,-x); dx<=std::min(3L,nx-1-x); ++dx)
          {
            const double value = k[171+dx+7*dy+49*dz];
            const std::size_t j = row+dx+nx*(dy+ny*dz);
            for (unsigned int c=0; c<3; ++c) product[c] += value*p[c*n+j];
          }
      for (unsigned int c=0; c<3; ++c)
      {
        energy += p[c*n+row]*product[c];
        if (derivative) (*derivative)[c*n+row] += 2.0*product[c];
      }
    }
    return energy;
  }
  struct Basis { std::size_t index; std::array<double,3> first; std::array<double,9> second; };
  struct Sample
  {
    double bending,rigidity;
    std::size_t base;
    double b[3][4],db[3][4],ddb[3][4];
  };
  void BuildBasis(const itk::Point<double,3> & x, Sample & sample,double * coordinate=nullptr) const
  {
    const auto image = m_Transform->GetCoefficientImages()[0];
    itk::ContinuousIndex<double,3> q;
    image->TransformPhysicalPointToContinuousIndex(x,q);
    const auto size = image->GetLargestPossibleRegion().GetSize();
    const auto spacing = image->GetSpacing();
    int start[3]; double b[3][4], db[3][4], ddb[3][4];
    for (unsigned int a=0; a<3; ++a)
    {
      start[a] = static_cast<int>(std::floor(q[a]))-1;
      if (start[a]<0 || start[a]+3>=static_cast<int>(size[a]))
        throw std::invalid_argument("regularization samples outside B-spline support; increase grid margin/border_knots");
      if(coordinate)coordinate[a]=q[a]-start[a];
      for (int j=0; j<4; ++j)
      {
        const double t=q[a]-start[a]-j, r=std::abs(t), sign=t<0 ? -1 : 1;
        b[a][j] = r<1 ? (4-6*r*r+3*r*r*r)/6 : r<2 ? std::pow(2-r,3)/6 : 0;
        db[a][j] = (r<1 ? sign*(-2*r+1.5*r*r) : r<2 ? -sign*0.5*(2-r)*(2-r) : 0)/spacing[a];
        ddb[a][j] = (r<1 ? -2+3*r : r<2 ? 2-r : 0)/(spacing[a]*spacing[a]);
      }
    }
    sample.base=start[0]+size[0]*(start[1]+size[1]*start[2]);
    for(int a=0;a<3;++a)for(int j=0;j<4;++j){sample.b[a][j]=b[a][j];sample.db[a][j]=db[a][j];sample.ddb[a][j]=ddb[a][j];}
  }
  std::array<Basis,64> ExpandBasis(const Sample & sample) const
  {
    std::array<Basis,64> result;
    const auto & b=sample.b;const auto & db=sample.db;const auto & ddb=sample.ddb;
    unsigned int count=0;
    for (int k=0; k<4; ++k) for (int j=0; j<4; ++j) for (int i=0; i<4; ++i)
    {
      int v[3]={i,j,k}; Basis basis{};
      basis.index = sample.base+i+m_Row*j+m_Plane*k;
      for (unsigned int a=0; a<3; ++a)
      {
        basis.first[a]=1;
        for (unsigned int c=0;c<3;++c) basis.first[a] *= c==a ? db[c][v[c]] : b[c][v[c]];
        for (unsigned int z=0;z<3;++z)
        {
          double value=1;
          for (unsigned int c=0;c<3;++c)
            value *= c==a && c==z ? ddb[c][v[c]] : (c==a || c==z) ? db[c][v[c]] : b[c][v[c]];
          basis.second[3*a+z]=value;
        }
      }
      result[count++]=basis;
    }
    return result;
  }
  RegularizationSettings m_Settings;
  BSplineTransform::ConstPointer m_Transform;
  std::vector<Sample> m_Samples;
  std::vector<double> m_Bending; // rows of K, kNeighbours entries each
  unsigned int m_Threads = 1;
  std::size_t m_Row=0,m_Plane=0,m_SampleCount=0;
  bool m_CudaRequested=false,m_CudaAutomatic=false;
  cuda::Options m_CudaOptions;
  std::string m_Execution="CPU spatial regularization";
#ifdef MPLUS_WITH_CUDA
  std::unique_ptr<cuda::SpatialRegularizer> m_Cuda;
  mutable std::vector<double> m_CudaGradient;
  mutable std::mutex m_CudaMutex;
  BSplineTransform::FixedParametersType m_CudaGrid;
#endif
};

// Adapter keeps the existing combined image metric and independent metric weights intact.
template<class TImage>
class RegularizedMetric : public itk::Mplus<TImage,TImage>
{
public:
  using Self = RegularizedMetric;
  using Superclass = itk::Mplus<TImage,TImage>;
  using Pointer = itk::SmartPointer<Self>;
  itkNewMacro(Self);
  using typename Superclass::ParametersType;
  using typename Superclass::DerivativeType;
  using typename Superclass::MeasureType;
  BSplineRegularizer regularizer;
  void SetSpatialContributions(const itk::Image<float,3> * mask,const itk::Image<float,3> * weights,const itk::Image<float,3> * moving){physicalMask=mask;physicalWeights=weights;physicalMovingMask=moving;}
  void AddChannel(const std::string & name,double weight,Self * child){if(balance.enabled&&compositionReady&&!composition.weights.empty())throw std::invalid_argument("cannot add channels after balancing calibration");if(this->GetMetricDiagnostics())child->SetMetricDiagnostics(true);channels.push_back({name,weight,child});compositionReady=false;}
  void SetPhysicalSettings(const std::vector<PhysicalMetricSettings> & settings){physicalSettings.clear();for(const auto & s:settings)if(s.Enabled())physicalSettings.push_back(s);}
  void SetSoftDice(const SoftDiceSettings & s,unsigned int threads){diceSettings=s;dice.SetThreads(threads);}
  const SoftDiceMetric & GetSoftDice() const {return dice;}
  void SetLandmarkUpstream(const TransformType * t){landmarkUpstream=t;}
  void SetPhysicalMovingImage(const TImage * image,const TransformType * t){physicalSource=image;imageUpstream=t;}
  void SetSpatialDerivativeConsistency(bool enabled){consistentSpatialDerivatives=enabled;}
  void SetMetricBalancing(const MetricBalancing & options){options.Validate();ResetCompositionWeights();balance=options;compositionReady=false;}
  void SetCompositionAnchor(const ParametersType & p){if(balance.enabled){if(compositionReady&&!composition.weights.empty())throw std::invalid_argument("composition weights already frozen");anchor=p;compositionReady=false;}for(auto & c:channels)c.metric->SetCompositionAnchor(p);}
  const CompositionReport & GetCachedCompositionReport() const {return composition;}
  const CompositionReport & GetCompositionReport() const {EnsureComposition();if(balance.enabled||this->GetMetricDiagnostics())UpdateCompositionDiagnostics();return composition;}
  void Initialize() override
  {
    ResetCompositionWeights();if(balance.enabled)anchor=this->GetTransform()->GetParameters();else anchor.SetSize(0);compositionReady=true;physical.clear();componentGradients.clear();this->m_ComponentDiagnosticGradients.clear();Superclass::Initialize();if(balance.enabled)this->m_Transform->SetParameters(anchor);compositionReady=false;composition={};if(consistentSpatialDerivatives&&this->GetNormalizedCorrelationMetric())this->GetNormalizedCorrelationMetric()->SetMovingImageMask(this->GetMovingImageMask());physical.clear();for(const auto & s:physicalSettings)if(s.Enabled()){physical.emplace_back();physical.back().Initialize(this->GetFixedImage(),physicalSource?physicalSource.GetPointer():this->GetMovingImage(),s,physicalMask,physicalWeights,physicalMovingMask,this->GetComputeOverlap()?this->GetOverlapPaddingMM():0,this->m_Transform,this->GetNumberOfThreads(),this->GetFixedImageMask(),this->GetMovingImageMask());physical.back().SetLandmarkUpstream(landmarkUpstream);physical.back().SetImageUpstream(imageUpstream);}
    dice.Initialize(this->GetFixedLabelMap(),this->GetMovingLabelMap(),this->m_Transform,diceSettings);
  }
  std::string GetExecutionDescription() const
  {auto out=Superclass::GetExecutionDescription();if(this->m_Rho!=0||this->m_RhoDerivative!=0)out+="; GD minimizes negative ITK similarity; full-grid central differences cost 2P+1 image evaluations per value/gradient";if(dice.Active())out+="; CPU soft Dice ("+std::to_string(dice.Labels())+" labels, "+std::to_string(dice.Samples())+" samples)";for(const auto & s:physicalSettings)if(s.Enabled())out+="; CPU "+s.kind+(s.kind=="ants_nc"||s.kind=="joint_histogram_mi"?" (ITK v4; CUDA unsupported)":" (physical sparse derivatives; CUDA unsupported)");for(const auto & c:channels)out+="; channel "+c.name+": "+c.metric->GetExecutionDescription();return out;}
  cuda::Statistics GetCudaStatistics() const
  {
    auto total=Superclass::GetCudaStatistics();bool found=total.device>=0;
    for(const auto & c:channels){const auto s=c.metric->GetCudaStatistics();if(s.device<0)continue;if(!found){total=s;found=true;continue;}
      total.peakOwnedBytes+=s.peakOwnedBytes;total.uploadedBytes+=s.uploadedBytes;total.downloadedBytes+=s.downloadedBytes;total.allocations+=s.allocations;total.evaluations+=s.evaluations;total.uploadMS+=s.uploadMS;total.computeMS+=s.computeMS;total.downloadMS+=s.downloadMS;if(total.device!=s.device){total.device=-2;total.deviceName="multiple CUDA devices";total.totalDeviceBytes=0;total.freeDeviceBytesAtInitialization=0;total.computeMajor=0;total.computeMinor=0;}}
    return total;
  }
  double ChannelValue(const ParametersType & p,DerivativeType * gradient=nullptr) const
  {double value=0;for(const auto & c:channels){double term;if(gradient){DerivativeType g;c.metric->GetValueAndDerivative(p,term,g);double norm=0;for(unsigned i=0;i<g.Size();++i){(*gradient)[i]+=c.weight*g[i];norm+=g[i]*g[i];}if(this->GetMetricDiagnostics()){this->AddMetricDiagnostic("channel/"+c.name,c.weight*term,std::sqrt(norm),c.weight*std::sqrt(norm));for(const auto & child:c.metric->componentGradients){auto vector=child.second;for(auto & x:vector)x*=c.weight;componentGradients["channel/"+c.name+"/"+child.first]=vector;}}}else term=c.metric->GetValue(p);value+=c.weight*term;}return value;}
  double PhysicalValue(const ParametersType & p,DerivativeType * g=nullptr) const
  {if(physical.empty())return 0;this->m_Transform->SetParameters(p);double value=0;for(unsigned i=0;i<physical.size();++i){const auto before=(g&&this->GetMetricDiagnostics())?*g:DerivativeType{};double term=physical[i].Evaluate(this->m_Transform,g);value+=term;if(g&&this->GetMetricDiagnostics()){double norm=0;for(unsigned j=0;j<g->Size();++j)norm+=std::pow((*g)[j]-before[j],2);double rawNorm;if(physicalSettings[i].derivative!=0)rawNorm=std::sqrt(norm)/physicalSettings[i].derivative;else{DerivativeType raw(g->Size());raw.Fill(0);physical[i].Evaluate(this->m_Transform,&raw,true);double n=0;for(auto v:raw)n+=v*v;rawNorm=std::sqrt(n);}this->AddMetricDiagnostic(physicalSettings[i].kind,term,rawNorm,std::sqrt(norm));auto component=*g;for(unsigned j=0;j<g->Size();++j)component[j]-=before[j];componentGradients[physicalSettings[i].kind]=component;}}return value;}
  // Like the regularizer, Dice keeps its configured weight under metric balancing.
  double DiceValue(const ParametersType & p,DerivativeType * g=nullptr) const
  {
    if(!dice.Active())return 0;
    this->m_Transform->SetParameters(p);
    if(!g||!this->GetMetricDiagnostics())return dice.Evaluate(this->m_Transform,g);
    DerivativeType component(g->Size());component.Fill(0);
    const double value=dice.Evaluate(this->m_Transform,&component);
    for(unsigned i=0;i<g->Size();++i)(*g)[i]+=component[i];
    this->AddMetricDiagnostic("dice",value,Norm(component)/diceSettings.weight,Norm(component));componentGradients["dice"]=component;
    return value;
  }
  bool cacheAcceptedGradient=false;
  mutable ParametersType acceptedGradientParameters;
  mutable DerivativeType acceptedGradient;
  void CacheAcceptedGradient(const ParametersType & p,const DerivativeType & g)const{if(cacheAcceptedGradient){acceptedGradientParameters=p;acceptedGradient=g;}}
  template<class Scales> double CachedScaledGradient(const ParametersType & p,const Scales & scales)const{
    if(!cacheAcceptedGradient||acceptedGradientParameters!=p||acceptedGradient.Size()!=p.Size())return NAN;
    double sum=0;for(unsigned i=0;i<p.Size();++i){const double scale=scales.Size()==p.Size()?scales[i]:1.;if(!std::isfinite(scale)||scale<=0)return NAN;sum+=std::pow(acceptedGradient[i]/scale,2);}return std::sqrt(sum);
  }
  MeasureType GetValue(const ParametersType & p) const override
  { MetricBudgetScope budgetScope;EnsureComposition();return Superclass::GetValue(p) + regularizer.Evaluate(p)+PhysicalValue(p)+DiceValue(p)+ChannelValue(p); }
  void GetDerivative(const ParametersType & p, DerivativeType & g) const override
  { MetricBudgetScope budgetScope;if(this->GetMetricDiagnostics()){MeasureType v;GetValueAndDerivative(p,v,g);return;}EnsureComposition();Superclass::GetDerivative(p,g); regularizer.Evaluate(p,&g);PhysicalValue(p,&g);DiceValue(p,&g);ChannelValue(p,&g);CacheAcceptedGradient(p,g); }
  void GetValueAndDerivative(const ParametersType & p, MeasureType & v, DerivativeType & g) const override
  {
    MetricBudgetScope budgetScope;EnsureComposition();Superclass::GetValueAndDerivative(p,v,g);if(this->GetMetricDiagnostics())componentGradients=this->GetComponentDiagnosticGradients();v+=PhysicalValue(p,&g)+DiceValue(p,&g)+ChannelValue(p,&g);
    if(!this->GetMetricDiagnostics()){v+=regularizer.Evaluate(p,&g);CacheAcceptedGradient(p,g);return;}
    const auto imageGradient=g;const double value=regularizer.Evaluate(p,&g);v+=value;
    double norm=0;for(unsigned int i=0;i<g.Size();++i){const double delta=g[i]-imageGradient[i];norm+=delta*delta;}
    this->AddMetricDiagnostic("regularization",value,std::sqrt(norm),std::sqrt(norm));auto prior=g;for(unsigned i=0;i<g.Size();++i)prior[i]-=imageGradient[i];componentGradients["regularization"]=prior;UpdateCompositionDiagnostics();CacheAcceptedGradient(p,g);
  }
protected:
  void GetNCValueAndDerivative(const ParametersType & p,MeasureType & v,DerivativeType & g) const override
  {if(!consistentSpatialDerivatives){Superclass::GetNCValueAndDerivative(p,v,g);return;}v=this->GetNormalizedCorrelationMetric()->GetValue(p);GetNCDerivative(p,g);}
  void GetNCDerivative(const ParametersType & p,DerivativeType & g) const override
  {
    if(!consistentSpatialDerivatives){Superclass::GetNCDerivative(p,g);return;}auto * nc=this->GetNormalizedCorrelationMetric();auto * interpolator=dynamic_cast<const itk::LinearInterpolateImageFunction<TImage,double> *>(nc->GetInterpolator());if(!interpolator)throw std::invalid_argument("consistent NC derivatives require linear interpolation");this->m_Transform->SetParameters(p);g.SetSize(p.Size());g.Fill(0);double ff=0,mm=0,fm=0,sf=0,sm=0,n=0;
    auto sample=[&](const auto & it,auto & fixedPoint,auto & mapped){this->GetFixedImage()->TransformIndexToPhysicalPoint(it.GetIndex(),fixedPoint);if(nc->GetFixedImageMask()&&!nc->GetFixedImageMask()->IsInsideInWorldSpace(fixedPoint))return false;mapped=this->m_Transform->TransformPoint(fixedPoint);return (!nc->GetMovingImageMask()||nc->GetMovingImageMask()->IsInsideInWorldSpace(mapped))&&interpolator->IsInsideBuffer(mapped);};
    for(itk::ImageRegionConstIteratorWithIndex<TImage> it(this->GetFixedImage(),nc->GetFixedImageRegion());!it.IsAtEnd();++it){itk::Point<double,3> x,y;if(!sample(it,x,y))continue;double f=it.Get(),m=interpolator->Evaluate(y);ff+=f*f;mm+=m*m;fm+=f*m;sf+=f;sm+=m;++n;}if(n==0)return;double meanF=0,meanM=0;if(nc->GetSubtractMean()){meanF=sf/n;meanM=sm/n;ff-=sf*sf/n;mm-=sm*sm/n;fm-=sf*sm/n;}if(ff<=0||mm<=0)return;const double denominator=std::sqrt(ff*mm);
    for(itk::ImageRegionConstIteratorWithIndex<TImage> it(this->GetFixedImage(),nc->GetFixedImageRegion());!it.IsAtEnd();++it){itk::Point<double,3> x,y;if(!sample(it,x,y))continue;physical_metric_detail::Pixel pixel;if(!physical_metric_detail::SampleClamped(this->GetMovingImage(),y,pixel))throw std::runtime_error("NC interpolation support mismatch");double force=-((it.Get()-meanF)-(fm/mm)*(pixel.value-meanM))/denominator;physical_metric_detail::Scatter(this->m_Transform,x,pixel.gradient*force,g);}
  }
  itk::CovariantVector<double,TImage::ImageDimension> LabelSpatialGradient(typename Superclass::LabelPixelType label,const typename Superclass::OutputPointType & point) const override
  {if(!consistentSpatialDerivatives)return Superclass::LabelSpatialGradient(label,point);physical_metric_detail::Pixel p;if(!physical_metric_detail::SampleClamped(this->GetMovingDistanceImage(label).GetPointer(),point,p))throw std::runtime_error("label interpolation support mismatch");itk::CovariantVector<double,TImage::ImageDimension> out;for(unsigned i=0;i<TImage::ImageDimension;++i)out[i]=p.gradient[i];return out;}

private:
  struct LegacyWeight{const char * name;double * value;double * derivative;};
  std::vector<LegacyWeight> LegacyWeights()
  {return {{"MI",&this->m_Alpha,&this->m_AlphaDerivative},{"NGF",&this->m_Lambda,&this->m_LambdaDerivative},{"MSE",&this->m_Nu,&this->m_NuDerivative},{"GD",&this->m_Rho,&this->m_RhoDerivative},{"NC",&this->m_Yota,&this->m_YotaDerivative},{"NMI",&this->m_Sigma,&this->m_SigmaDerivative},{"Label",&this->m_LabelKappa,&this->m_LabelKappaDerivative}};}
  static double Norm(const DerivativeType & g){double n=0;for(auto v:g)n+=v*v;return std::sqrt(n);}
  void CheckConservativeWeights()
  {
    if(this->m_DerivativeMode!=0)throw std::invalid_argument("fixed balancing requires weighted_sum in every channel");
    for(auto w:LegacyWeights())if(*w.value!=*w.derivative)throw std::invalid_argument("fixed balancing requires matching value/gradient weights");
    for(const auto & p:physicalSettings)if(p.weight!=p.derivative)throw std::invalid_argument("fixed balancing requires matching physical weights");
    for(auto & c:channels)c.metric->CheckConservativeWeights();
  }
  void ResetCompositionWeights()
  {
    if(!balance.enabled){composition={};return;}
    for(auto w:LegacyWeights()){auto it=composition.weights.find(w.name);if(it!=composition.weights.end()){*w.value/=it->second.factor;*w.derivative/=it->second.factor;}}
    for(auto & p:physicalSettings){auto it=composition.weights.find(p.kind);if(it!=composition.weights.end()){p.weight/=it->second.factor;p.derivative/=it->second.factor;}}
    for(auto & c:channels){auto it=composition.weights.find("channel/"+c.name);if(it!=composition.weights.end())c.weight/=it->second.factor;}
    composition={};
  }
  void EnsureComposition() const
  {
    if(compositionReady)return;auto * self=const_cast<Self *>(this);
    if(!balance.enabled){self->compositionReady=true;return;}
    self->CheckConservativeWeights();self->compositionReady=true;
    struct Term{std::string name;double norm;std::function<void(double)> apply;};std::vector<Term> terms;
    try{
      double value;DerivativeType gradient;self->Superclass::GetValueAndDerivative(anchor,value,gradient);
      for(auto w:self->LegacyWeights())if(*w.value!=0||*w.derivative!=0){auto it=this->m_LastDerivativeStats.find(w.name);double n=it==this->m_LastDerivativeStats.end()?0:it->second.norm*std::abs(*w.derivative);terms.push_back({w.name,n,[w](double f){*w.value*=f;*w.derivative*=f;}});}
      self->m_Transform->SetParameters(anchor);
      for(unsigned i=0;i<physical.size();++i){DerivativeType g(anchor.Size());g.Fill(0);physical[i].Evaluate(this->m_Transform,&g);terms.push_back({physicalSettings[i].kind,Norm(g),[self,i](double f){self->physical[i].ScaleWeights(f);self->physicalSettings[i].weight*=f;self->physicalSettings[i].derivative*=f;}});}
      for(unsigned i=0;i<channels.size();++i){double v;DerivativeType g;channels[i].metric->GetValueAndDerivative(anchor,v,g);terms.push_back({"channel/"+channels[i].name,std::abs(channels[i].weight)*Norm(g),[self,i](double f){self->channels[i].weight*=f;}});}
      std::vector<double> norms;for(const auto & term:terms)if(std::isfinite(term.norm)&&term.norm>balance.normFloor)norms.push_back(term.norm);std::sort(norms.begin(),norms.end());const double target=norms.empty()?1:norms[norms.size()/2];
      for(const auto & term:terms)if(!std::isfinite(term.norm))throw std::runtime_error("balancing encountered nonfinite gradient");
      for(auto & term:terms){const bool zero=term.norm<=balance.normFloor;const double f=zero?1:std::clamp(target/term.norm,balance.minimumFactor,balance.maximumFactor);term.apply(f);self->composition.weights[term.name]={0,0,f,term.norm,zero};}
      self->m_Transform->SetParameters(anchor);
    }catch(...){self->compositionReady=false;self->m_Transform->SetParameters(anchor);throw;}
  }
  void UpdateCompositionDiagnostics() const
  {
    auto * self=const_cast<Self *>(this);
    composition.strategy=Name(static_cast<DerivativeComposition>(this->m_DerivativeMode));composition.balanced=balance.enabled;
    const std::map<std::string,double> legacyScales={{"MI",this->m_ScaleMA},{"NGF",this->m_ScaleNGF},{"MSE",this->m_ScaleMSE},{"GD",this->m_ScaleGD},{"NC",this->m_ScaleNC},{"NMI",this->m_ScaleNMI},{"Label",this->m_ScaleLabel}};
    for(auto w:self->LegacyWeights())if(*w.value!=0||*w.derivative!=0){auto & r=composition.weights[w.name];r.value=*w.value;r.derivative=*w.derivative;if(this->m_DerivativeMode==2){r.factor=legacyScales.at(w.name);r.value*=r.factor;r.derivative*=r.factor;}else if(this->m_DerivativeMode==1){auto raw=this->m_LastDerivativeStats.find(w.name),effective=this->m_LastWeightedDerivativeStats.find(w.name);if(raw!=this->m_LastDerivativeStats.end()&&effective!=this->m_LastWeightedDerivativeStats.end()&&raw->second.norm>balance.normFloor)r.derivative=std::copysign(effective->second.norm/raw->second.norm,*w.derivative);}}
    for(const auto & p:physicalSettings){auto & r=composition.weights[p.kind];r.value=p.weight;r.derivative=p.derivative;}
    for(const auto & c:channels){auto & r=composition.weights["channel/"+c.name];r.value=c.weight;r.derivative=c.weight;for(const auto & child:c.metric->GetCompositionReport().weights){auto w=child.second;w.value*=c.weight;w.derivative*=c.weight;composition.weights["channel/"+c.name+"/"+child.first]=w;}}
    composition.weights["regularization"].value=composition.weights["regularization"].derivative=1;
    if(dice.Active()){auto & r=composition.weights["dice"];r.value=r.derivative=diceSettings.weight;}
    composition.cosines.clear();for(auto a=componentGradients.begin();a!=componentGradients.end();++a)for(auto b=std::next(a);b!=componentGradients.end();++b){double n=Norm(a->second)*Norm(b->second),dot=0;for(unsigned i=0;i<a->second.Size();++i)dot+=a->second[i]*b->second[i];GradientCosine c;c.defined=std::isfinite(n)&&std::isfinite(dot)&&n>balance.normFloor*balance.normFloor;if(c.defined)c.value=std::clamp(dot/n,-1.,1.);composition.cosines[a->first+" / "+b->first]=c;}
  }
  SoftDiceSettings diceSettings;SoftDiceMetric dice;
  bool consistentSpatialDerivatives=false;MetricBalancing balance;ParametersType anchor;mutable bool compositionReady=false;mutable CompositionReport composition;mutable std::map<std::string,DerivativeType> componentGradients;

private:
  struct Channel {std::string name;double weight;typename Self::Pointer metric;};std::vector<Channel> channels;
  itk::Image<float,3>::ConstPointer physicalMask,physicalWeights,physicalMovingMask;
  std::vector<PhysicalMetricSettings> physicalSettings;std::vector<PhysicalMetric<TImage>> physical;typename TImage::ConstPointer physicalSource;TransformType::ConstPointer landmarkUpstream,imageUpstream;
protected:
  RegularizedMetric() = default;
};
} // namespace mplus
