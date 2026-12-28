#pragma once

// B-spline initialization: least-squares fitting of B-spline coefficients to an existing
// deformation (any ITK transform, a dense displacement field or landmark pairs).
//
// The fit minimises sum_i |u_B(x_i) - u_i|^2 + lambda |c|^2 over the coefficients c, where
// u_B(x) = sum_k phi_k(x) c_k uses the target transform's own cubic basis and u_i = T(x_i) - x_i.
// Sampled displacements are never copied onto control points.

#include "mplus/Outputs.h"
#include "mplus/ExecutionBudget.h"
#include "mplus/Transforms.h"
#include "mplus/TransformOps.h"

#include "itkDisplacementFieldTransform.h"
#include "itkLandmarkBasedTransformInitializer.h"
#include "vnl/algo/vnl_svd.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace mplus
{

// How a B-spline stage uses the transforms found before it (previous stages or the initial transform).
enum class BSplineInit
{
  Residual,   // keep upstream transforms; optimise a new B-spline composed after them, from identity
  Refine,     // fit upstream B-splines/deformations into this grid (linear part kept), optimise from it
  Approximate // fit the whole upstream transform into this grid (replaces it), optimise from it
};

using PointType = itk::Point<double, 3>;
using VectorType = itk::Vector<double, 3>;

struct FitReport
{
  std::size_t samples = 0;
  unsigned int iterations = 0; // conjugate-gradient iterations (max over x, y, z)
  double rmsErrorMM = 0.0;     // residual |u_B(x_i) - u_i| over the samples
  double maxErrorMM = 0.0;
};

namespace detail
{
// Centred cubic B-spline.
inline double Cubic(double x)
{
  x = std::abs(x);
  if (x < 1.0)
    return (4.0 - 6.0 * x * x + 3.0 * x * x * x) / 6.0;
  if (x < 2.0)
    return (2.0 - x) * (2.0 - x) * (2.0 - x) / 6.0;
  return 0.0;
}

inline bool IsGlobal(const TransformType * t)
{
  if (const auto * c = dynamic_cast<const itk::CompositeTransform<double, 3> *>(t))
  {
    for (unsigned int i = 0; i < c->GetNumberOfTransforms(); ++i)
      if (!IsGlobal(c->GetNthTransformConstPointer(i)))
        return false;
    return true;
  }
  return dynamic_cast<const LinearTransform *>(t) || dynamic_cast<const BSplineTransform *>(t);
}

inline FitReport Residual(const BSplineTransform * bspline, const std::vector<PointType> & points,
                          const std::vector<VectorType> & u)
{
  FitReport r;
  r.samples = points.size();
  double sum = 0.0;
  for (std::size_t i = 0; i < points.size(); ++i)
  {
    const double e = ((bspline->TransformPoint(points[i]) - points[i]) - u[i]).GetNorm();
    sum += e * e;
    r.maxErrorMM = std::max(r.maxErrorMM, e);
  }
  r.rmsErrorMM = std::sqrt(sum / std::max<std::size_t>(1, points.size()));
  return r;
}
} // namespace detail

// Fits the coefficients of `bspline` (its domain is kept) to displacements u_i at points x_i.
// lambda is relative to the largest diagonal of the normal matrix; it only stabilises
// coefficients with little or no sample support (e.g. sparse landmarks).
inline FitReport FitBSplineDisplacements(BSplineTransform * bspline, const std::vector<PointType> & points,
                                         const std::vector<VectorType> & displacements, double lambda = 1e-6,
                                         unsigned int maxIterations = 1000, double tolerance = 1e-10)
{
  if (!bspline || points.size() != displacements.size())
    throw std::invalid_argument("FitBSplineDisplacements: need a transform and matching points/displacements");
  constexpr unsigned int W = BSplineTransform::NumberOfWeights;
  const std::size_t n = bspline->GetNumberOfParametersPerDimension();

  bspline->SetIdentity();
  std::vector<std::array<std::uint32_t, W>> index;
  std::vector<std::array<float, W>> weight;
  std::vector<std::size_t> used;
  index.reserve(points.size());
  weight.reserve(points.size());
  BSplineTransform::WeightsType w;
  BSplineTransform::ParameterIndexArrayType idx;
  for (std::size_t i = 0; i < points.size(); ++i)
  {
    PointType out;
    bool inside = false;
    bspline->TransformPoint(points[i], out, w, idx, inside);
    if (!inside)
      continue;
    std::array<std::uint32_t, W> ii;
    std::array<float, W> ww;
    for (unsigned int k = 0; k < W; ++k)
      ii[k] = idx[k], ww[k] = w[k];
    index.push_back(ii);
    weight.push_back(ww);
    used.push_back(i);
  }
  if (used.empty())
    throw std::invalid_argument("FitBSplineDisplacements: no sample inside the B-spline domain");

  // Normal equations (A^T A + lambda I) c = A^T u, solved per component with Jacobi-preconditioned CG.
  std::vector<double> diag(n, 0.0);
  for (std::size_t s = 0; s < used.size(); ++s)
    for (unsigned int k = 0; k < W; ++k)
      diag[index[s][k]] += weight[s][k] * weight[s][k];
  const double reg = lambda * std::max(1e-12, *std::max_element(diag.begin(), diag.end()));
  const auto apply = [&](const std::vector<double> & c, std::vector<double> & out) {
    std::fill(out.begin(), out.end(), 0.0);
    for (std::size_t s = 0; s < used.size(); ++s)
    {
      double v = 0.0;
      for (unsigned int k = 0; k < W; ++k)
        v += weight[s][k] * c[index[s][k]];
      for (unsigned int k = 0; k < W; ++k)
        out[index[s][k]] += weight[s][k] * v;
    }
    for (std::size_t j = 0; j < n; ++j)
      out[j] += reg * c[j];
  };

  FitReport report;
  report.samples = used.size();
  BSplineTransform::ParametersType parameters(3 * n);
  parameters.Fill(0.0);
  std::vector<double> c(n), r(n), z(n), p(n), q(n);
  for (unsigned int d = 0; d < 3; ++d)
  {
    std::vector<double> b(n, 0.0);
    for (std::size_t s = 0; s < used.size(); ++s)
      for (unsigned int k = 0; k < W; ++k)
        b[index[s][k]] += weight[s][k] * displacements[used[s]][d];
    double bnorm = 0.0;
    for (double v : b)
      bnorm += v * v;
    std::fill(c.begin(), c.end(), 0.0);
    r = b;
    for (std::size_t j = 0; j < n; ++j)
      z[j] = r[j] / (diag[j] + reg);
    p = z;
    double rz = 0.0;
    for (std::size_t j = 0; j < n; ++j)
      rz += r[j] * z[j];
    unsigned int it = 0;
    for (; it < maxIterations && bnorm > 0.0; ++it)
    {
      CheckExecutionBudget();
      double rr = 0.0;
      for (double v : r)
        rr += v * v;
      if (rr <= tolerance * tolerance * bnorm)
        break;
      apply(p, q);
      double pq = 0.0;
      for (std::size_t j = 0; j < n; ++j)
        pq += p[j] * q[j];
      const double alpha = rz / pq;
      for (std::size_t j = 0; j < n; ++j)
        c[j] += alpha * p[j], r[j] -= alpha * q[j];
      double rzNew = 0.0;
      for (std::size_t j = 0; j < n; ++j)
        z[j] = r[j] / (diag[j] + reg), rzNew += r[j] * z[j];
      const double beta = rzNew / rz;
      rz = rzNew;
      for (std::size_t j = 0; j < n; ++j)
        p[j] = z[j] + beta * p[j];
    }
    report.iterations = std::max(report.iterations, it);
    for (std::size_t j = 0; j < n; ++j)
      parameters[d * n + j] = c[j];
  }
  bspline->SetParameters(parameters);

  std::vector<PointType> fitted;
  std::vector<VectorType> target;
  for (std::size_t s : used)
    fitted.push_back(points[s]), target.push_back(displacements[s]);
  const auto residual = detail::Residual(bspline, fitted, target);
  report.rmsErrorMM = residual.rmsErrorMM;
  report.maxErrorMM = residual.maxErrorMM;
  return report;
}


// Fits `bspline` to u(x) = T(x) - x.
//
// Transforms defined everywhere (linear, B-spline and composites of them) are sampled on a regular
// grid over the whole B-spline domain (step: a third of the knot spacing unless given). The
// normal matrix is then a Kronecker product, so the exact least-squares solution is obtained by
// 1-D pseudo-inverses along each axis. Deformations the grid can represent (linear maps,
// B-splines on nested coarser grids) are reproduced to round-off.
//
// Other sources (e.g. displacement fields) are only meaningful inside their image: they are
// sampled on `region` (required) and fitted by FitBSplineDisplacements.
inline FitReport FitBSplineToTransform(BSplineTransform * bspline, const TransformType * source,
                                       const itk::ImageBase<3> * region = nullptr, double sampleSpacingMM = 0.0)
{
  if (!bspline || !source)
    throw std::invalid_argument("FitBSplineToTransform: B-spline and source transform are required");
  const auto mesh = bspline->GetTransformDomainMeshSize();
  const auto dims = bspline->GetTransformDomainPhysicalDimensions();

  if (!detail::IsGlobal(source))
  {
    if (!region)
      throw std::invalid_argument(std::string("FitBSplineToTransform: ") + source->GetNameOfClass() +
                                  " is only defined on its image; a sampling region is required");
    double h = sampleSpacingMM;
    if (!(h > 0.0))
    {
      h = dims[0] / mesh[0];
      for (unsigned int i = 1; i < 3; ++i)
        h = std::min(h, dims[i] / mesh[i]);
      h /= 3.0;
    }
    const auto r = region->GetLargestPossibleRegion();
    unsigned int stride[3];
    for (unsigned int i = 0; i < 3; ++i)
      stride[i] = std::max(1u, static_cast<unsigned int>(h / region->GetSpacing()[i]));
    std::vector<PointType> points;
    std::vector<VectorType> u;
    itk::Index<3> index;
    for (index[2] = r.GetIndex(2); index[2] <= r.GetUpperIndex()[2]; index[2] += stride[2])
      for (index[1] = r.GetIndex(1); index[1] <= r.GetUpperIndex()[1]; index[1] += stride[1])
        for (index[0] = r.GetIndex(0); index[0] <= r.GetUpperIndex()[0]; index[0] += stride[0])
        {
          PointType x;
          region->TransformIndexToPhysicalPoint(index, x);
          points.push_back(x);
          if(!DefinedAt(source,x))throw std::invalid_argument("source transform does not cover B-spline fitting domain");
          u.push_back(source->TransformPoint(x) - x);
        }
    return FitBSplineDisplacements(bspline, points, u, 1e-6);
  }

  const auto origin = bspline->GetTransformDomainOrigin();
  const auto direction = bspline->GetTransformDomainDirection();
  unsigned int count[3], m[3];
  vnl_matrix<double> pinv[3]; // (m+3) x count: least-squares operator per axis
  for (unsigned int a = 0; a < 3; ++a)
  {
    const double knot = dims[a] / mesh[a];
    const double h = sampleSpacingMM > 0.0 ? sampleSpacingMM : knot / 3.0;
    m[a] = mesh[a] + 3;
    // Cell-centred samples stay strictly inside the domain (ITK treats its upper boundary as outside).
    count[a] = std::max(m[a] + 1, static_cast<unsigned int>(std::ceil(dims[a] / h)));
    // Control point k sits at domain coordinate (k - 1) * knot (ITK cubic coefficient grid).
    vnl_matrix<double> phi(count[a], m[a], 0.0);
    for (unsigned int i = 0; i < count[a]; ++i)
    {
      const double s = (i + 0.5) * dims[a] / count[a] / knot + 1.0;
      for (unsigned int k = 0; k < m[a]; ++k)
        phi(i, k) = detail::Cubic(s - k);
    }
    pinv[a] = vnl_svd<double>(phi).pinverse();
  }

  const std::size_t total = std::size_t(count[0]) * count[1] * count[2];
  std::vector<PointType> points(total);
  std::vector<VectorType> u(total);
  std::vector<double> data[3];
  for (auto & d : data)
    d.resize(total);
  for (unsigned int k = 0, n = 0; k < count[2]; ++k)
    for (unsigned int j = 0; j < count[1]; ++j)
      for (unsigned int i = 0; i < count[0]; ++i, ++n)
      {
        const double t[3] = { (i + 0.5) * dims[0] / count[0], (j + 0.5) * dims[1] / count[1],
                              (k + 0.5) * dims[2] / count[2] };
        PointType x = origin;
        for (unsigned int r = 0; r < 3; ++r)
          for (unsigned int c = 0; c < 3; ++c)
            x[r] += direction[r][c] * t[c];
        points[n] = x;
        u[n] = source->TransformPoint(x) - x;
        for (unsigned int d = 0; d < 3; ++d)
          data[d][n] = u[n][d];
      }

  // Apply the 1-D operators along x, y and z (x fastest, as in ITK coefficient images).
  const auto contract = [](const std::vector<double> & in, const unsigned int (&inSize)[3], unsigned int axis,
                           const vnl_matrix<double> & op, unsigned int (&outSize)[3]) {
    std::copy(inSize, inSize + 3, outSize);
    outSize[axis] = op.rows();
    std::vector<double> out(std::size_t(outSize[0]) * outSize[1] * outSize[2], 0.0);
    const std::size_t strideIn = axis == 0 ? 1 : axis == 1 ? inSize[0] : std::size_t(inSize[0]) * inSize[1];
    const std::size_t strideOut = axis == 0 ? 1 : axis == 1 ? outSize[0] : std::size_t(outSize[0]) * outSize[1];
    for (unsigned int z = 0; z < (axis == 2 ? 1 : outSize[2]); ++z)
      for (unsigned int y = 0; y < (axis == 1 ? 1 : outSize[1]); ++y)
        for (unsigned int x = 0; x < (axis == 0 ? 1 : outSize[0]); ++x)
        {
          const std::size_t baseIn = x + std::size_t(inSize[0]) * (y + std::size_t(inSize[1]) * z);
          const std::size_t baseOut = x + std::size_t(outSize[0]) * (y + std::size_t(outSize[1]) * z);
          for (unsigned int r = 0; r < op.rows(); ++r)
          {
            double v = 0.0;
            for (unsigned int c = 0; c < op.cols(); ++c)
              v += op(r, c) * in[baseIn + c * strideIn];
            out[baseOut + r * strideOut] = v;
          }
        }
    return out;
  };
  const std::size_t n = bspline->GetNumberOfParametersPerDimension();
  BSplineTransform::ParametersType parameters(3 * n);
  for (unsigned int d = 0; d < 3; ++d)
  {
    unsigned int s0[3] = { count[0], count[1], count[2] }, s1[3], s2[3], s3[3];
    const auto c = contract(contract(contract(data[d], s0, 0, pinv[0], s1), s1, 1, pinv[1], s2), s2, 2, pinv[2], s3);
    if (c.size() != n)
      throw std::logic_error("FitBSplineToTransform: coefficient grid mismatch");
    for (std::size_t j = 0; j < n; ++j)
      parameters[d * n + j] = c[j];
  }
  bspline->SetParameters(parameters);
  return detail::Residual(bspline, points, u);
}

// Fits `bspline` to landmark displacements u_i = moving_i - fixed_i (fixed -> moving convention).
inline FitReport FitBSplineToLandmarks(BSplineTransform * bspline, const std::vector<PointType> & fixed,
                                       const std::vector<PointType> & moving, double lambda = 1e-6)
{
  if (fixed.size() != moving.size() || fixed.empty())
    throw std::invalid_argument("FitBSplineToLandmarks: need matching, non-empty landmark lists");
  std::vector<VectorType> u(fixed.size());
  for (std::size_t i = 0; i < fixed.size(); ++i)
    u[i] = moving[i] - fixed[i];
  return FitBSplineDisplacements(bspline, fixed, u, lambda);
}

// Least-squares rigid, similarity or affine transform mapping fixed landmarks onto moving
// landmarks (itk::LandmarkBasedTransformInitializer).
inline LinearTransform::Pointer LandmarkLinearTransform(TransformKind kind, const std::vector<PointType> & fixed,
                                                        const std::vector<PointType> & moving)
{
  if (fixed.size() != moving.size() || fixed.size() < 3 || (kind == TransformKind::Affine && fixed.size() < 4))
    throw std::invalid_argument("LandmarkLinearTransform: need >= 3 matching landmarks (>= 4 for affine)");
  LinearTransform::Pointer result = MakeLinearTransform(kind);
  const auto run = [&](auto * typed) {
    using T = std::remove_pointer_t<decltype(typed)>;
    using ImageType = itk::Image<float, 3>;
    auto init = itk::LandmarkBasedTransformInitializer<T, ImageType, ImageType>::New();
    typename decltype(init)::ObjectType::LandmarkPointContainer f(fixed.begin(), fixed.end()),
      m(moving.begin(), moving.end());
    init->SetFixedLandmarks(f);
    init->SetMovingLandmarks(m);
    init->SetTransform(typed);
    init->InitializeTransform();
  };
  if (auto * t = dynamic_cast<itk::Similarity3DTransform<double> *>(result.GetPointer()))
    run(t);
  else if (auto * t = dynamic_cast<itk::VersorRigid3DTransform<double> *>(result.GetPointer()))
    run(t);
  else if (auto * t = dynamic_cast<itk::AffineTransform<double, 3> *>(result.GetPointer()))
    run(t);
  return result;
}

// Landmark file: one pair per line, "fx fy fz mx my mz" in physical LPS mm (commas allowed,
// '#' comments and a non-numeric header line ignored).
inline void ReadLandmarks(const std::string & path, std::vector<PointType> & fixed, std::vector<PointType> & moving)
{
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("ReadLandmarks: cannot open " + path);
  fixed.clear();
  moving.clear();
  std::string line;
  while (std::getline(in, line))
  {
    line = line.substr(0, line.find('#'));
    std::replace(line.begin(), line.end(), ',', ' ');
    if (line.find_first_not_of(" \t\r") == std::string::npos)
      continue;
    std::istringstream s(line);
    double v[6];
    unsigned int k = 0;
    while (k < 6 && s >> v[k])
      ++k;
    if (k == 0 && fixed.empty())
      continue; // header
    if (k != 6)
      throw std::runtime_error("ReadLandmarks: expected 6 numbers per line in " + path);
    fixed.push_back(PointType(v));
    moving.push_back(PointType(v + 3));
  }
  if (fixed.empty())
    throw std::runtime_error("ReadLandmarks: no landmarks in " + path);
}

using DisplacementFieldTransformType = itk::DisplacementFieldTransform<double, 3>;

// Reads an initial transform: an ITK transform file (.tfm/.txt/.h5/.hdf5/.mat) or a fixed -> moving
// displacement field image (u(x_f) = x_m - x_f in mm, e.g. written by `mplus register --displacement`).
inline TransformType::Pointer ReadInitialTransform(const std::string & path)
{
  std::string lower = path;
  std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
  for (const char * ext : { ".tfm", ".txt", ".h5", ".hdf5", ".mat", ".xfm" })
    if (lower.size() > std::string(ext).size() && lower.compare(lower.size() - std::string(ext).size(), std::string::npos, ext) == 0)
      return ReadTransform(path);
  auto field = ReadImage<DisplacementFieldTransformType::DisplacementFieldType>(path);
  auto transform = DisplacementFieldTransformType::New();
  transform->SetDisplacementField(field);
  return transform.GetPointer();
}

} // namespace mplus
