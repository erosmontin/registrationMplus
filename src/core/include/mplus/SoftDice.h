#pragma once
#include "mplus/PhysicalMetrics.h"

#include "itkConstantPadImageFilter.h"
#include "itkRegionOfInterestImageFilter.h"
#include "itkSmoothingRecursiveGaussianImageFilter.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#include <cmath>
#include <cstdint>
#include <map>
#include <vector>

namespace mplus
{
// Soft Dice between paired label maps; a guidance term, opt in with weight > 0.
struct SoftDiceSettings
{
  double weight = 0.0;
  double sampling = 0.2;    // fraction of the voxels around the labels, never of the whole image
  double smoothingMM = 2.0; // label edge blur (capture range); at least one level voxel
  double marginMM = 15.0;   // sampled border around the labels at the start of each level
  std::map<short, double> labelWeights; // unlisted labels: 1; weight 0 excludes a label

  bool Enabled() const { return weight != 0.0; }
  void Validate() const
  {
    const auto valid = [](double x) { return std::isfinite(x) && x >= 0.0; };
    if (!valid(weight) || !valid(smoothingMM) || !valid(marginMM) || !(sampling > 0.0 && sampling <= 1.0))
      throw std::invalid_argument("dice: finite nonnegative weight/smoothing_mm/margin_mm and sampling in (0, 1] required");
    for (const auto & kv : labelWeights)
      if (!valid(kv.second) || kv.first == 0)
        throw std::invalid_argument("dice.label_weights: nonzero labels with finite nonnegative weights required");
  }
};

// Value: weight * sum_l w_l (1 - D_l) / sum_l w_l with, over fixed-space samples x,
//   D_l = 2 sum A_l(x) B_l(T(x)) / (sum A_l(x)^2 + sum B_l(T(x))^2).
// A and B are Gaussian-smoothed label indicators, so D is 1 for identical maps. The gradient is
// the exact derivative of the evaluated trilinear objective. Samples mapped outside the moving
// label support count as B = 0, so pushing a label out of view is never rewarded.
class SoftDiceMetric
{
public:
  using LabelImage = itk::Image<short, 3>;
  using MapImage = itk::Image<float, 3>;
  using PointType = itk::Point<double, 3>;
  using Pixel = physical_metric_detail::Pixel;

  void SetThreads(unsigned int n) { m_Threads = std::max(1u, n); }
  bool Active() const { return !m_Labels.empty(); }
  std::size_t Samples() const { return m_Points.size(); }
  std::size_t Labels() const { return m_Labels.size(); }
  void Clear() { m_Labels.clear(); m_Points.clear(); }

  void Initialize(const LabelImage * fixed, const LabelImage * moving, const TransformType * transform,
                  const SoftDiceSettings & settings)
  {
    settings.Validate();
    Clear();
    if (!settings.Enabled())
      return;
    if (!fixed || !moving || !transform)
      throw std::invalid_argument("dice metric requires fixed and moving label maps");
    m_Weight = settings.weight;
    const auto fixedBoxes = Boxes(fixed), movingBoxes = Boxes(moving);
    double totalWeight = 0.0;
    for (const auto & [label, box] : fixedBoxes)
    {
      const auto other = movingBoxes.find(label);
      const auto w = settings.labelWeights.find(label);
      const double weight = w == settings.labelWeights.end() ? 1.0 : w->second;
      if (other == movingBoxes.end() || weight == 0.0)
        continue;
      Term term;
      term.label = label;
      term.weight = weight;
      term.fixedMap = SmoothIndicator(fixed, label, box, settings.smoothingMM);
      term.movingMap = SmoothIndicator(moving, label, other->second, settings.smoothingMM);
      totalWeight += weight;
      m_Labels.push_back(term);
    }
    if (m_Labels.empty())
      throw std::invalid_argument("dice metric: no weighted label is present in both label maps");
    for (auto & term : m_Labels)
      term.weight /= totalWeight;
    SelectSamples(fixed, transform, settings);
    for (auto & term : m_Labels)
    {
      term.fixed.resize(m_Points.size());
      term.fixedMass = 0.0;
      Pixel p;
      for (std::size_t i = 0; i < m_Points.size(); ++i)
      {
        term.fixed[i] = physical_metric_detail::Sample(term.fixedMap.GetPointer(), m_Points[i], p, false) ? p.value : 0.0;
        term.fixedMass += static_cast<double>(term.fixed[i]) * term.fixed[i];
      }
      if (!(term.fixedMass > 0.0))
        throw std::invalid_argument("dice metric: label " + std::to_string(term.label) + " has no samples; increase dice.sampling");
    }
  }

  // Adds the weighted gradient; per-label Dice values are returned through `dice` when given.
  double Evaluate(const TransformType * transform, itk::Array<double> * gradient = nullptr,
                  std::map<short, double> * dice = nullptr) const
  {
    if (!Active())
      return 0.0;
    const long long count = m_Points.size();
    const std::size_t labels = m_Labels.size();
    const int threads = static_cast<int>(m_Threads);
    std::vector<PointType> mapped(count);
    std::vector<double> warped(labels * count);
#pragma omp parallel for schedule(static) num_threads(threads)
    for (long long i = 0; i < count; ++i)
    {
      mapped[i] = transform->TransformPoint(m_Points[i]);
      Pixel p;
      for (std::size_t l = 0; l < labels; ++l)
        warped[l * count + i] =
          physical_metric_detail::Sample(m_Labels[l].movingMap.GetPointer(), mapped[i], p, false) ? p.value : 0.0;
    }
    double value = 0.0;
    std::vector<double> score(labels), mass(labels);
    for (std::size_t l = 0; l < labels; ++l)
    {
      const auto & term = m_Labels[l];
      double overlap = 0.0;
      mass[l] = term.fixedMass;
      for (long long i = 0; i < count; ++i)
      {
        const double b = warped[l * count + i];
        overlap += term.fixed[i] * b;
        mass[l] += b * b;
      }
      score[l] = 2.0 * overlap / mass[l];
      value += term.weight * (1.0 - score[l]);
      if (dice)
        (*dice)[term.label] = score[l];
    }
    if (gradient)
    {
      std::vector<itk::Array<double>> partial(threads);
#pragma omp parallel for schedule(static) num_threads(threads)
      for (long long i = 0; i < count; ++i)
      {
        itk::Vector<double, 3> force;
        force.Fill(0.0);
        for (std::size_t l = 0; l < labels; ++l)
        {
          Pixel p;
          if (!physical_metric_detail::Sample(m_Labels[l].movingMap.GetPointer(), mapped[i], p, true))
            continue;
          // dD/dB = 2 (A - D B) / mass
          force += p.gradient * (-m_Weight * m_Labels[l].weight * 2.0 *
                                 (m_Labels[l].fixed[i] - score[l] * warped[l * count + i]) / mass[l]);
        }
        if (force.GetSquaredNorm() == 0.0)
          continue;
#ifdef _OPENMP
        auto & g = partial[omp_get_thread_num()];
#else
        auto & g = partial[0];
#endif
        if (g.Size() == 0)
        {
          g.SetSize(gradient->Size());
          g.Fill(0.0);
        }
        physical_metric_detail::Scatter(transform, m_Points[i], force, g);
      }
      for (const auto & g : partial)
        for (unsigned int i = 0; i < g.Size(); ++i)
          (*gradient)[i] += g[i];
    }
    return m_Weight * value;
  }

private:
  struct Box
  {
    itk::Index<3> lower, upper;
  };
  struct Term
  {
    short label = 0;
    double weight = 1.0, fixedMass = 0.0;
    MapImage::Pointer fixedMap, movingMap; // cropped to the smoothed label support
    std::vector<float> fixed;
  };

  static std::map<short, Box> Boxes(const LabelImage * labels)
  {
    std::map<short, Box> boxes;
    for (itk::ImageRegionConstIteratorWithIndex<LabelImage> it(labels, labels->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
    {
      if (it.Get() == 0)
        continue;
      const auto index = it.GetIndex();
      auto & box = boxes.try_emplace(it.Get(), Box{ index, index }).first->second;
      for (int a = 0; a < 3; ++a)
      {
        box.lower[a] = std::min(box.lower[a], index[a]);
        box.upper[a] = std::max(box.upper[a], index[a]);
      }
    }
    return boxes;
  }

  static MapImage::Pointer SmoothIndicator(const LabelImage * labels, short label, const Box & box, double smoothingMM)
  {
    const auto spacing = labels->GetSpacing();
    const double sigma = std::max(smoothingMM, std::max({ spacing[0], spacing[1], spacing[2] }));
    const auto full = labels->GetLargestPossibleRegion();
    LabelImage::RegionType region;
    for (int a = 0; a < 3; ++a)
    {
      const long margin = static_cast<long>(std::ceil(4.0 * sigma / spacing[a])) + 2;
      const long lower = std::max<long>(full.GetIndex()[a], box.lower[a] - margin);
      const long upper = std::min<long>(full.GetUpperIndex()[a], box.upper[a] + margin);
      region.SetIndex(a, lower);
      region.SetSize(a, upper - lower + 1);
    }
    auto crop = itk::RegionOfInterestImageFilter<LabelImage, MapImage>::New();
    crop->SetInput(labels);
    crop->SetRegionOfInterest(region);
    crop->Update();
    MapImage::Pointer map = crop->GetOutput();
    map->DisconnectPipeline();
    for (itk::ImageRegionIterator<MapImage> it(map, map->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
      it.Set(it.Get() == static_cast<float>(label) ? 1.0f : 0.0f);
    auto smooth = itk::SmoothingRecursiveGaussianImageFilter<MapImage, MapImage>::New();
    smooth->SetInput(map);
    smooth->SetSigma(sigma);
    smooth->Update();
    map = smooth->GetOutput();
    map->DisconnectPipeline();
    // Zero the recursive filter's tails so the support is finite.
    for (itk::ImageRegionIterator<MapImage> it(map, map->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
      if (it.Get() < 1e-3f)
        it.Set(0.0f);
    // A label cut by the image border fades to zero over one voxel outside it. Without this
    // ramp the objective would jump whenever a sample crosses the border.
    auto pad = itk::ConstantPadImageFilter<MapImage, MapImage>::New();
    MapImage::SizeType one;
    one.Fill(1);
    pad->SetInput(map);
    pad->SetPadLowerBound(one);
    pad->SetPadUpperBound(one);
    pad->SetConstant(0.0f);
    pad->Update();
    map = pad->GetOutput();
    map->DisconnectPipeline();
    return map;
  }

  // Inside a map's physical box, grown by marginMM along the map axes.
  static bool Near(const MapImage * map, const PointType & point, double marginMM)
  {
    const auto q = map->TransformPhysicalPointToContinuousIndex<double>(point);
    const auto region = map->GetLargestPossibleRegion();
    for (int a = 0; a < 3; ++a)
    {
      const double margin = marginMM / map->GetSpacing()[a];
      if (!(q[a] >= region.GetIndex()[a] - margin && q[a] <= region.GetUpperIndex()[a] + margin))
        return false;
    }
    return true;
  }

  // One hashed voxel per block of candidates: unbiased, deterministic and free of row aliasing.
  void SelectSamples(const LabelImage * fixed, const TransformType * transform, const SoftDiceSettings & settings)
  {
    const long long count = fixed->GetLargestPossibleRegion().GetNumberOfPixels();
    std::vector<char> candidate(count, 0);
#pragma omp parallel for schedule(static) num_threads(static_cast<int>(m_Threads))
    for (long long i = 0; i < count; ++i)
    {
      PointType x;
      fixed->TransformIndexToPhysicalPoint(fixed->ComputeIndex(i), x);
      for (const auto & term : m_Labels)
        if (Near(term.fixedMap, x, settings.marginMM))
          candidate[i] = 1;
      if (candidate[i])
        continue;
      const PointType y = transform->TransformPoint(x);
      for (const auto & term : m_Labels)
        if (Near(term.movingMap, y, settings.marginMM))
          candidate[i] = 1;
    }
    const std::uint64_t stride = std::max<std::uint64_t>(1, std::llround(1.0 / settings.sampling));
    const auto pick = [stride](std::uint64_t block) {
      std::uint64_t z = (block + 1) * 0x9E3779B97F4A7C15ull;
      z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
      z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
      return block * stride + (z ^ (z >> 31)) % stride;
    };
    std::uint64_t seen = 0, block = 0, next = pick(0);
    for (long long i = 0; i < count; ++i)
    {
      if (!candidate[i] || seen++ != next)
        continue;
      next = pick(++block);
      PointType x;
      fixed->TransformIndexToPhysicalPoint(fixed->ComputeIndex(i), x);
      m_Points.push_back(x);
    }
  }

  std::vector<Term> m_Labels;
  std::vector<PointType> m_Points;
  double m_Weight = 0.0;
  unsigned int m_Threads = 1;
};
} // namespace mplus
