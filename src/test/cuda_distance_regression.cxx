// CUDA label distance map (backend "cuda"): the GPU seeded EDT must reproduce
// ITK SignedMaurerDistanceMapImageFilter on anisotropic, border-touching and
// thin structures. Without MPLUS_WITH_CUDA, requesting CUDA must fail clearly.
#include "mplus/Config.h"

#include "itkMplus.h"

#include <itkImageRegionIterator.h>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
using Image = itk::Image<float, 3>;
using Metric = itk::Mplus<Image, Image>;

void Require(bool ok, const std::string & what)
{
  if (!ok)
    throw std::runtime_error(what);
}

// Ellipsoid, a box touching the image border, a one-voxel plate and an isolated voxel.
Image::Pointer Mask(unsigned int nx, unsigned int ny, unsigned int nz, double spx, double spy, double spz)
{
  auto image = Image::New();
  Image::SizeType size = { { nx, ny, nz } };
  image->SetRegions(size);
  Image::SpacingType spacing;
  spacing[0] = spx;
  spacing[1] = spy;
  spacing[2] = spz;
  image->SetSpacing(spacing);
  image->Allocate();
  for (itk::ImageRegionIterator<Image> it(image, image->GetLargestPossibleRegion()); !it.IsAtEnd(); ++it)
  {
    const auto   i = it.GetIndex();
    const double x = i[0] * spx, y = i[1] * spy, z = i[2] * spz;
    const double cx = nx * spx * 0.45, cy = ny * spy * 0.5, cz = nz * spz * 0.5;
    const double e = (x - cx) * (x - cx) / (0.09 * cx * cx) + (y - cy) * (y - cy) / (0.12 * cy * cy) +
                     (z - cz) * (z - cz) / (0.15 * cz * cz);
    bool fg = e < 1.0;
    fg = fg || (i[0] < long(nx / 8) && i[1] > long(ny / 2) && i[2] < long(nz / 3));
    fg = fg || (i[0] == long(nx * 3 / 4) && i[1] > long(ny / 5) && i[1] < long(ny * 4 / 5));
    fg = fg || (i[0] == long(nx - 3) && i[1] == 4 && i[2] == long(nz - 2));
    it.Set(fg ? 1.0f : 0.0f);
  }
  return image;
}

void CheckBackendConfig()
{
  mplus::Config config;
  config.backend = "cuda";
#ifdef MPLUS_WITH_CUDA
  mplus::ResolveConfig(config);
  for (const auto & stage : config.stages)
    Require(stage.metric.cuda, "backend cuda must enable metric.cuda on every stage");
#else
  bool rejected = false;
  try
  {
    mplus::ResolveConfig(config);
  }
  catch (const mplus::ConfigError &)
  {
    rejected = true;
  }
  Require(rejected, "backend cuda must be rejected without MPLUS_WITH_CUDA");
#endif
}

#ifdef MPLUS_WITH_CUDA
double Compare(unsigned int nx, unsigned int ny, unsigned int nz, double spx, double spy, double spz)
{
  auto mask = Mask(nx, ny, nz, spx, spy, spz);
  auto metric = Metric::New();
  auto t0 = std::chrono::steady_clock::now();
  auto cpu = metric->ComputeSignedDist(mask);
  auto t1 = std::chrono::steady_clock::now();
  metric->SetUseCUDA(true);
  auto gpu = metric->ComputeSignedDist(mask);
  auto t2 = std::chrono::steady_clock::now();
  double       maxDiff = 0.0, maxDist = 0.0;
  const size_t n = mask->GetLargestPossibleRegion().GetNumberOfPixels();
  for (size_t i = 0; i < n; ++i)
  {
    const double a = cpu->GetBufferPointer()[i], b = gpu->GetBufferPointer()[i];
    Require(std::isfinite(b), "GPU distance is not finite");
    maxDiff = std::max(maxDiff, std::abs(a - b));
    maxDist = std::max(maxDist, std::abs(a));
  }
  std::cout << nx << "x" << ny << "x" << nz << " spacing " << spx << "," << spy << "," << spz
            << ": max |cpu-gpu| " << maxDiff << " mm (max |d| " << maxDist << " mm), cpu "
            << std::chrono::duration<double, std::milli>(t1 - t0).count() << " ms, gpu "
            << std::chrono::duration<double, std::milli>(t2 - t1).count() << " ms" << std::endl;
  return maxDiff;
}
#endif

} // namespace

int main(int argc, char * argv[])
{
  try
  {
    CheckBackendConfig();
#ifdef MPLUS_WITH_CUDA
    // Float output: 1e-3 mm absolute covers rounding of distances up to ~100 mm.
    Require(Compare(64, 64, 64, 1.0, 1.0, 1.0) < 1e-3, "isotropic GPU distance mismatch");
    Require(Compare(120, 96, 50, 0.7, 1.1, 2.0) < 1e-3, "anisotropic GPU distance mismatch");
    if (argc > 1 && std::string(argv[1]) == "timing")
      Compare(256, 256, 256, 0.5, 0.5, 0.5);
#else
    (void)argc;
    (void)argv;
    auto metric = Metric::New();
    metric->SetUseCUDA(true);
    bool threw = false;
    try
    {
      metric->ComputeSignedDist(Mask(16, 16, 16, 1.0, 1.0, 1.0));
    }
    catch (const itk::ExceptionObject &)
    {
      threw = true;
    }
    Require(threw, "UseCUDA must throw without MPLUS_WITH_CUDA");
    std::cout << "CPU-only build: CUDA requests are rejected" << std::endl;
#endif
  }
  catch (const std::exception & e)
  {
    std::cerr << "FAIL: " << e.what() << std::endl;
    return 1;
  }
  std::cout << "PASS" << std::endl;
  return 0;
}
