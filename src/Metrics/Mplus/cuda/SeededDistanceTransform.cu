// Separable seeded Euclidean distance transform (Felzenszwalb & Huttenlocher,
// "Distance Transforms of Sampled Functions", 2012). Adapted from the v2-dev
// DistanceTransform.cu kernel: seeds are an explicit set (the Maurer contour),
// infinite entries are skipped when building the parabola envelope, and the
// envelope arithmetic is done in double to avoid cancellation against BIG.
#include "SeededDistanceTransform.h"

#include <cuda_runtime.h>
#include <algorithm>
#include <stdexcept>
#include <limits>

namespace mplus
{
namespace cuda
{
namespace
{

constexpr float BIG = 1e30f;

__global__ void InitSeeds(const unsigned char * seeds, float * vol, long n)
{
  const long i = static_cast<long>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < n)
    vol[i] = seeds[i] ? 0.0f : BIG;
}

// One thread per 1D row. Row tid starts at (tid % off0) * stride0 + (tid / off0) * stride1
// and visits len elements separated by step. Positions are in index units; sp2 = spacing^2.
__global__ void Dt1d(const float * in, float * out, int * vScratch, double * zScratch, long step, int len, int rows,
                     int off0, long stride0, long stride1, double sp2)
{
  const int tid = blockIdx.x * blockDim.x + threadIdx.x;
  if (tid >= rows)
    return;
  const long base = (tid / off0) * stride1 + (tid % off0) * stride0;
  int *      v = vScratch + static_cast<long>(tid) * len;
  double *   z = zScratch + static_cast<long>(tid) * (len + 1);

  int k = -1;
  for (int q = 0; q < len; ++q)
  {
    const double fq = in[base + q * step];
    if (fq >= BIG)
      continue;
    double s = -1e300;
    while (k >= 0)
    {
      const int    p = v[k];
      const double fp = in[base + p * step];
      s = ((fq + sp2 * q * q) - (fp + sp2 * p * p)) / (2.0 * sp2 * (q - p));
      if (s <= z[k])
        --k;
      else
        break;
    }
    if (k < 0)
      s = -1e300;
    ++k;
    v[k] = q;
    z[k] = s;
    z[k + 1] = 1e300;
  }

  if (k < 0)
  {
    for (int q = 0; q < len; ++q)
      out[base + q * step] = BIG;
    return;
  }
  k = 0;
  for (int q = 0; q < len; ++q)
  {
    while (z[k + 1] < q)
      ++k;
    const double d = q - v[k];
    out[base + q * step] = static_cast<float>(in[base + v[k] * step] + sp2 * d * d);
  }
}

bool Check(cudaError_t e, const char * what, std::string * error)
{
  if (e == cudaSuccess)
    return true;
  if (error)
    *error = std::string(what) + ": " + cudaGetErrorString(e);
  return false;
}

} // namespace

bool SeededSquaredDistance(const unsigned char * seeds, float * squaredDistance, int sx, int sy, int sz,
                           float spx, float spy, float spz, std::string * error)
{
  return SeededSquaredDistance(seeds,squaredDistance,sx,sy,sz,spx,spy,spz,error,{},nullptr);
}

bool SeededSquaredDistance(const unsigned char * seeds, float * squaredDistance, int sx, int sy, int sz,
                           float spx, float spy, float spz, std::string * error, Options options, Statistics * statistics)
{
  try
  {
    if(sx<1 || sy<1 || sz<1 || !(spx>0 && spy>0 && spz>0))
      throw std::invalid_argument("CUDA distance requires positive dimensions and spacing");
    const auto n=CheckedBytes(CheckedBytes(sx,sy),sz);
    if(CheckedBytes(sx,sy)>std::numeric_limits<int>::max() ||
       CheckedBytes(sx,sz)>std::numeric_limits<int>::max() ||
       CheckedBytes(sy,sz)>std::numeric_limits<int>::max())
      throw std::invalid_argument("CUDA distance row count exceeds kernel integer limit");
    const std::size_t maxLen=std::max({sx,sy,sz});
    const std::size_t maxRows=n/std::min({sx,sy,sz});
    Context context(options);Context::DeviceScope scope(options.device);
    auto stream=static_cast<cudaStream_t>(context.Stream());
    auto * dSeeds=static_cast<unsigned char *>(context.Allocate(n));
    auto * dA=static_cast<float *>(context.Allocate(CheckedBytes(n,sizeof(float))));
    auto * dB=static_cast<float *>(context.Allocate(CheckedBytes(n,sizeof(float))));
    auto * dV=static_cast<int *>(context.Allocate(CheckedBytes(CheckedBytes(maxRows,maxLen),sizeof(int))));
    auto * dZ=static_cast<double *>(context.Allocate(CheckedBytes(CheckedBytes(maxRows,maxLen+1),sizeof(double))));
    context.Mark(0);context.Upload(dSeeds,seeds,n);context.Mark(1);
    constexpr int block=128;
    const long sxy=static_cast<long>(sx)*sy;
    InitSeeds<<<static_cast<int>((n+255)/256),256,0,stream>>>(dSeeds,dA,n);
    Dt1d<<<(sy*sz+block-1)/block,block,0,stream>>>(dA,dB,dV,dZ,1,sx,sy*sz,sy,sx,sxy,double(spx)*spx);
    Dt1d<<<(sx*sz+block-1)/block,block,0,stream>>>(dB,dA,dV,dZ,sx,sy,sx*sz,sx,1,sxy,double(spy)*spy);
    Dt1d<<<(sx*sy+block-1)/block,block,0,stream>>>(dA,dB,dV,dZ,sxy,sz,sx*sy,sx,1,sx,double(spz)*spz);
    if(!Check(cudaGetLastError(),"distance kernel launch",error))return false;
    context.Mark(2);context.Download(squaredDistance,dB,CheckedBytes(n,sizeof(float)));context.Mark(3);
    context.FinishEvaluation();if(statistics)*statistics=context.Stats();return true;
  }
  catch(const std::exception & exception)
  { if(error)*error=exception.what();return false; }
}

} // namespace cuda
} // namespace mplus
