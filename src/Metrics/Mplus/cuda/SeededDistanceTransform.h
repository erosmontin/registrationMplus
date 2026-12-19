#pragma once
// Plain C++ interface to the CUDA seeded Euclidean distance transform.
// Compiled only when MPLUS_ENABLE_CUDA=ON (defines MPLUS_WITH_CUDA).
#include <string>

namespace mplus
{
namespace cuda
{

// Squared Euclidean distance (physical units, axis-aligned spacing) from every
// voxel to the nearest seed voxel (seeds[i] != 0). Arrays are x-fastest with
// size sx*sy*sz. Voxels with no reachable seed receive a large value (>=1e30).
// Returns false and sets *error on a CUDA failure.
bool SeededSquaredDistance(const unsigned char * seeds, float * squaredDistance, int sx, int sy, int sz,
                           float spx, float spy, float spz, std::string * error);

} // namespace cuda
} // namespace mplus
