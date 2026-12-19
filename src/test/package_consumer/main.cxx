#include "mplus/Config.h"
#include "mplus/Outputs.h"
#include "mplus/Registration.h"

#include <iostream>

int main()
{
  using ImageType = itk::Image<float, 3>;
  auto image = ImageType::New();
  ImageType::SizeType size;
  size.Fill(8);
  image->SetRegions(size);
  image->Allocate(true);
  mplus::Registration<ImageType> registration;
  registration.AddStage(mplus::Stage{});
  auto identity = itk::IdentityTransform<double, 3>::New();
  const auto warped = mplus::WarpImage(image.GetPointer(), identity, image);
  std::cout << "consumer ok, stages " << registration.GetStages().size() << ", voxels "
            << warped->GetBufferedRegion().GetNumberOfPixels() << std::endl;
  mplus::Config config;
  mplus::ResolveConfig(config);
  return warped->GetBufferedRegion().GetNumberOfPixels() == 512 && config.stages.size() == 2 ? 0 : 1;
}
