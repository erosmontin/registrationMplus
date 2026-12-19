#include "../Metrics/NGF/NGFImageMetric/NGFImageToImageMetric/Code/itkNGFMetricKernel.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>

namespace itk
{
using TestVector = CovariantVector<double, 3>;

struct TestGradientIterator
{
    TestVector value;
    const TestVector & Value() const { return value; }
};

struct TestGradientField
{
    using PixelType = TestVector;
    using VectorType = TestVector;
    using ConstIterator = TestGradientIterator;
    using GradientIteratorType = ConstIterator;
    static const unsigned int ImageDimension = 3;
};

template <>
struct NGFIteratorTrait<TestGradientField, 3>
{
    using ConstIterator = TestGradientIterator;
};
}

namespace
{
using Field = itk::TestGradientField;
using Vector = itk::TestVector;
using Iterator = itk::TestGradientIterator;

Vector MakeVector(double x, double y, double z)
{
    Vector result;
    result[0] = x;
    result[1] = y;
    result[2] = z;
    return result;
}

template <typename Kernel>
void CheckDerivative(const std::string &name,
                     const Kernel &kernel,
                     const Vector &moving,
                     const Vector &fixed,
                     const Iterator gradient[3],
                     double step)
{
    Vector analytic;
    kernel.Gradient(analytic, moving, gradient, fixed);
    for (unsigned int axis = 0; axis < 3; ++axis)
    {
        Vector plus = moving;
        Vector minus = moving;
        for (unsigned int component = 0; component < 3; ++component)
        {
            plus[component] += step * gradient[axis].Value()[component];
            minus[component] -= step * gradient[axis].Value()[component];
        }
        const double numerical =
            (kernel.Value(plus, fixed) - kernel.Value(minus, fixed)) / (2.0 * step);
        const double tolerance = 2e-7 + 2e-5 * std::max(std::abs(numerical), std::abs(analytic[axis]));
        if (!std::isfinite(analytic[axis]) || !std::isfinite(numerical) ||
            std::abs(analytic[axis] - numerical) > tolerance)
            throw std::runtime_error(name + " derivative mismatch on axis " + std::to_string(axis));
    }
}

template <typename Kernel>
void CheckFiniteAtZero(const std::string &name, const Kernel &kernel, const Vector &fixed,
                       const Iterator gradient[3])
{
    Vector result;
    const Vector zero = MakeVector(0, 0, 0);
    const double value = kernel.Gradient(result, zero, gradient, fixed);
    if (!std::isfinite(value))
        throw std::runtime_error(name + " returned a non-finite value at zero gradient");
    for (unsigned int axis = 0; axis < 3; ++axis)
        if (!std::isfinite(result[axis]))
            throw std::runtime_error(name + " returned a non-finite derivative at zero gradient");
}

template <typename Kernel>
void CheckMovingDerivative(const std::string &name,
                           const Kernel &kernel,
                           const Vector &moving,
                           const Vector &fixed)
{
    Vector analytic;
    kernel.MovingDerivative(analytic, moving, fixed);
    for (unsigned int component = 0; component < 3; ++component)
    {
        Vector plus = moving;
        Vector minus = moving;
        const double step = 1e-6;
        plus[component] += step;
        minus[component] -= step;
        const double numerical =
            (kernel.Value(plus, fixed) - kernel.Value(minus, fixed)) / (2.0 * step);
        const double tolerance =
            2e-7 + 2e-5 * std::max(std::abs(numerical), std::abs(analytic[component]));
        if (!std::isfinite(analytic[component]) || !std::isfinite(numerical) ||
            std::abs(analytic[component] - numerical) > tolerance)
            throw std::runtime_error(name + " moving-vector derivative mismatch on component " +
                                     std::to_string(component));
    }
}

template <typename Kernel>
void CheckScenarios(const std::string &name, const Kernel &kernel)
{
    Iterator gradient[3] = {
        {MakeVector(0.7, -0.2, 0.4)},
        {MakeVector(-0.3, 0.8, 0.1)},
        {MakeVector(0.2, -0.5, 0.9)}};
    const Vector fixed = MakeVector(0.4, -0.6, 0.7);

    CheckDerivative(name + " general", kernel, MakeVector(0.2, 0.9, -0.4),
                    fixed, gradient, 1e-5);
    CheckDerivative(name + " parallel", kernel, MakeVector(0.8, -1.2, 1.4),
                    fixed, gradient, 1e-5);
    CheckDerivative(name + " orthogonal", kernel, MakeVector(0.6, 0.4, 0.0),
                    MakeVector(-0.4, 0.6, 0.0), gradient, 1e-5);
    CheckDerivative(name + " inverted", kernel, MakeVector(-0.4, 0.6, -0.7),
                    fixed, gradient, 1e-5);
    CheckDerivative(name + " near zero", kernel, MakeVector(1e-4, -2e-4, 3e-4),
                    fixed, gradient, 1e-7);
    CheckFiniteAtZero(name, kernel, fixed, gradient);
    CheckMovingDerivative(name + " general", kernel, MakeVector(0.2, 0.9, -0.4), fixed);
    CheckMovingDerivative(name + " near zero", kernel, MakeVector(1e-4, -2e-4, 3e-4), fixed);
}
}

int main()
{
    CheckScenarios("scalar", itk::NGFScalarKernel<Field, Field>());
    CheckScenarios("cross", itk::NGFCrossKernel<Field, Field>());
    CheckScenarios("scaled delta", itk::NGFScaledDeltaKernel<Field, Field>());
    CheckScenarios("delta", itk::NGFDeltaKernel<Field, Field>());
    CheckScenarios("delta squared", itk::NGFDelta2Kernel<Field, Field>());
}
