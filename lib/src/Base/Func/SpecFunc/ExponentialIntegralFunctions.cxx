//                                               -*- C++ -*-
/**
 *  @brief Efficient implementation of the exponential integral function
 *         for complex arguments
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include <cmath>

#include "openturns/ExponentialIntegralFunctions.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

/* Algorithms to compute the Exponential Integral function as described in:
   Vincent Pegoraro and Philipp Slusallek, On the Evaluation of the Complex-Valued Exponential Integral, Journal of Graphics, GPU, and Game Tools, 15(3), 183-198, 2011, https://doi.org/10.1080/2151237X.2011.617177.
*/
namespace ExponentialIntegralFunctions
{

Bool hasConverged(const Complex & current,
                  const Complex & previous)
{
  return (std::abs(std::real(current) - std::real(previous)) <= SpecFunc::Precision * std::abs(std::real(current))) && (std::abs(std::imag(current) - std::imag(previous)) <= SpecFunc::Precision * std::abs(std::imag(current)));
}

inline Scalar sign(const Scalar x)
{
  return (x > 0.0) - (x < 0.0);
}

Scalar componentFromLogMagnitude(const Scalar direction,
                                 const Scalar logMagnitude)
{
  if (direction == 0.0) return 0.0;
  const Scalar logComponent = logMagnitude + std::log(std::abs(direction));
  if (logComponent > SpecFunc::LogMaxScalar) return std::copysign(SpecFunc::Infinity, direction);
  if (logComponent < SpecFunc::LogMinScalar) return std::copysign(0.0, direction);
  return std::copysign(std::exp(logComponent), direction);
}

Complex Ei(const Complex & z)
{
  if (!std::isfinite(std::real(z)) || !std::isfinite(std::imag(z)))
    throw InvalidArgumentException(HERE) << "Error: the argument of the complex exponential integral must be finite, here z=" << z;
  // exp(z) only overflows or underflows through its real part: a large
  // pure imaginary argument must keep the full asymptotic expansion.
  if (std::abs(std::real(z)) >= SpecFunc::LogMaxScalar)
  {
    // Evaluate the asymptotic series in a scaled form so that exp(z)/z never
    // overflows or underflows before the correction terms are summed.
    const Scalar halfReal = 0.5 * std::real(z);
    const Complex scaledLeadingTerm(std::exp(z - halfReal) / z);
    if (!std::isfinite(std::real(scaledLeadingTerm)) || !std::isfinite(std::imag(scaledLeadingTerm)))
    {
      const Scalar realPart = std::real(z);
      const Scalar imaginaryPart = std::imag(z);
      // Close to the positive real axis, Ei(x+iy)=Ei(x)+i*y*exp(x)/x+O(y^2):
      // the real part overflows but a tiny imaginary part can remain finite
      // when y cancels exp(x).  Reconstruct it from log(exp(x)|y|/x).
      if ((realPart > 0.0) && (std::abs(imaginaryPart) < 1.0e-8))
      {
        if (imaginaryPart == 0.0) return Complex(SpecFunc::Infinity, 0.0);
        const Scalar logRatio = std::log(realPart) - std::log(std::abs(imaginaryPart));
        const Scalar high = realPart - logRatio;
        const Scalar roundedHigh = high - realPart;
        const Scalar low = (realPart - (high - roundedHigh)) + (-logRatio - roundedHigh);
        if ((high > SpecFunc::LogMaxScalar) || (high + low > SpecFunc::LogMaxScalar))
          return Complex(SpecFunc::Infinity, std::copysign(SpecFunc::Infinity, imaginaryPart));
        const Scalar imaginaryMagnitude = std::exp(high) * (1.0 + low);
        return Complex(SpecFunc::Infinity, std::copysign(imaginaryMagnitude, imaginaryPart));
      }
      // Reconstruct each leading-term component from its own logarithmic
      // magnitude so that a tiny direction component stays finite when the
      // other component overflows, without forming an overflowed scaled term
      // multiplied by an infinite rescaling factor.
      const Scalar scale = std::max(std::abs(realPart), std::abs(imaginaryPart));
      const Scalar scaledReal = realPart / scale;
      const Scalar scaledImaginary = imaginaryPart / scale;
      const Scalar scaledNorm = std::sqrt(scaledReal * scaledReal + scaledImaginary * scaledImaginary);
      const Scalar cosY = std::cos(imaginaryPart);
      const Scalar sinY = std::sin(imaginaryPart);
      const Scalar realDirection = (scaledReal * cosY + scaledImaginary * sinY) / scaledNorm;
      const Scalar imaginaryDirection = (scaledReal * sinY - scaledImaginary * cosY) / scaledNorm;
      const Scalar ratio = std::min(std::abs(realPart), std::abs(imaginaryPart)) / scale;
      const Scalar logMagnitude = realPart - std::log(scale) - 0.5 * std::log1p(ratio * ratio);
      const Scalar realComponent = componentFromLogMagnitude(realDirection, logMagnitude);
      const Scalar imaginaryComponent = componentFromLogMagnitude(imaginaryDirection, logMagnitude);
      return Complex(realComponent, imaginaryComponent) + Complex(0.0, sign(imaginaryPart) * M_PI);
    }
    Complex scaledTerm(scaledLeadingTerm);
    Complex scaledSeries(0.0);
    const Scalar absZ = std::abs(z);
    const Scalar termBound = (std::isfinite(absZ) ? std::floor(absZ) + 1.0
                                                  : 1.0 * SpecFunc::MaximumIteration);
    for (UnsignedInteger k = 1; (k <= SpecFunc::MaximumIteration) && (1.0 * k <= termBound); ++k)
    {
      if (!std::isfinite(std::real(scaledTerm)) || !std::isfinite(std::imag(scaledTerm))) break;
      const Complex old(scaledSeries);
      scaledSeries += scaledTerm;
      if (!std::isfinite(std::real(scaledSeries)) || !std::isfinite(std::imag(scaledSeries)))
      {
        scaledSeries = old;
        break;
      }
      if (hasConverged(scaledSeries, old)) break;
      scaledTerm *= (1.0 * k) / z;
    }
    return scaledSeries * std::exp(halfReal) + Complex(0.0, sign(std::imag(z)) * M_PI);
  }
  const Scalar absZ = std::abs(z);
  if (absZ > 2.0 - 1.035 * std::log(SpecFunc::Precision)) return EiAsymptoticSeries(z);
  if ((absZ > 1.0) && ((std::real(z) < 0.0) || (std::abs(std::imag(z)) > 1.0))) return EiContinuedFractionForward(z);
  if (absZ > 0.0) return EiPowerSeries(z);
  return SpecFunc::LogMinScalar;
}

Scalar Ei(const Scalar z)
{
  return std::real(Ei(Complex(z, 0.0)));
}

Complex EiPowerSeries(const Complex & z)
{
  Complex ei(SpecFunc::EulerConstant + std::log(std::abs(z)), std::abs(std::arg(z)) * sign(std::imag(z)));
  Complex tmp(1.0);
  for (UnsignedInteger k = 1; k < SpecFunc::MaximumIteration; ++k)
  {
    tmp *= z / static_cast<Scalar>(k);
    const Complex old(ei);
    ei += tmp / static_cast<Scalar>(k);
    if (hasConverged(ei, old)) break;
  }
  return ei;
}

Scalar EiPowerSeries(const Scalar z)
{
  return real(EiPowerSeries(Complex(z, 0.0)));
}

Complex EiAsymptoticSeries(const Complex & z)
{
  // The asymptotic expansion of Ei misses the branch jump i*pi*sign(Im z)
  Complex ei(0.0, sign(std::imag(z)) * M_PI);
  Complex tmp(std::exp(z) / z);
  const Scalar absZ = std::abs(z);
  // A non-finite argument or term must not turn the loop bound or the
  // convergence test into an infinite loop.
  const Scalar termBound = (std::isfinite(absZ) ? std::floor(absZ) + 1.0
                                                : 1.0 * SpecFunc::MaximumIteration);
  for (UnsignedInteger k = 1; (k <= SpecFunc::MaximumIteration) && (1.0 * k <= termBound); ++k)
  {
    if (!std::isfinite(std::real(tmp)) || !std::isfinite(std::imag(tmp))) break;
    const Complex old(ei);
    ei += tmp;
    if (!std::isfinite(std::real(ei)) || !std::isfinite(std::imag(ei)))
    {
      ei = old;
      break;
    }
    if (hasConverged(ei, old)) break;
    tmp *= (1.0 * k) / z;
  }
  return ei;
}

Scalar EiAsymptoticSeries(const Scalar z)
{
  return std::real(EiAsymptoticSeries(Complex(z, 0.0)));
}

Complex EiContinuedFractionBackward(const Complex & z)
{
  Complex ei(0.0);
  for (UnsignedInteger k = SpecFunc::MaximumIteration; k >= 1; --k)
    ei = - static_cast<Scalar>(k) / (2.0 + (1.0 - z + ei) / static_cast<Scalar>(k));
  return -std::exp(z) / (1.0 - z + ei) + Complex(0.0, sign(std::imag(z)));
}

Scalar EiContinuedFractionBackward(const Scalar z)
{
  return std::real(EiContinuedFractionBackward(Complex(z, 0.0)));
}

Complex EiContinuedFractionForward(const Complex & z)
{
  Complex ei(0.0, sign(std::imag(z)) * M_PI);
  Complex c(0.0);
  Complex d(1.0 / (1.0 - z));
  if (ei != 0.0)
  {
    c = 1.0 / (1.0 - z - std::exp(z) / ei);
    ei *= d / c;
  }
  else
  {
    ei = -d * std::exp(z);
  }
  for (UnsignedInteger k = 1; k <= SpecFunc::MaximumIteration; ++k)
  {
    const Scalar l = 2 * k + 1;
    const Scalar k2 = k * k;
    c = 1.0 / (l - z - k2 * c);
    d = 1.0 / (l - z - k2 * d);
    const Complex old(ei);
    ei *= d / c;
    if (hasConverged(ei, old)) break;
  }
  return ei;
}

Scalar EiContinuedFractionForward(const Scalar z)
{
  return std::real(EiContinuedFractionForward(Complex(z, 0.0)));
}


} // ExponentialIntegralFunctions

END_NAMESPACE_OPENTURNS
