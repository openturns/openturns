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
#include <algorithm>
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

// Scale one component of a unit phase by exp(logMagnitude) without forming
// the possibly overflowing magnitude first. Exact zero components stay zero
// instead of evaluating infinity times zero.
Scalar scalePhaseComponent(const Scalar component,
                           const Scalar logMagnitude)
{
  if (component == 0.0) return 0.0;
  const Scalar scaledComponent = std::exp(logMagnitude + std::log(std::abs(component)));
  if (scaledComponent == 0.0) return 0.0;
  return (component > 0.0) ? scaledComponent : -scaledComponent;
}

// Complex quotient with the numerator and denominator scaled by their largest
// component, so that neither the product nor the denominator magnitude can
// overflow before the division.
Complex divideComplex(const Complex & numerator,
                      const Complex & denominator)
{
  const Scalar a = std::real(numerator);
  const Scalar b = std::imag(numerator);
  const Scalar c = std::real(denominator);
  const Scalar d = std::imag(denominator);
  const Scalar numeratorScale = std::max(std::abs(a), std::abs(b));
  const Scalar denominatorScale = std::max(std::abs(c), std::abs(d));
  if (numeratorScale == 0.0) return Complex(0.0);
  if (denominatorScale == 0.0) return Complex(SpecFunc::Infinity);
  const Scalar cr = c / denominatorScale;
  const Scalar dr = d / denominatorScale;
  const Scalar scaledSquared = cr * cr + dr * dr;
  if (!std::isfinite(numeratorScale))
  {
    // Preserve the direction of an infinite numerator without forming
    // infinity over infinity.
    if (dr == 0.0) return Complex(a / denominatorScale, b / denominatorScale);
    if (cr == 0.0) return Complex(b / denominatorScale, -a / denominatorScale);
    const Scalar ar = a / denominatorScale;
    const Scalar br = b / denominatorScale;
    return Complex((ar * cr + br * dr) / scaledSquared,
                   (br * cr - ar * dr) / scaledSquared);
  }
  const Scalar ar = a / numeratorScale;
  const Scalar br = b / numeratorScale;
  const Complex normalized((ar * cr + br * dr) / scaledSquared,
                           (br * cr - ar * dr) / scaledSquared);
  return normalized * (numeratorScale / denominatorScale);
}

Complex Ei(const Complex & z)
{
  if (!std::isfinite(std::real(z)) || !std::isfinite(std::imag(z)))
    throw InvalidArgumentException(HERE) << "Error: the argument of the complex exponential integral must be finite, here z=" << z;
  // exp(z) only overflows or underflows through its real part: a large
  // pure imaginary argument must keep the full asymptotic expansion.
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
  const Scalar absZ = std::abs(z);
  const Scalar realPart = std::real(z);
  const Scalar imaginaryPart = std::imag(z);
  Complex tmp;
  if (realPart >= SpecFunc::LogMaxScalar)
  {
    // Form exp(z) / z as exp(Re(z) - log|z|) times two unit complex phases
    // so that a finite value survives even when exp(z) overflows. Each
    // component is scaled independently to keep a representable component
    // when only the combined magnitude overflows.
    // Compute log|z| and z / |z| from components normalized by their maximum
    // magnitude, so that std::abs(z) cannot overflow for huge finite inputs.
    const Scalar maxComponent = std::max(std::abs(realPart), std::abs(imaginaryPart));
    Scalar logModulus = 0.0;
    Scalar realDirection = 0.0;
    Scalar imaginaryDirection = 0.0;
    if (maxComponent > 0.0)
    {
      const Scalar scaledReal = realPart / maxComponent;
      const Scalar scaledImaginary = imaginaryPart / maxComponent;
      const Scalar scaledModulus = std::hypot(scaledReal, scaledImaginary);
      logModulus = std::log(maxComponent) + std::log(scaledModulus);
      realDirection = scaledReal / scaledModulus;
      imaginaryDirection = scaledImaginary / scaledModulus;
    }
    const Scalar logMagnitude = realPart - logModulus;
    const Complex phase(std::cos(imaginaryPart), std::sin(imaginaryPart));
    const Complex inverseDirection(realDirection, -imaginaryDirection);
    const Complex unitDirection = phase * inverseDirection;
    tmp = Complex(scalePhaseComponent(std::real(unitDirection), logMagnitude),
                  scalePhaseComponent(std::imag(unitDirection), logMagnitude));
  }
  else
    tmp = divideComplex(std::exp(z), z);
  // If even the leading term is not representable, do not return the bare
  // branch offset as if it were a converged result.
  if (!std::isfinite(std::real(tmp)) || !std::isfinite(std::imag(tmp)))
    return tmp + ei;
  // A non-finite argument or term must not turn the loop bound or the
  // convergence test into an infinite loop.
  const Scalar termBound = (std::isfinite(absZ) ? std::floor(absZ) + 1.0
                                                : 1.0 * SpecFunc::MaximumIteration);
  for (UnsignedInteger k = 1; (k <= SpecFunc::MaximumIteration) && (1.0 * k <= termBound); ++k)
  {
    if (!std::isfinite(std::real(tmp)) || !std::isfinite(std::imag(tmp))) break;
    const Complex old(ei);
    ei += tmp;
    if (!std::isfinite(std::real(ei)) || !std::isfinite(std::imag(ei))) break;
    if (hasConverged(ei, old)) break;
    tmp = divideComplex(tmp * (1.0 * k), z);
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
