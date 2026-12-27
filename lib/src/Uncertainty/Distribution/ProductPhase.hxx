//                                               -*- C++ -*-
/**
 *  @brief Exact-product phase evaluation for characteristic functions
 *
 *  This private header is shared by Histogram and
 *  MixedHistogramFiniteDiscreteDistribution.  The phase of a product
 *  coordinate * frequency is evaluated from the rounded product and its
 *  error-free residual, so that a large coordinate keeps the fractional
 *  phase of the product.  When the rounded product overflows double, the
 *  phase is reduced modulo 2*pi with wide arithmetic.
 *
 *  Copyright 2026 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *  Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#ifndef OPENTURNS_PRODUCTPHASE_HXX
#define OPENTURNS_PRODUCTPHASE_HXX

#include <cmath>
#include "openturns/OTconfig.hxx"
#include "openturns/OTtypes.hxx"
#include "openturns/Exception.hxx"
#ifdef OPENTURNS_HAVE_BOOST
#include <boost/math/constants/constants.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#endif

BEGIN_NAMESPACE_OPENTURNS

namespace ProductPhase
{

// Evaluate exp(i * coordinate * frequency) with the exact product rounding
// residual as a separate small phase, so nearby products keep their relative
// phase even when the rounded product loses it.
inline Complex Evaluate(const Scalar coordinate, const Scalar frequency)
{
  const Scalar product = coordinate * frequency;
  if (std::isfinite(product))
  {
    const Scalar productError = std::fma(coordinate, frequency, -product);
    if (productError == 0.0) return std::exp(Complex(0.0, product));
    return std::exp(Complex(0.0, product)) * std::exp(Complex(0.0, productError));
  }
  // The product of two finite doubles can overflow double while its phase
  // still has to be reduced modulo 2*pi.  A 700-digit decimal type covers the
  // full double product range and keeps enough digits for the remainder.
#ifdef OPENTURNS_HAVE_BOOST
  using ProductPhaseFloat = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<700>>;
  const ProductPhaseFloat exactProduct = ProductPhaseFloat(coordinate) * ProductPhaseFloat(frequency);
  const ProductPhaseFloat twoPi = 2.0 * boost::math::constants::pi<ProductPhaseFloat>();
  const ProductPhaseFloat remainder = exactProduct
                                      - boost::multiprecision::floor(exactProduct / twoPi) * twoPi;
  const Scalar phase = remainder.convert_to<Scalar>();
  return Complex(std::cos(phase), std::sin(phase));
#else
  // Without Boost, reconstruct the product as the sum of its rounded
  // wide-precision product and the fma residual.  The split recovers about
  // twice the long double precision, and the two phases are added through
  // their trigonometric components without forming the sum.
  const long double wideCoordinate = coordinate;
  const long double wideFrequency = frequency;
  const long double wideProduct = wideCoordinate * wideFrequency;
  if (!std::isfinite(wideProduct))
    throw NotYetImplementedException(HERE)
        << "Error: cannot evaluate a product phase beyond the wide floating-point range without Boost multiprecision";
  const long double productResidual = std::fma(wideCoordinate, wideFrequency, -wideProduct);
  const long double wideReal = std::cos(wideProduct) * std::cos(productResidual)
                               - std::sin(wideProduct) * std::sin(productResidual);
  const long double wideImaginary = std::sin(wideProduct) * std::cos(productResidual)
                                    + std::cos(wideProduct) * std::sin(productResidual);
  return Complex(wideReal, wideImaginary);
#endif
}

} // namespace ProductPhase

END_NAMESPACE_OPENTURNS

#endif
