//                                               -*- C++ -*-
/**
 *  @brief Logarithmic characteristic function of the inverse gamma law
 *
 *  This private header is shared by InverseGamma and InverseChiSquare, as
 *  the latter is an InverseGamma law with shape nu/2 and rate 1/2.
 *
 *  For shape k > 0 and rate lambda > 0, the characteristic function of the
 *  inverse gamma law is
 *
 *    phi(x) = 2 w^k K_k(2 w) / Gamma(k),  w = sqrt(-i lambda x),
 *
 *  with the principal square root and K_k the modified Bessel function of
 *  the second kind.  Its principal logarithm is evaluated from
 *  SpecFunc::LogBesselK for moderate arguments.  For large shapes the
 *  normalized Bessel series is summed when its subdominant branch is below
 *  double precision, avoiding cancellation between Gamma(k) and the large
 *  order terms of LogBesselK.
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
#ifndef OPENTURNS_INVERSEGAMMAFUNCTIONS_HXX
#define OPENTURNS_INVERSEGAMMAFUNCTIONS_HXX

#include <algorithm>
#include <cmath>
#include "openturns/OTtypes.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace InverseGammaFunctions
{

// Principal logarithm of the characteristic function of InverseGamma(k, lambda)
inline Complex LogCharacteristicFunction(const Scalar k,
                                         const Scalar lambda,
                                         const Scalar x)
{
  if (x == 0.0) return Complex(0.0);
  // A real-valued random variable satisfies phi(-x) = conjugate(phi(x)).
  if (x < 0.0) return std::conj(LogCharacteristicFunction(k, lambda, -x));
  const Complex argument(0.0, -lambda * x);
  Complex logCF(0.0);
  Bool seriesDone = false;
  if (k >= 10.0)
  {
    // Small to moderate argument series of the normalized CF:
    // phi(x) = sum_{m>=0} (i lambda x)^m Gamma(k - m) / (Gamma(k) m!)
    //        = sum_{m>=0} w^(2m) / (m! (1 - k)_m) + (subdominant branch).
    // The subdominant branch is below double precision when its
    // logarithmic bound is very negative.
    const Scalar logSecondBound = std::log(M_PI)
                                  - SpecFunc::LogGamma(k)
                                  - SpecFunc::LogGamma(k + 1.0)
                                  + k * std::log(lambda * x);
    if (logSecondBound < -40.0)
    {
      const Complex wSquared = argument;
      Complex term(1.0);
      Complex sum(1.0);
      Scalar maxTermAbs = 1.0;
      Bool converged = false;
      Bool illConditioned = false;
      for (UnsignedInteger m = 1; m < SpecFunc::MaximumIteration; ++m)
      {
        const Scalar mScalar = 1.0 * m;
        const Scalar denominator = mScalar * (mScalar - k);
        if (denominator == 0.0)
        {
          illConditioned = true;
          break;
        }
        term *= wSquared / denominator;
        sum += term;
        maxTermAbs = std::max(maxTermAbs, std::abs(term));
        if (std::abs(term) <= 0.5 * SpecFunc::ScalarEpsilon * std::abs(sum))
        {
          converged = true;
          break;
        }
        if (maxTermAbs > 1.0e2 * std::abs(sum))
        {
          illConditioned = true;
          break;
        }
      }
      if (converged && !illConditioned && (std::abs(sum) > 0.0)
          && std::isfinite(sum.real()) && std::isfinite(sum.imag()))
      {
        logCF = std::log(sum);
        seriesDone = true;
      }
    }
  }
  if (!seriesDone)
  {
    const Complex w = std::sqrt(argument);
    logCF = Complex(std::log(2.0), 0.0)
            - Complex(SpecFunc::LogGamma(k), 0.0)
            + k * std::log(w)
            + SpecFunc::LogBesselK(k, 2.0 * w);
  }
  // The characteristic function has modulus at most one; discard positive
  // roundoff of the real part near x = 0.  The complex LogBesselK returns its
  // principal branch, so the sum of principal terms can differ from the
  // principal logarithm by a multiple of 2*pi; reduce the phase to (-pi, pi]
  // so that logCF stays continuous through x = 0.
  const Scalar phase = std::atan2(std::sin(logCF.imag()), std::cos(logCF.imag()));
  logCF = Complex(std::min(0.0, logCF.real()), (phase <= -M_PI) ? M_PI : phase);
  return logCF;
}

} // namespace InverseGammaFunctions

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_INVERSEGAMMAFUNCTIONS_HXX */
