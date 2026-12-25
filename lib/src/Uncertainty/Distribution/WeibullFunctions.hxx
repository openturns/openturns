//                                               -*- C++ -*-
/**
 *  @brief Shared logarithmic characteristic functions for the Weibull
 *         distributions
 *
 *  This private header is shared by WeibullMin and WeibullMax.  The
 *  standard Weibull characteristic function is evaluated in three regimes:
 *  an optimally truncated moment series for small arguments, an optimally
 *  truncated asymptotic expansion for large arguments, and a scaled
 *  rotated-contour integral for the intermediate regime where neither
 *  expansion meets the required accuracy.  For alpha >= 2 the contour is
 *  deformed to a horizontal line through the saddle of the exponent,
 *  completed by a vertical segment from the origin, which avoids the large
 *  cancellation of a ray inside the decay wedge.  The result is returned
 *  directly in the log domain so that no exponentiating and taking a
 *  principal logarithm is needed.
 *
 *  The contour integrand is factored by its largest magnitude before
 *  quadrature.  When the remaining condition number is too large for double
 *  precision, the same scaled integral is evaluated with multiprecision
 *  arithmetic (MPFR when available, or Boost's header-only decimal type) and
 *  a precision escalated according to the measured cancellation.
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
#ifndef OPENTURNS_WEIBULLFUNCTIONS_HXX
#define OPENTURNS_WEIBULLFUNCTIONS_HXX

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include "openturns/OTtypes.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Exception.hxx"
#ifdef OPENTURNS_HAVE_BOOST
#include <boost/math/quadrature/gauss.hpp>
#endif
#if defined(OPENTURNS_HAVE_MPFR) && defined(OPENTURNS_HAVE_BOOST)
#include <boost/multiprecision/mpfr.hpp>
#elif defined(OPENTURNS_HAVE_BOOST)
#include <boost/multiprecision/cpp_dec_float.hpp>
#endif

BEGIN_NAMESPACE_OPENTURNS

namespace WeibullFunctions
{

// Unqualified special functions so that both double and Boost multiprecision
// types are supported through ADL.
template <typename Real>
inline Real RealLog(const Real & value)
{
  using std::log;
  return Real(log(value));
}

template <typename Real>
inline Real RealExp(const Real & value)
{
  using std::exp;
  return Real(exp(value));
}

template <typename Real>
inline Real RealPow(const Real & base, const Real & exponent)
{
  using std::pow;
  return Real(pow(base, exponent));
}

template <typename Real>
inline Real RealCos(const Real & value)
{
  using std::cos;
  return Real(cos(value));
}

template <typename Real>
inline Real RealSin(const Real & value)
{
  using std::sin;
  return Real(sin(value));
}

template <typename Real>
inline Real RealSqrt(const Real & value)
{
  using std::sqrt;
  return Real(sqrt(value));
}

template <typename Real>
inline Real RealAtan2(const Real & y, const Real & x)
{
  using std::atan2;
  return Real(atan2(y, x));
}

// Parameters of a rotated-contour integral.  For shape alpha < 1 the
// substitution y = x^alpha followed by y = s exp(i theta) removes both the
// singularity of the density at the origin and the oscillation of the
// original Fourier integral.  For alpha > 1 the rotation is applied directly
// to x = s exp(i theta), which keeps the density smooth at the origin.
struct ContourParameters
{
  Scalar alpha = 0.0;
  Scalar argument = 0.0;
  Scalar theta = 0.0;
  Scalar cutoff = 1.0;
  Scalar logScale = 0.0;
  Bool directX = true;
};

// Evaluator of the logarithm of the integrand modulus and of its phase.  It
// works for double as well as for multiprecision numbers.
template <typename Real>
struct ContourIntegrand
{
  explicit ContourIntegrand(const ContourParameters & parameters)
    : alpha(Real(parameters.alpha))
    , argument(Real(parameters.argument))
    , theta(Real(parameters.theta))
    , cutoff(Real(parameters.cutoff))
    , directX(parameters.directX)
    , cosTheta(RealCos(theta))
    , sinTheta(RealSin(theta))
  {
    if (directX)
    {
      alphaTheta = alpha * theta;
      cosAlphaTheta = RealCos(alphaTheta);
      sinAlphaTheta = RealSin(alphaTheta);
      inverseAlpha = Real(0);
      scaledTheta = Real(0);
      cosScaledTheta = Real(0);
      sinScaledTheta = Real(0);
    }
    else
    {
      alphaTheta = Real(0);
      cosAlphaTheta = Real(0);
      sinAlphaTheta = Real(0);
      inverseAlpha = Real(1) / alpha;
      scaledTheta = theta / alpha;
      cosScaledTheta = RealCos(scaledTheta);
      sinScaledTheta = RealSin(scaledTheta);
    }
  }

  Real logMagnitude(const Real & s) const
  {
    if (directX)
    {
      if (!(s > Real(0))) return -std::numeric_limits<Real>::infinity();
      const Real power = RealPow(s, alpha);
      return RealLog(alpha) + (alpha - Real(1)) * RealLog(s)
             - argument * sinTheta * s - cosAlphaTheta * power;
    }
    const Real root = (s == Real(0)) ? Real(0) : RealPow(s, inverseAlpha);
    return -argument * sinScaledTheta * root - cosTheta * s;
  }

  Real phase(const Real & s) const
  {
    if (directX)
    {
      const Real power = (s == Real(0)) ? Real(0) : RealPow(s, alpha);
      return alphaTheta + argument * cosTheta * s - sinAlphaTheta * power;
    }
    const Real root = (s == Real(0)) ? Real(0) : RealPow(s, inverseAlpha);
    return theta + argument * cosScaledTheta * root - sinTheta * s;
  }

  Real alpha;
  Real argument;
  Real theta;
  Real cutoff;
  Bool directX;
  Real cosTheta;
  Real sinTheta;
  Real alphaTheta;
  Real cosAlphaTheta;
  Real sinAlphaTheta;
  Real inverseAlpha;
  Real scaledTheta;
  Real cosScaledTheta;
  Real sinScaledTheta;
}; // struct ContourIntegrand

// Gauss-Legendre abscissas and weights on [-1, 1] for 32 nodes.  Only the
// positive abscissas are stored because the rule is symmetric.
inline const Scalar * GaussLegendreAbscissas()
{
  static const Scalar abscissas[16] =
  {
    0.048307665687738316235,
    0.14447196158279649349,
    0.23928736225213707454,
    0.33186860228212764978,
    0.42135127613063534536,
    0.50689990893222939002,
    0.58771575724076232904,
    0.66304426693021520098,
    0.73218211874028968039,
    0.79448379596794240696,
    0.84936761373256997013,
    0.89632115576605212397,
    0.93490607593773968917,
    0.96476225558750643077,
    0.9856115115452683354,
    0.99726386184948156354
  };
  return abscissas;
}

inline const Scalar * GaussLegendreWeights()
{
  static const Scalar weights[16] =
  {
    0.096540088514727800567,
    0.095638720079274859419,
    0.093844399080804565639,
    0.091173878695763884713,
    0.087652093004403811143,
    0.083311924226946755222,
    0.078193895787070306472,
    0.072345794108848506225,
    0.065822222776361846838,
    0.058684093478535547145,
    0.050998059262376176196,
    0.042835898022226680657,
    0.034273862913021433103,
    0.025392065309262059456,
    0.016274394730905670605,
    0.0070186100094700966004
  };
  return weights;
}

// Build the contour parameters and choose the cutoff where the scaled
// integrand modulus has decayed by tailDecay.
inline ContourParameters BuildContourParameters(const Scalar alpha,
                                                const Scalar argument,
                                                const Scalar tailDecay)
{
  ContourParameters parameters;
  parameters.alpha = alpha;
  parameters.argument = argument;
  parameters.directX = (alpha > 1.0);
  parameters.theta = parameters.directX
                     ? std::min(0.25 * M_PI, M_PI / (3.0 * alpha))
                     : std::min(0.25 * M_PI, 0.5 * M_PI * alpha);
  const ContourIntegrand<Scalar> evaluator(parameters);
  if (parameters.directX)
  {
    // Find the maximum of logMagnitude(s) in t = log(s) through its
    // derivative (alpha - 1) - u sin(theta) s - alpha cos(alpha theta) s^alpha.
    const Scalar logArgument = std::log(argument);
    const Scalar logSinTheta = std::log(std::sin(parameters.theta));
    const Scalar logCosAlphaTheta = std::log(std::cos(alpha * parameters.theta));
    const Scalar logAlpha = std::log(alpha);
    auto derivativePositive = [&](const Scalar t)
    {
      Scalar derivative = alpha - 1.0;
      const Scalar logSecondTerm = logArgument + logSinTheta + t;
      if (logSecondTerm > 700.0) return false;
      if (logSecondTerm > -700.0) derivative -= std::exp(logSecondTerm);
      if (derivative <= 0.0) return false;
      const Scalar logThirdTerm = logAlpha + logCosAlphaTheta + alpha * t;
      if (logThirdTerm > 700.0) return false;
      if (logThirdTerm > -700.0) derivative -= std::exp(logThirdTerm);
      return derivative > 0.0;
    };
    Scalar tLower = 0.0;
    Scalar tUpper = 0.0;
    if (derivativePositive(0.0))
    {
      tUpper = 1.0;
      while (derivativePositive(tUpper) && (tUpper < 1000.0)) tUpper += 1.0;
    }
    else
    {
      tLower = -1.0;
      while (!derivativePositive(tLower) && (tLower > -1000.0)) tLower -= 1.0;
    }
    for (UnsignedInteger i = 0; i < 80; ++i)
    {
      const Scalar middle = 0.5 * (tLower + tUpper);
      if (derivativePositive(middle)) tLower = middle;
      else tUpper = middle;
    }
    const Scalar logMaximum = 0.5 * (tLower + tUpper);
    const Scalar maximumS = std::exp(logMaximum);
    parameters.logScale = evaluator.logMagnitude(maximumS);
    const Scalar target = parameters.logScale - tailDecay;
    Scalar tCutUpper = logMaximum + 1.0;
    while ((evaluator.logMagnitude(std::exp(tCutUpper)) > target)
           && (tCutUpper < 700.0))
      tCutUpper += 1.0;
    Scalar tCutLower = logMaximum;
    for (UnsignedInteger i = 0; i < 80; ++i)
    {
      const Scalar middle = 0.5 * (tCutLower + tCutUpper);
      if (evaluator.logMagnitude(std::exp(middle)) > target) tCutLower = middle;
      else tCutUpper = middle;
    }
    parameters.cutoff = std::exp(0.5 * (tCutLower + tCutUpper));
  }
  else
  {
    parameters.logScale = 0.0;
    const Scalar logFirstScale = alpha
                                 * (std::log(tailDecay)
                                    - std::log(argument)
                                    - std::log(std::sin(parameters.theta / alpha)));
    const Scalar logSecondScale = std::log(tailDecay / std::cos(parameters.theta));
    const Scalar logCutoff = std::min(logFirstScale, logSecondScale);
    parameters.cutoff = std::exp(logCutoff);
  }
  return parameters;
}

// Map t in [0, 1] to the contour variable s = cutoff t^8.  The power map
// clusters nodes near the endpoint s = 0.
inline Scalar ContourSFromT(const Scalar cutoff, const Scalar t)
{
  const Scalar squared = t * t;
  const Scalar fourth = squared * squared;
  return cutoff * fourth * fourth;
}

// Decide whether a panel in t needs to be split according to its phase and
// magnitude variations.
inline Bool ContourPanelNeedsSplit(const ContourIntegrand<Scalar> & evaluator,
                                   const Scalar lower,
                                   const Scalar upper)
{
  static const Scalar sampleFractions[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
  Scalar minimumPhase = SpecFunc::Infinity;
  Scalar maximumPhase = -SpecFunc::Infinity;
  Scalar minimumLogMagnitude = SpecFunc::Infinity;
  Scalar maximumLogMagnitude = -SpecFunc::Infinity;
  UnsignedInteger logarithmCount = 0;
  for (UnsignedInteger i = 0; i < 5; ++i)
  {
    const Scalar t = lower + (upper - lower) * sampleFractions[i];
    const Scalar s = ContourSFromT(evaluator.cutoff, t);
    const Scalar phase = evaluator.phase(s);
    if (std::isfinite(phase))
    {
      minimumPhase = std::min(minimumPhase, phase);
      maximumPhase = std::max(maximumPhase, phase);
    }
    if (!evaluator.directX || (s > 0.0))
    {
      const Scalar logMagnitude = evaluator.logMagnitude(s);
      if (std::isfinite(logMagnitude))
      {
        minimumLogMagnitude = std::min(minimumLogMagnitude, logMagnitude);
        maximumLogMagnitude = std::max(maximumLogMagnitude, logMagnitude);
        ++logarithmCount;
      }
    }
  }
  const Scalar phaseRange = maximumPhase - minimumPhase;
  const Scalar logarithmRange = (logarithmCount > 1)
                                ? (maximumLogMagnitude - minimumLogMagnitude)
                                : 0.0;
  return (phaseRange > 8.0) || (logarithmRange > 30.0);
}

// Scaled rotated-contour integral in double precision.
inline void IntegrateScalarPanel(const ContourParameters & parameters,
                                 const ContourIntegrand<Scalar> & evaluator,
                                 const Scalar lower,
                                 const Scalar upper,
                                 const UnsignedInteger depth,
                                 Scalar & realSum,
                                 Scalar & imaginarySum,
                                 Scalar & absoluteSum)
{
  if ((depth < 40) && ContourPanelNeedsSplit(evaluator, lower, upper))
  {
    const Scalar middle = 0.5 * (lower + upper);
    IntegrateScalarPanel(parameters, evaluator, lower, middle, depth + 1,
                         realSum, imaginarySum, absoluteSum);
    IntegrateScalarPanel(parameters, evaluator, middle, upper, depth + 1,
                         realSum, imaginarySum, absoluteSum);
    return;
  }
  const Scalar * abscissas = GaussLegendreAbscissas();
  const Scalar * weights = GaussLegendreWeights();
  const Scalar middle = 0.5 * (lower + upper);
  const Scalar half = 0.5 * (upper - lower);
  Scalar panelReal = 0.0;
  Scalar panelImaginary = 0.0;
  Scalar panelAbsolute = 0.0;
  for (UnsignedInteger node = 0; node < 16; ++node)
  {
    for (UnsignedInteger branch = 0; branch < 2; ++branch)
    {
      const Scalar signedAbscissa = (branch == 0)
                                    ? -abscissas[node] : abscissas[node];
      const Scalar t = middle + half * signedAbscissa;
      if (!(t > 0.0)) continue;
      const Scalar squared = t * t;
      const Scalar fourth = squared * squared;
      const Scalar seventh = fourth * squared * t;
      const Scalar eighth = fourth * fourth;
      const Scalar s = parameters.cutoff * eighth;
      if (parameters.directX && !(s > 0.0)) continue;
      const Scalar logMagnitude = evaluator.logMagnitude(s);
      const Scalar scaledLogMagnitude = logMagnitude - parameters.logScale;
      if (scaledLogMagnitude <= -745.0) continue;
      const Scalar scaledMagnitude = std::exp(scaledLogMagnitude);
      if (!(scaledMagnitude > 0.0)) continue;
      const Scalar phase = evaluator.phase(s);
      const Scalar jacobian = 8.0 * parameters.cutoff * seventh;
      const Scalar contribution = scaledMagnitude * jacobian * half * weights[node];
      panelReal += contribution * std::cos(phase);
      panelImaginary += contribution * std::sin(phase);
      panelAbsolute += contribution;
    }
  }
  realSum += panelReal;
  imaginarySum += panelImaginary;
  absoluteSum += panelAbsolute;
}

// Compute the logarithm of the integral when double precision is sufficient.
// The condition estimate is the ratio of the absolute integral of the scaled
// modulus to the modulus of the integral.
inline Bool ScaledContourLogarithm(const ContourParameters & parameters,
                                   Complex & logValue,
                                   Scalar & condition)
{
  const ContourIntegrand<Scalar> evaluator(parameters);
  Scalar realSum = 0.0;
  Scalar imaginarySum = 0.0;
  Scalar absoluteSum = 0.0;
  IntegrateScalarPanel(parameters, evaluator, 0.0, 1.0, 0,
                       realSum, imaginarySum, absoluteSum);
  const Scalar magnitude = std::hypot(realSum, imaginarySum);
  if (!(magnitude > 0.0) || !std::isfinite(magnitude) || !std::isfinite(absoluteSum))
  {
    condition = SpecFunc::Infinity;
    return false;
  }
  condition = absoluteSum / magnitude;
  // The rounding error of a double-precision quadrature is bounded by
  // roughly condition * epsilon.  Requiring condition <= 100 keeps the
  // absolute error of the returned logarithm well below 1e-13; larger
  // cancellations are delegated to the multiprecision path below.
  if (!(condition <= 100.0))
    return false;
  logValue = Complex(parameters.logScale + std::log(magnitude),
                     std::atan2(imaginarySum, realSum));
  return true;
}

// Evaluator of the logarithm of the integrand modulus and of its phase along
// the horizontal contour x = r + i Y (r >= 0) completed by the vertical
// segment x = i y (0 <= y <= Y).  For alpha >= 2 this contour passes through
// the saddle of the exponent i u x - x^alpha and avoids the large cancellation
// of a ray that stays inside the decay wedge.
struct HorizontalContourEvaluator
{
  HorizontalContourEvaluator(const Scalar alpha,
                             const Scalar argument,
                             const Scalar height)
    : alpha_(alpha)
    , argument_(argument)
    , height_(height)
    , logAlpha_(std::log(alpha))
    , cosAlphaPiOver2_(std::cos(0.5 * M_PI * alpha))
    , sinAlphaPiOver2_(std::sin(0.5 * M_PI * alpha))
    , valid_(true)
  {
    // Nothing to do
  }

  Scalar horizontalLogMagnitude(const Scalar r)
  {
    const Scalar modulus = std::hypot(r, height_);
    if (!(modulus > 0.0))
    {
      valid_ = false;
      return -SpecFunc::Infinity;
    }
    const Scalar logModulus = std::log(modulus);
    const Scalar angle = std::atan2(height_, r);
    const Scalar alphaLogModulus = alpha_ * logModulus;
    if (alphaLogModulus > 700.0)
    {
      const Scalar cosAlphaAngle = std::cos(alpha_ * angle);
      if (cosAlphaAngle > 0.0) return -SpecFunc::Infinity;
      if (cosAlphaAngle < 0.0)
      {
        valid_ = false;
        return SpecFunc::Infinity;
      }
      return logAlpha_ + (alpha_ - 1.0) * logModulus
             - argument_ * height_;
    }
    const Scalar power = std::exp(alphaLogModulus);
    const Scalar realPower = power * std::cos(alpha_ * angle);
    return logAlpha_ + (alpha_ - 1.0) * logModulus
           - realPower - argument_ * height_;
  }

  Scalar horizontalPhase(const Scalar r)
  {
    const Scalar modulus = std::hypot(r, height_);
    if (!(modulus > 0.0))
    {
      valid_ = false;
      return 0.0;
    }
    const Scalar logModulus = std::log(modulus);
    const Scalar angle = std::atan2(height_, r);
    const Scalar alphaLogModulus = alpha_ * logModulus;
    if (alphaLogModulus > 700.0)
    {
      valid_ = false;
      return 0.0;
    }
    const Scalar power = std::exp(alphaLogModulus);
    const Scalar imaginaryPower = power * std::sin(alpha_ * angle);
    return (alpha_ - 1.0) * angle - imaginaryPower + argument_ * r;
  }

  Scalar verticalLogMagnitude(const Scalar y)
  {
    if (!(y > 0.0)) return -SpecFunc::Infinity;
    const Scalar logY = std::log(y);
    const Scalar alphaLogY = alpha_ * logY;
    if (alphaLogY > 700.0)
    {
      if (cosAlphaPiOver2_ > 0.0) return -SpecFunc::Infinity;
      if (cosAlphaPiOver2_ < 0.0)
      {
        valid_ = false;
        return SpecFunc::Infinity;
      }
      return logAlpha_ + (alpha_ - 1.0) * logY - argument_ * y;
    }
    const Scalar power = std::exp(alphaLogY);
    const Scalar realPower = power * cosAlphaPiOver2_;
    return logAlpha_ + (alpha_ - 1.0) * logY
           - realPower - argument_ * y;
  }

  Scalar verticalPhase(const Scalar y)
  {
    if (!(y > 0.0)) return 0.0;
    const Scalar logY = std::log(y);
    const Scalar alphaLogY = alpha_ * logY;
    if (alphaLogY > 700.0)
    {
      valid_ = false;
      return 0.0;
    }
    const Scalar power = std::exp(alphaLogY);
    const Scalar imaginaryPower = power * sinAlphaPiOver2_;
    // The phase includes the factor i from dx = i dy.
    return 0.5 * M_PI * alpha_ - imaginaryPower;
  }

  Scalar alpha_;
  Scalar argument_;
  Scalar height_;
  Scalar logAlpha_;
  Scalar cosAlphaPiOver2_;
  Scalar sinAlphaPiOver2_;
  Bool valid_;
}; // struct HorizontalContourEvaluator

// Derivative of the vertical log-magnitude with respect to y.
inline Scalar VerticalLogMagnitudeDerivative(const HorizontalContourEvaluator & evaluator,
                                             const Scalar y)
{
  if (!(y > 0.0)) return SpecFunc::Infinity;
  const Scalar alpha = evaluator.alpha_;
  const Scalar firstTerm = (alpha - 1.0) / y;
  const Scalar logTerm = evaluator.logAlpha_ + (alpha - 1.0) * std::log(y);
  Scalar secondTerm = 0.0;
  if (logTerm > 700.0)
  {
    if (evaluator.cosAlphaPiOver2_ > 0.0) secondTerm = SpecFunc::Infinity;
    else if (evaluator.cosAlphaPiOver2_ < 0.0) secondTerm = -SpecFunc::Infinity;
  }
  else
  {
    secondTerm = evaluator.cosAlphaPiOver2_ * std::exp(logTerm);
  }
  return firstTerm - secondTerm - evaluator.argument_;
}

// Locate the maximum of the horizontal log-magnitude by a coarse scan
// followed by a golden-section refinement.
inline Bool FindHorizontalMaximum(HorizontalContourEvaluator & evaluator,
                                  const Scalar radius,
                                  Scalar & peak,
                                  Scalar & maximum)
{
  const Scalar upper = std::max(4.0 * radius, 2.0);
  const UnsignedInteger sampleCount = 400;
  Scalar bestLogMagnitude = -SpecFunc::Infinity;
  Scalar bestR = 0.0;
  for (UnsignedInteger i = 0; i <= sampleCount; ++i)
  {
    const Scalar r = upper * (1.0 * i) / (1.0 * sampleCount);
    const Scalar logMagnitude = evaluator.horizontalLogMagnitude(r);
    if (!evaluator.valid_) return false;
    if (logMagnitude > bestLogMagnitude)
    {
      bestLogMagnitude = logMagnitude;
      bestR = r;
    }
  }
  if (!std::isfinite(bestLogMagnitude)) return false;
  const Scalar spacing = upper / (1.0 * sampleCount);
  Scalar lower = std::max(0.0, bestR - spacing);
  Scalar bracketUpper = std::min(upper, bestR + spacing);
  const Scalar golden = 0.5 * (std::sqrt(5.0) - 1.0);
  Scalar left = bracketUpper - golden * (bracketUpper - lower);
  Scalar right = lower + golden * (bracketUpper - lower);
  Scalar leftValue = evaluator.horizontalLogMagnitude(left);
  Scalar rightValue = evaluator.horizontalLogMagnitude(right);
  if (!evaluator.valid_) return false;
  for (UnsignedInteger iteration = 0; iteration < 80; ++iteration)
  {
    if (leftValue > rightValue)
    {
      bracketUpper = right;
      right = left;
      rightValue = leftValue;
      left = bracketUpper - golden * (bracketUpper - lower);
      leftValue = evaluator.horizontalLogMagnitude(left);
    }
    else
    {
      lower = left;
      left = right;
      leftValue = rightValue;
      right = lower + golden * (bracketUpper - lower);
      rightValue = evaluator.horizontalLogMagnitude(right);
    }
    if (!evaluator.valid_) return false;
  }
  peak = 0.5 * (lower + bracketUpper);
  maximum = evaluator.horizontalLogMagnitude(peak);
  return evaluator.valid_ && std::isfinite(maximum);
}

// Locate the maximum of the vertical log-magnitude on [0, height].  The
// derivative has at most two roots, so the global maximum is either the
// interior local maximum or the endpoint height.
inline Bool FindVerticalMaximum(HorizontalContourEvaluator & evaluator,
                                const Scalar height,
                                Scalar & peak,
                                Scalar & maximum,
                                Scalar & secondaryPeak)
{
  const Scalar alpha = evaluator.alpha_;
  const Scalar cosAlphaPiOver2 = evaluator.cosAlphaPiOver2_;
  Scalar interiorPeak = height;
  Bool hasInteriorPeak = false;
  if (cosAlphaPiOver2 >= 0.0)
  {
    if (VerticalLogMagnitudeDerivative(evaluator, height) < 0.0)
    {
      Scalar lower = 0.0;
      Scalar upper = height;
      for (UnsignedInteger i = 0; i < 80; ++i)
      {
        const Scalar middle = 0.5 * (lower + upper);
        if (VerticalLogMagnitudeDerivative(evaluator, middle) > 0.0) lower = middle;
        else upper = middle;
      }
      interiorPeak = 0.5 * (lower + upper);
      hasInteriorPeak = true;
    }
  }
  else
  {
    const Scalar d = -cosAlphaPiOver2;
    const Scalar logYMin = -std::log(d * alpha) / alpha;
    const Scalar yMin = std::exp(logYMin);
    if ((yMin > height)
        || (VerticalLogMagnitudeDerivative(evaluator, yMin) >= 0.0))
    {
      if (VerticalLogMagnitudeDerivative(evaluator, height) < 0.0)
      {
        Scalar lower = 0.0;
        Scalar upper = height;
        for (UnsignedInteger i = 0; i < 80; ++i)
        {
          const Scalar middle = 0.5 * (lower + upper);
          if (VerticalLogMagnitudeDerivative(evaluator, middle) > 0.0) lower = middle;
          else upper = middle;
        }
        interiorPeak = 0.5 * (lower + upper);
        hasInteriorPeak = true;
      }
    }
    else
    {
      Scalar lower = 0.0;
      Scalar upper = yMin;
      for (UnsignedInteger i = 0; i < 80; ++i)
      {
        const Scalar middle = 0.5 * (lower + upper);
        if (VerticalLogMagnitudeDerivative(evaluator, middle) > 0.0) lower = middle;
        else upper = middle;
      }
      interiorPeak = 0.5 * (lower + upper);
      hasInteriorPeak = true;
    }
  }
  const Scalar interiorValue = evaluator.verticalLogMagnitude(interiorPeak);
  const Scalar endpointValue = evaluator.verticalLogMagnitude(height);
  if (!evaluator.valid_) return false;
  if (endpointValue > interiorValue)
  {
    peak = height;
    maximum = endpointValue;
    secondaryPeak = (hasInteriorPeak && (interiorValue >= endpointValue - 60.0))
                    ? interiorPeak : -1.0;
  }
  else
  {
    peak = interiorPeak;
    maximum = interiorValue;
    secondaryPeak = (endpointValue >= interiorValue - 60.0) ? height : -1.0;
  }
  return std::isfinite(maximum);
}

// Find the interval around the horizontal peak where the scaled integrand
// modulus exceeds exp(-tailDecay).
inline Bool FindHorizontalSupport(HorizontalContourEvaluator & evaluator,
                                  const Scalar peak,
                                  const Scalar logScale,
                                  const Scalar tailDecay,
                                  Scalar & lower,
                                  Scalar & upper)
{
  const Scalar target = logScale - tailDecay;
  Scalar right = std::max(peak, 1.0e-12);
  Scalar step = std::max(0.1 * peak, 1.0e-6);
  Scalar rightLogMagnitude = evaluator.horizontalLogMagnitude(right);
  if (!evaluator.valid_) return false;
  UnsignedInteger iteration = 0;
  while ((rightLogMagnitude > target) && (iteration < 200))
  {
    right += step;
    step *= 1.5;
    rightLogMagnitude = evaluator.horizontalLogMagnitude(right);
    if (!evaluator.valid_) return false;
    ++iteration;
  }
  if (rightLogMagnitude > target) return false;
  upper = right;
  const Scalar zeroLogMagnitude = evaluator.horizontalLogMagnitude(0.0);
  if (!evaluator.valid_) return false;
  if (zeroLogMagnitude < target)
  {
    Scalar leftLower = 0.0;
    Scalar leftUpper = peak;
    for (UnsignedInteger i = 0; i < 80; ++i)
    {
      const Scalar middle = 0.5 * (leftLower + leftUpper);
      const Scalar logMagnitude = evaluator.horizontalLogMagnitude(middle);
      if (!evaluator.valid_) return false;
      if (logMagnitude < target) leftLower = middle;
      else leftUpper = middle;
    }
    lower = leftUpper;
  }
  else
  {
    lower = 0.0;
  }
  return true;
}

// Adaptive Gauss-Legendre integration of one segment of the horizontal
// contour.  The vertical segment carries the extra phase pi/2 from dx = i dy.
inline void IntegrateHorizontalPanel(HorizontalContourEvaluator & evaluator,
                                     const Bool vertical,
                                     const Scalar lower,
                                     const Scalar upper,
                                     const UnsignedInteger depth,
                                     const Scalar peak1,
                                     const Scalar peak2,
                                     const Scalar logScale,
                                     Scalar & realSum,
                                     Scalar & imaginarySum,
                                     Scalar & absoluteSum)
{
  if (!evaluator.valid_) return;
  static const Scalar sampleFractions[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
  Scalar minimumPhase = SpecFunc::Infinity;
  Scalar maximumPhase = -SpecFunc::Infinity;
  Scalar minimumLogMagnitude = SpecFunc::Infinity;
  Scalar maximumLogMagnitude = -SpecFunc::Infinity;
  UnsignedInteger logarithmCount = 0;
  for (UnsignedInteger i = 0; i < 5; ++i)
  {
    const Scalar p = lower + (upper - lower) * sampleFractions[i];
    if (vertical && !(p > 0.0)) continue;
    Scalar logMagnitude;
    Scalar phase;
    if (vertical)
    {
      logMagnitude = evaluator.verticalLogMagnitude(p);
      phase = evaluator.verticalPhase(p);
    }
    else
    {
      logMagnitude = evaluator.horizontalLogMagnitude(p);
      phase = evaluator.horizontalPhase(p);
    }
    if (!evaluator.valid_) return;
    if (std::isfinite(phase))
    {
      minimumPhase = std::min(minimumPhase, phase);
      maximumPhase = std::max(maximumPhase, phase);
    }
    if (std::isfinite(logMagnitude))
    {
      minimumLogMagnitude = std::min(minimumLogMagnitude, logMagnitude);
      maximumLogMagnitude = std::max(maximumLogMagnitude, logMagnitude);
      ++logarithmCount;
    }
  }
  if (logarithmCount == 0) return;
  const Bool protectedPanel = ((lower <= peak1) && (peak1 <= upper))
                              || ((peak2 >= 0.0) && (lower <= peak2) && (peak2 <= upper));
  if ((maximumLogMagnitude < logScale - 60.0) && !protectedPanel) return;
  const Scalar phaseRange = maximumPhase - minimumPhase;
  const Scalar logarithmRange = (logarithmCount > 1)
                                ? (maximumLogMagnitude - minimumLogMagnitude)
                                : 0.0;
  if ((depth < 40) && ((phaseRange > 8.0) || (logarithmRange > 30.0)))
  {
    const Scalar middle = 0.5 * (lower + upper);
    IntegrateHorizontalPanel(evaluator, vertical, lower, middle, depth + 1,
                             peak1, peak2, logScale,
                             realSum, imaginarySum, absoluteSum);
    IntegrateHorizontalPanel(evaluator, vertical, middle, upper, depth + 1,
                             peak1, peak2, logScale,
                             realSum, imaginarySum, absoluteSum);
    return;
  }
  const Scalar * abscissas = GaussLegendreAbscissas();
  const Scalar * weights = GaussLegendreWeights();
  const Scalar middle = 0.5 * (lower + upper);
  const Scalar half = 0.5 * (upper - lower);
  Scalar panelReal = 0.0;
  Scalar panelImaginary = 0.0;
  Scalar panelAbsolute = 0.0;
  for (UnsignedInteger node = 0; node < 16; ++node)
  {
    for (UnsignedInteger branch = 0; branch < 2; ++branch)
    {
      const Scalar signedAbscissa = (branch == 0)
                                    ? -abscissas[node] : abscissas[node];
      const Scalar p = middle + half * signedAbscissa;
      if (vertical && !(p > 0.0)) continue;
      Scalar logMagnitude;
      Scalar phase;
      if (vertical)
      {
        logMagnitude = evaluator.verticalLogMagnitude(p);
        phase = evaluator.verticalPhase(p);
      }
      else
      {
        logMagnitude = evaluator.horizontalLogMagnitude(p);
        phase = evaluator.horizontalPhase(p);
      }
      if (!evaluator.valid_) return;
      const Scalar scaledLogMagnitude = logMagnitude - logScale;
      if (scaledLogMagnitude <= -745.0) continue;
      const Scalar scaledMagnitude = std::exp(scaledLogMagnitude);
      if (!(scaledMagnitude > 0.0)) continue;
      const Scalar reducedPhase = std::remainder(phase, 2.0 * M_PI);
      const Scalar contribution = scaledMagnitude * half * weights[node];
      panelReal += contribution * std::cos(reducedPhase);
      panelImaginary += contribution * std::sin(reducedPhase);
      panelAbsolute += contribution;
    }
  }
  realSum += panelReal;
  imaginarySum += panelImaginary;
  absoluteSum += panelAbsolute;
}

// Horizontal contour integral for alpha >= 2.  The contour is the vertical
// segment from 0 to i Y followed by the horizontal line x = r + i Y, where
// Y is the imaginary part of the saddle x_s = (i u / alpha)^(1 / (alpha - 1)).
inline Bool HorizontalContourLogarithm(const Scalar alpha,
                                       const Scalar argument,
                                       Complex & logValue)
{
  if (!(alpha >= 2.0)) return false;
  if (!(argument > 0.0)) return false;
  const Scalar logRadius = std::log(argument / alpha) / (alpha - 1.0);
  if (!(logRadius > -700.0) || !(logRadius < 700.0)) return false;
  const Scalar radius = std::exp(logRadius);
  const Scalar saddleAngle = 0.5 * M_PI / (alpha - 1.0);
  const Scalar height = radius * std::sin(saddleAngle);
  if (!(height > 0.0) || !std::isfinite(height)) return false;
  HorizontalContourEvaluator evaluator(alpha, argument, height);
  Scalar horizontalPeak = 0.0;
  Scalar horizontalMaximum = -SpecFunc::Infinity;
  if (!FindHorizontalMaximum(evaluator, radius, horizontalPeak, horizontalMaximum))
    return false;
  Scalar verticalPeak = 0.0;
  Scalar verticalMaximum = -SpecFunc::Infinity;
  Scalar verticalSecondaryPeak = -1.0;
  if (!FindVerticalMaximum(evaluator, height, verticalPeak, verticalMaximum,
                           verticalSecondaryPeak))
    return false;
  const Scalar logScale = std::max(horizontalMaximum, verticalMaximum);
  if (!std::isfinite(logScale)) return false;
  Scalar realSum = 0.0;
  Scalar imaginarySum = 0.0;
  Scalar absoluteSum = 0.0;
  if (horizontalMaximum >= logScale - 60.0)
  {
    Scalar lower = 0.0;
    Scalar upper = 0.0;
    if (!FindHorizontalSupport(evaluator, horizontalPeak, logScale, 80.0,
                               lower, upper))
      return false;
    IntegrateHorizontalPanel(evaluator, false, lower, upper, 0,
                             horizontalPeak, -1.0, logScale,
                             realSum, imaginarySum, absoluteSum);
    if (!evaluator.valid_) return false;
  }
  if (verticalMaximum >= logScale - 60.0)
  {
    IntegrateHorizontalPanel(evaluator, true, 0.0, height, 0,
                             verticalPeak, verticalSecondaryPeak, logScale,
                             realSum, imaginarySum, absoluteSum);
    if (!evaluator.valid_) return false;
  }
  const Scalar magnitude = std::hypot(realSum, imaginarySum);
  if (!(magnitude > 0.0) || !std::isfinite(magnitude) || !std::isfinite(absoluteSum))
    return false;
  const Scalar condition = absoluteSum / magnitude;
  // The quadrature error is bounded by roughly condition * epsilon times the
  // square root of the number of panels; 1e4 keeps it well below 1e-9.
  if (!(condition <= 1.0e4)) return false;
  logValue = Complex(logScale + std::log(magnitude),
                     std::atan2(imaginarySum, realSum));
  return true;
}

// Multiprecision scaled rotated-contour integral.  The cancellation is
// measured in natural-log units so that the caller can check that the
// precision is sufficient.
#if defined(OPENTURNS_HAVE_BOOST)
template <typename Real>
inline void IntegratePrecisionPanel(const ContourParameters & parameters,
                                    const ContourIntegrand<Scalar> & scalarEvaluator,
                                    const ContourIntegrand<Real> & evaluator,
                                    const Scalar lower,
                                    const Scalar upper,
                                    const UnsignedInteger depth,
                                    Real & realSum,
                                    Real & imaginarySum,
                                    Real & absoluteSum)
{
  if ((depth < 40) && ContourPanelNeedsSplit(scalarEvaluator, lower, upper))
  {
    const Scalar middle = 0.5 * (lower + upper);
    IntegratePrecisionPanel(parameters, scalarEvaluator, evaluator,
                            lower, middle, depth + 1,
                            realSum, imaginarySum, absoluteSum);
    IntegratePrecisionPanel(parameters, scalarEvaluator, evaluator,
                            middle, upper, depth + 1,
                            realSum, imaginarySum, absoluteSum);
    return;
  }
  typedef boost::math::quadrature::gauss<Real, 32> QuadratureRule;
  const auto & abscissas = QuadratureRule::abscissa();
  const auto & weights = QuadratureRule::weights();
  const Real middle = (Real(lower) + Real(upper)) * Real(0.5);
  const Real half = (Real(upper) - Real(lower)) * Real(0.5);
  const Real cutoff = Real(parameters.cutoff);
  const Real logScale = Real(parameters.logScale);
  Real panelReal = 0;
  Real panelImaginary = 0;
  Real panelAbsolute = 0;
  for (std::size_t node = 0; node < abscissas.size(); ++node)
  {
    for (UnsignedInteger branch = 0; branch < 2; ++branch)
    {
      const Real signedAbscissa = (branch == 0)
                                  ? -abscissas[node] : abscissas[node];
      const Real t = middle + half * signedAbscissa;
      if (!(t > Real(0))) continue;
      const Real squared = t * t;
      const Real fourth = squared * squared;
      const Real seventh = fourth * squared * t;
      const Real eighth = fourth * fourth;
      const Real s = cutoff * eighth;
      if (parameters.directX && !(s > Real(0))) continue;
      const Real logMagnitude = evaluator.logMagnitude(s);
      const Real scaledMagnitude = RealExp<Real>(logMagnitude - logScale);
      if (scaledMagnitude == Real(0)) continue;
      const Real phase = evaluator.phase(s);
      const Real jacobian = Real(8) * cutoff * seventh;
      const Real contribution = scaledMagnitude * jacobian * half * weights[node];
      panelReal += contribution * RealCos(phase);
      panelImaginary += contribution * RealSin(phase);
      panelAbsolute += contribution;
    }
  }
  realSum += panelReal;
  imaginarySum += panelImaginary;
  absoluteSum += panelAbsolute;
}

template <typename Real>
inline Bool PrecisionContourLogarithm(const ContourParameters & parameters,
                                      Complex & logValue,
                                      Scalar & cancellation)
{
  const ContourIntegrand<Scalar> scalarEvaluator(parameters);
  const ContourIntegrand<Real> evaluator(parameters);
  Real realSum = 0;
  Real imaginarySum = 0;
  Real absoluteSum = 0;
  IntegratePrecisionPanel(parameters, scalarEvaluator, evaluator,
                          0.0, 1.0, 0, realSum, imaginarySum, absoluteSum);
  const Real magnitude = RealSqrt<Real>(realSum * realSum + imaginarySum * imaginarySum);
  if (!(magnitude > Real(0)) || !(absoluteSum > Real(0)))
  {
    cancellation = SpecFunc::Infinity;
    return false;
  }
  const Real logMagnitude = RealLog(magnitude);
  const Real fullLog = Real(parameters.logScale) + logMagnitude;
  const Real fullPhase = RealAtan2(imaginarySum, realSum);
  // Number of natural-log units lost to cancellation, measured against the
  // integral of the modulus.
  cancellation = (RealLog(absoluteSum) - logMagnitude).template convert_to<Scalar>();
  logValue = Complex(fullLog.template convert_to<Scalar>(),
                     fullPhase.template convert_to<Scalar>());
  return true;
}
#endif

// Moment expansion phi(u) = sum_{r>=0} (i u)^r Gamma(1 + r / alpha) / r!
// used for small arguments.  It is truncated at the smallest term and is
// accepted only when the cancellation level is compatible with double
// precision.
inline Bool MomentExpansion(const Scalar alpha,
                            const Scalar argument,
                            const Scalar tolerance,
                            Complex & logValue)
{
  const Scalar logArgument = std::log(argument);
  const Scalar maxMagnitude = 1.0e3;
  const Scalar logMaxMagnitude = std::log(maxMagnitude);
  Complex sum(1.0);
  Scalar maxTerm = 1.0;
  Scalar previousMagnitude = 1.0;
  for (UnsignedInteger r = 1; r < SpecFunc::MaximumIteration; ++r)
  {
    const Scalar order = 1.0 * r;
    const Scalar logMagnitude = order * logArgument
                                + SpecFunc::LogGamma(1.0 + order / alpha)
                                - SpecFunc::LogGamma(order + 1.0);
    if (logMagnitude > logMaxMagnitude) return false;
    const Scalar magnitude = std::exp(logMagnitude);
    if (magnitude > previousMagnitude)
    {
      // The terms have reached their minimum: the truncation error is of
      // the order of the first omitted term.
      const Scalar sumModulus = std::abs(sum);
      if ((magnitude <= tolerance * sumModulus) && (maxTerm <= 100.0 * sumModulus))
      {
        logValue = Complex(std::log(sumModulus), std::arg(sum));
        return true;
      }
      return false;
    }
    Complex term;
    switch (r % 4)
    {
      case 0:
        term = Complex(magnitude, 0.0);
        break;
      case 1:
        term = Complex(0.0, magnitude);
        break;
      case 2:
        term = Complex(-magnitude, 0.0);
        break;
      default:
        term = Complex(0.0, -magnitude);
        break;
    }
    sum += term;
    maxTerm = std::max(maxTerm, magnitude);
    if (maxTerm > maxMagnitude) return false;
    const Scalar sumModulus = std::abs(sum);
    if (magnitude <= tolerance * sumModulus)
    {
      // Estimate the remainder from the next term when it decreases.
      const Scalar nextLogMagnitude = (order + 1.0) * logArgument
                                      + SpecFunc::LogGamma(1.0 + (order + 1.0) / alpha)
                                      - SpecFunc::LogGamma(order + 2.0);
      const Scalar logRatio = nextLogMagnitude - logMagnitude;
      Scalar remainder = magnitude;
      if (logRatio < 0.0)
      {
        const Scalar ratio = std::exp(logRatio);
        if (alpha > 1.0)
          remainder = magnitude * ratio / (1.0 - ratio);
      }
      if ((remainder <= tolerance * sumModulus) && (maxTerm <= 100.0 * sumModulus))
      {
        logValue = Complex(std::log(sumModulus), std::arg(sum));
        return true;
      }
    }
    previousMagnitude = magnitude;
  }
  return false;
}

// For alpha > 1 the asymptotic series is divergent and a saddle point of the
// exponent i u x - x^alpha may contribute a non-perturbative remainder of
// order exp(Re[(alpha - 1) (i u / alpha)^{alpha / (alpha - 1)}]) times its
// steepest-descent prefactor.  For 1 < alpha < 2 the saddle lies in the left
// half-plane (or on the branch cut at alpha = 2) and does not contribute; for
// alpha >= 2 its real part is nonpositive and its contribution is bounded by
// the full Gaussian estimate used below.  The expansion is accepted only when
// both the truncation error and this contribution are small compared with
// the retained value.
inline Bool AsymptoticRemainderNegligible(const Scalar alpha,
                                          const Scalar argument,
                                          const Scalar logSum,
                                          const Scalar tolerance)
{
  if (alpha < 1.0) return true;
  if (alpha < 2.0) return true;
  const Scalar exponent = alpha / (alpha - 1.0);
  const Scalar angle = 0.5 * M_PI * exponent;
  const Scalar cosAngle = std::cos(angle);
  if (!(cosAngle < 0.0)) return false;
  const Scalar logRatio = std::log(argument / alpha);
  const Scalar logSaddleReMagnitude = std::log(alpha - 1.0)
                                      + exponent * logRatio
                                      + std::log(-cosAngle);
  // The real part of the saddle exponent is -exp(logSaddleReMagnitude).
  // Only a genuine exponential overflow makes the saddle contribution
  // negligible on its own; compare its magnitude with the retained endpoint
  // in the log domain instead of using double underflow of the CF.
  if (logSaddleReMagnitude > std::log(std::numeric_limits<Scalar>::max()))
    return true;
  const Scalar saddleDecay = -std::exp(logSaddleReMagnitude);
  const Scalar logPrefactor = 0.5 * std::log(2.0 * M_PI * alpha / (alpha - 1.0))
                              + 0.5 * exponent * logRatio;
  const Scalar logSaddle = saddleDecay + logPrefactor;
  // Conservative full-saddle bound (also valid at alpha = 2 where the exact
  // contribution is half of the Gaussian term).
  const Scalar logSafety = std::log(100.0);
  return logSaddle - logSum + logSafety <= std::log(tolerance);
}

// Large-argument asymptotic expansion, from Watson's lemma applied to the
// density near the origin:
// phi(u) ~ alpha sum_{k>=0} (-1)^k / k! Gamma(alpha (k+1))
//          exp(i pi alpha (k+1) / 2) u^{-alpha (k+1)}.
// Each term is represented by its log-magnitude and phase, and the series is
// summed in the log domain up to its smallest term so that the result remains
// finite when the characteristic function itself underflows.
inline Bool AsymptoticExpansion(const Scalar alpha,
                                const Scalar argument,
                                const Scalar tolerance,
                                Complex & logValue)
{
  const Scalar logArgument = std::log(argument);
  const Scalar logTolerance = std::log(tolerance);
  const Scalar logConditionLimit = std::log(100.0);
  // The phase only depends on alpha modulo 4 because it is a multiple of
  // pi/2; reducing first keeps the trigonometric argument small.
  const Scalar alphaModulo = std::fmod(alpha, 4.0);
  const Scalar phaseStep = std::remainder(0.5 * M_PI * alphaModulo + M_PI, 2.0 * M_PI);
  Scalar phase = std::remainder(0.5 * M_PI * alphaModulo, 2.0 * M_PI);
  Scalar maxLog = -SpecFunc::Infinity;
  Complex scaledSum(0.0);
  Scalar previousLog = SpecFunc::Infinity;
  for (UnsignedInteger k = 0; k < SpecFunc::MaximumIteration; ++k)
  {
    const Scalar order = 1.0 * k;
    const Scalar alphaOrder = alpha * (order + 1.0);
    const Scalar logMagnitude = std::log(alpha) + SpecFunc::LogGamma(alphaOrder)
                                - SpecFunc::LogGamma(order + 1.0)
                                - alphaOrder * logArgument;
    if ((k > 0) && (logMagnitude >= previousLog))
    {
      // The first increasing term bounds the optimal truncation error.
      if (scaledSum != Complex(0.0))
      {
        const Scalar logSum = maxLog + std::log(std::abs(scaledSum));
        if ((logMagnitude - logSum <= logTolerance)
            && (maxLog - logSum <= logConditionLimit)
            && AsymptoticRemainderNegligible(alpha, argument, logSum, tolerance))
        {
          logValue = Complex(logSum, std::arg(scaledSum));
          return true;
        }
      }
      return false;
    }
    if (logMagnitude > maxLog)
    {
      if (std::isfinite(maxLog)) scaledSum *= std::exp(maxLog - logMagnitude);
      else scaledSum = Complex(0.0);
      maxLog = logMagnitude;
      scaledSum += std::exp(Complex(0.0, phase));
    }
    else if (logMagnitude - maxLog > -745.0)
      scaledSum += std::exp(Complex(logMagnitude - maxLog, phase));
    const Scalar nextOrder = order + 1.0;
    const Scalar nextAlphaOrder = alpha * (nextOrder + 1.0);
    const Scalar nextLogMagnitude = std::log(alpha) + SpecFunc::LogGamma(nextAlphaOrder)
                                    - SpecFunc::LogGamma(nextOrder + 1.0)
                                    - nextAlphaOrder * logArgument;
    if (nextLogMagnitude < logMagnitude)
    {
      const Scalar logSum = maxLog + std::log(std::abs(scaledSum));
      if ((nextLogMagnitude - logSum <= logTolerance)
          && (maxLog - logSum <= logConditionLimit)
          && AsymptoticRemainderNegligible(alpha, argument, logSum, tolerance))
      {
        logValue = Complex(logSum, std::arg(scaledSum));
        return true;
      }
    }
    previousLog = logMagnitude;
    phase = std::remainder(phase + phaseStep, 2.0 * M_PI);
  }
  return false;
}

// Integral along a rotated contour, used in the intermediate argument range
// where neither expansion converges fast enough.  The integrand is factored
// by exp(logScale) so that the quadrature integrates an O(1) function and the
// result stays finite even when the characteristic function underflows.
inline Complex LogRotatedContourIntegral(const Scalar alpha,
                                         const Scalar argument)
{
  if (alpha >= 2.0)
  {
    Complex horizontalLogValue;
    if (HorizontalContourLogarithm(alpha, argument, horizontalLogValue))
      return horizontalLogValue;
  }
  Scalar condition = SpecFunc::Infinity;
  Complex doubleLogValue;
  const ContourParameters doubleParameters = BuildContourParameters(alpha, argument, 80.0);
  if (ScaledContourLogarithm(doubleParameters, doubleLogValue, condition))
    return doubleLogValue;
  // The cancellation levels are reported by the exception below even when the
  // multiprecision tiers are not compiled in, hence their declaration here.
  Scalar cancellation100 = SpecFunc::Infinity;
  Scalar cancellation500 = SpecFunc::Infinity;
#if defined(OPENTURNS_HAVE_MPFR) && defined(OPENTURNS_HAVE_BOOST)
  const Scalar tailDecay100 = 300.0;
  const ContourParameters parameters100 = BuildContourParameters(alpha, argument, tailDecay100);
  Complex preciseLogValue;
  if (PrecisionContourLogarithm<boost::multiprecision::mpfr_float_100>(parameters100, preciseLogValue, cancellation100)
      && (cancellation100 <= (100.0 - 12.0) * std::log(10.0))
      && (tailDecay100 - cancellation100 >= 60.0))
    return preciseLogValue;
  const Scalar tailDecay500 = 1100.0;
  const ContourParameters parameters500 = BuildContourParameters(alpha, argument, tailDecay500);
  if (PrecisionContourLogarithm<boost::multiprecision::mpfr_float_500>(parameters500, preciseLogValue, cancellation500)
      && (cancellation500 <= (500.0 - 12.0) * std::log(10.0))
      && (tailDecay500 - cancellation500 >= 60.0))
    return preciseLogValue;
#elif defined(OPENTURNS_HAVE_BOOST)
  // Without MPFR, use Boost's header-only 100-digit decimal backend before
  // falling back to double-precision quadrature in the callers.
  const Scalar tailDecay100 = 300.0;
  const ContourParameters parameters100 = BuildContourParameters(alpha, argument, tailDecay100);
  Complex preciseLogValue;
  if (PrecisionContourLogarithm<boost::multiprecision::cpp_dec_float_100>(parameters100, preciseLogValue, cancellation100)
      && (cancellation100 <= (100.0 - 12.0) * std::log(10.0))
      && (tailDecay100 - cancellation100 >= 60.0))
    return preciseLogValue;
#endif
  throw InternalException(HERE)
    << "WeibullFunctions: rotated-contour quadrature requires more precision "
    << "(alpha=" << alpha << ", argument=" << argument
    << ", double condition=" << condition
    << ", cancellation100=" << cancellation100
    << ", cancellation500=" << cancellation500 << ")";
}

// Logarithm of the characteristic function of the standard Weibull law with
// density alpha x^(alpha-1) exp(-x^alpha) for x > 0 at signed argument u.
inline Complex LogCharacteristicFunction(const Scalar alpha, const Scalar u)
{
  if (u == 0.0) return Complex(0.0);
  // A real-valued random variable satisfies phi(-u) = conjugate(phi(u)).
  if (u < 0.0) return std::conj(LogCharacteristicFunction(alpha, -u));
  if (alpha == 1.0) return -std::log(Complex(1.0, -u));
  const Scalar tolerance = 10.0 * SpecFunc::Precision;
  Complex logValue;
  if (MomentExpansion(alpha, u, tolerance, logValue)) return logValue;
  if (AsymptoticExpansion(alpha, u, tolerance, logValue)) return logValue;
  return LogRotatedContourIntegral(alpha, u);
}

} // namespace WeibullFunctions

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_WEIBULLFUNCTIONS_HXX */
