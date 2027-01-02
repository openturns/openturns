//                                               -*- C++ -*-
/**
 *  @brief The TruncatedNormal distribution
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
#include <algorithm>
#include "openturns/TruncatedNormal.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Brent.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Distribution.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(TruncatedNormal)

static const Factory<TruncatedNormal> Factory_TruncatedNormal;

// Natural-scale closed forms combine O(1) CDF/PDF values with 1/Z, so their
// relative accuracy degrades as ~1ulp/Z. Below this mass the generic
// implementations evaluated on log-accurate PDF/CDF are more accurate.
static const Scalar minimalNaturalMass = 1e-6;

namespace
{
// log(1 - exp(d)) with the principal branch, stable near d = 0 and when
// exp(d) would overflow.
Complex log1mexp(const Complex & arg)
{
  // 1 - exp(d) is 2*pi*i periodic in d.
  const Complex d(arg.real(), std::remainder(arg.imag(), 2.0 * M_PI));
  if (std::abs(d) < 0.5)
    return std::log(-SpecFunc::Expm1(d));
  if (d.real() > 700.0)
  {
    // 1 - exp(d) = -exp(d) * (1 - exp(-d)), with |exp(-d)| tiny.
    const Scalar phase = std::atan2(-std::sin(d.imag()), -std::cos(d.imag()));
    return Complex(d.real(), phase) + std::log(1.0 - std::exp(-d));
  }
  return std::log(1.0 - std::exp(d));
}

// log(0.5 * erfc(z)) for Re(z) >= 0.  In this half-plane erfcx(z) is
// Faddeeva(i*z) with nonnegative imaginary part, hence bounded and computed
// without overflow even when exp(-z*z) would overflow.
Complex logHalfErfcPositiveReal(const Complex & z)
{
  return std::log(0.5 * SpecFunc::ErfCX(z)) - z * z;
}

/* Narrow interval [alpha, beta] of the standard normal distribution: the
   closed forms for the probability and the moments subtract nearly equal
   densities or CDF values, which loses the interval width. Expand instead the
   density around the midpoint m = (alpha + beta) / 2,
     phi(m + h t) = phi(m) exp(A t + B t^2),
     A = -m h, B = -h^2 / 2, h = (beta - alpha) / 2,
   and integrate the power series of exp(A t + B t^2) term by term. The
   expansion converges rapidly when |m| h + h^2 <= 2, which covers the narrow
   intervals where the closed forms cancel, including far tails. Returns false
   outside this regime. */
Bool computeNarrowStandardNormalInterval(const Scalar alpha,
                                         const Scalar beta,
                                         Scalar & logProbability,
                                         Scalar & mean,
                                         Scalar & varianceFactor)
{
  if (!std::isfinite(alpha) || !std::isfinite(beta)) return false;
  const Scalar halfWidth = 0.5 * (beta - alpha);
  if (!(halfWidth > 0.0)) return false;
  const Scalar midpoint = alpha + halfWidth;
  if (!(std::abs(midpoint) * halfWidth + halfWidth * halfWidth <= 2.0)) return false;
  const Scalar linearCoefficient = -midpoint * halfWidth;
  const Scalar quadraticCoefficient = -0.5 * halfWidth * halfWidth;
  Scalar previousCoefficient = 0.0;
  Scalar coefficient = 1.0;
  Scalar evenIntegral = 0.0;
  Scalar oddMoment = 0.0;
  Scalar evenSecondMoment = 0.0;
  const UnsignedInteger maximumTerms = 60;
  for (UnsignedInteger k = 0; k < maximumTerms; ++k)
  {
    if (k % 2 == 0)
    {
      evenIntegral += coefficient / (1.0 * (k + 1));
      evenSecondMoment += coefficient / (1.0 * (k + 3));
    }
    else
    {
      oddMoment += coefficient / (1.0 * (k + 2));
    }
    const Scalar nextCoefficient = (linearCoefficient * coefficient + 2.0 * quadraticCoefficient * previousCoefficient) / (1.0 * (k + 1));
    previousCoefficient = coefficient;
    coefficient = nextCoefficient;
  }
  if (!(evenIntegral > 0.0)) return false;
  const Scalar centeredMean = oddMoment / evenIntegral;
  logProbability = std::log(2.0 * halfWidth) - 0.5 * midpoint * midpoint - SpecFunc::LOGSQRT2PI + std::log(evenIntegral);
  mean = midpoint + halfWidth * centeredMean;
  varianceFactor = std::max(0.0, evenSecondMoment / evenIntegral - centeredMean * centeredMean);
  return true;
}

/* Integral over s in [0, upperBound] of exp(linear * s + quadratic * s^2),
   evaluated from the Taylor coefficients of the exponential. This is the
   endpoint-anchored expansion of a narrow standard normal interval: the
   Gaussian density factor at the endpoint is common to the numerator and the
   denominator of a conditional probability, so it cancels exactly before the
   ratio is formed */
Scalar getNarrowIntervalSeriesIntegral(const Scalar linear,
                                       const Scalar quadratic,
                                       const Scalar upperBound)
{
  Scalar previousCoefficient = 0.0;
  Scalar coefficient = 1.0;
  Scalar power = upperBound;
  Scalar integral = 0.0;
  const UnsignedInteger maximumTerms = 60;
  for (UnsignedInteger k = 0; k < maximumTerms; ++k)
  {
    const Scalar term = coefficient * power / (1.0 * (k + 1));
    integral += term;
    if ((k >= 10) && (std::abs(term) <= SpecFunc::Precision * std::max(1.0, std::abs(integral)))) break;
    const Scalar nextCoefficient = (linear * coefficient + 2.0 * quadratic * previousCoefficient) / (1.0 * (k + 1));
    previousCoefficient = coefficient;
    coefficient = nextCoefficient;
    power *= upperBound;
  }
  return integral;
}

/* Conditional CDF of a standard normal distribution restricted to a narrow
   interval [alpha, beta], anchored at alpha so that the shared density
   phi(alpha) and the width cancel in the integral ratio before any large
   logarithmic density term is formed */
Scalar getNarrowConditionalCDF(const Scalar alpha,
                               const Scalar beta,
                               const Scalar x)
{
  const Scalar width = beta - alpha;
  if (!(width > 0.0)) return 0.0;
  const Scalar position = (x - alpha) / width;
  if (!(position > 0.0)) return 0.0;
  if (!(position < 1.0)) return 1.0;
  const Scalar linear = -alpha * width;
  const Scalar quadratic = -0.5 * width * width;
  const Scalar totalIntegral = getNarrowIntervalSeriesIntegral(linear, quadratic, 1.0);
  if (!(totalIntegral > 0.0) || !std::isfinite(totalIntegral)) return position;
  return SpecFunc::Clip01(getNarrowIntervalSeriesIntegral(linear, quadratic, position) / totalIntegral);
}

/* Conditional survival of a standard normal distribution restricted to a
   narrow interval [alpha, beta], anchored at beta so that a small upper tail
   is integrated directly instead of being subtracted from the total mass */
Scalar getNarrowConditionalSurvival(const Scalar alpha,
                                    const Scalar beta,
                                    const Scalar x)
{
  const Scalar width = beta - alpha;
  if (!(width > 0.0)) return 0.0;
  const Scalar tailPosition = (beta - x) / width;
  if (!(tailPosition > 0.0)) return 0.0;
  if (!(tailPosition < 1.0)) return 1.0;
  const Scalar linear = beta * width;
  const Scalar quadratic = -0.5 * width * width;
  const Scalar totalIntegral = getNarrowIntervalSeriesIntegral(linear, quadratic, 1.0);
  if (!(totalIntegral > 0.0) || !std::isfinite(totalIntegral)) return tailPosition;
  return SpecFunc::Clip01(getNarrowIntervalSeriesIntegral(linear, quadratic, tailPosition) / totalIntegral);
}

/* Logarithm of the probability of the interval [alpha, beta] of a standard
   normal variable, using the narrow-interval expansion when the tail or erf
   differences would cancel, and the dominant tail otherwise */
Scalar getStandardNormalIntervalLogProbability(const Scalar alpha,
                                               const Scalar beta)
{
  Scalar logProbability = 0.0;
  Scalar mean = 0.0;
  Scalar variance = 0.0;
  if (computeNarrowStandardNormalInterval(alpha, beta, logProbability, mean, variance))
    return logProbability;
  if ((beta < 0.0) || (std::abs(alpha) >= std::abs(beta)))
  {
    const Scalar logCDFA = DistFunc::logpNormal(alpha);
    const Scalar logCDFB = DistFunc::logpNormal(beta);
    return logCDFB + std::log1p(-std::exp(logCDFA - logCDFB));
  }
  const Scalar logTailA = DistFunc::logpNormal(alpha, true);
  const Scalar logTailB = DistFunc::logpNormal(beta, true);
  return logTailA + std::log1p(-std::exp(logTailB - logTailA));
}

} // anonymous namespace

/* Default onstructor */
TruncatedNormal::TruncatedNormal()
  : DistributionImplementation()
  , sigma_(1.0)
  , a_(-1.0)
  , b_(1.0)
  , aNorm_(-1.0)
  , bNorm_(1.0)
    // 0.24197072451914333757 = exp(-1/2)/sqrt{2\pi}
  , phiANorm_(0.24197072451914333757)
  , phiBNorm_(0.24197072451914333757)
    // 0.15865525393145704647 = Phi(-1)
  , PhiANorm_(0.15865525393145704647)
    // 0.84134474606854292578 = Phi(1)
  , PhiBNorm_(0.84134474606854292578)
    // 0.38171514630212616 = -log(Phi(1) - Phi(-1))
  , normalizationFactor_(0.38171514630212616)
{
  setName("TruncatedNormal");
  setDimension(1);
  computeBoundProducts();
  computeRange();
}

/* Default onstructor */
TruncatedNormal::TruncatedNormal(const Scalar mu,
                                 const Scalar sigma,
                                 const Scalar a,
                                 const Scalar b)
  : DistributionImplementation()
  , mu_(mu)
  , a_(a)
  , b_(b)
{
  setName("TruncatedNormal");
  if (std::isnan(mu)) throw InvalidArgumentException(HERE) << "Mu MUST not be NaN";
  if (!(sigma > 0.0)) throw InvalidArgumentException(HERE) << "Error: cannot build a TruncatedNormal distribution with sigma <=0. Here, sigma=" << sigma;
  if (!(a < b)) throw InvalidArgumentException(HERE) << "Error: cannot build a TruncatedNormal distribution with a >= b. Here, a=" << a << " and b=" << b;
  sigma_ = sigma;
  setDimension(1);
  update();
}



/* Comparison operator */
Bool TruncatedNormal::operator ==(const TruncatedNormal & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (mu_ == other.mu_) && (sigma_ == other.sigma_) &&
         (a_ == other.a_) && (b_ == other.b_);
}

Bool TruncatedNormal::equals(const DistributionImplementation & other) const
{
  const TruncatedNormal* p_other = dynamic_cast<const TruncatedNormal*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String TruncatedNormal::__repr__() const
{
  OSS oss(true);
  oss << "class=" << TruncatedNormal::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " mu=" << mu_
      << " sigma=" << sigma_
      << " a=" << a_
      << " b=" << b_;
  return oss;
}

String TruncatedNormal::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(mu = " << mu_ << ", sigma = " << sigma_ << ", a = " << a_ << ", b = " << b_ << ")";
  return oss;
}

/* Virtual constructor */
TruncatedNormal * TruncatedNormal::clone() const
{
  return new TruncatedNormal(*this);
}

/* Compute safe products x^n * phi(x), handling infinite bounds where x*phi(x) -> 0 */
void TruncatedNormal::computeBoundProducts()
{
  aNormPhiA_ = std::isinf(aNorm_) ? 0.0 : aNorm_ * phiANorm_;
  bNormPhiB_ = std::isinf(bNorm_) ? 0.0 : bNorm_ * phiBNorm_;
  aNorm2PhiA_ = std::isinf(aNorm_) ? 0.0 : aNorm_ * aNormPhiA_;
  bNorm2PhiB_ = std::isinf(bNorm_) ? 0.0 : bNorm_ * bNormPhiB_;
  aNorm3PhiA_ = std::isinf(aNorm_) ? 0.0 : aNorm_ * aNorm2PhiA_;
  bNorm3PhiB_ = std::isinf(bNorm_) ? 0.0 : bNorm_ * bNorm2PhiB_;
}

/* Compute the numerical range of the distribution given the parameters values */
void TruncatedNormal::computeRange()
{
  setRange(Interval(a_, b_));
}


/* Get one realization of the distribution */
Point TruncatedNormal::getRealization() const
{
  /* Find a better method, e.g.
     Algorithm from John Geweke, "Efficient Simulation from the Multivariate Normal and Student-t Distributions Subject to Linear Constraints and the Evaluation of Constraint Probabilities", in Proceedings of the 23rd Symposium on the Interface, April 22-24, 1991 (no DOI). */
  // If the truncation is strong, use CDF inversion, else use rejection. The cut-off must balance the cost of the two methods
  if (PhiBNorm_ - PhiANorm_ < 0.25) return computeQuantile(RandomGenerator::Generate());
  Scalar value = -1.0;
  do
  {
    value = DistFunc::rNormal();
  }
  while ((value < aNorm_) || (value >= bNorm_));
  return Point(1, mu_ + sigma_ * value);
}


/* Get the DDF of the distribution */
Point TruncatedNormal::computeDDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if ((x < a_) || (x > b_)) return Point(1, 0.0);
  const Scalar iSigma = 1.0 / sigma_;
  const Scalar xNorm = (x - mu_) * iSigma;
  return Point(1, -std::exp(normalizationFactor_ + DistFunc::logdNormal(xNorm)) * xNorm * iSigma * iSigma);
}


/* Get the PDF of the distribution */
Scalar TruncatedNormal::computePDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if ((x < a_) || (x > b_)) return 0.0;
  const Scalar iSigma = 1.0 / sigma_;
  const Scalar xNorm = (x - mu_) * iSigma;
  const Scalar logPDF = normalizationFactor_ + DistFunc::logdNormal(xNorm);
  const Scalar pdf = std::exp(logPDF) * iSigma;
  return pdf;
}


/* Get the logarithm of the PDF of the distribution */
Scalar TruncatedNormal::computeLogPDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if ((x < a_) || (x > b_)) return SpecFunc::LowestScalar;
  const Scalar iSigma = 1.0 / sigma_;
  const Scalar xNorm = (x - mu_) * iSigma;
  return normalizationFactor_ + DistFunc::logdNormal(xNorm) + std::log(iSigma);
}


/* Get the CDF of the distribution */
Scalar TruncatedNormal::computeCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if (x <= a_) return 0.0;
  if (x >= b_) return 1.0;
  const Scalar xNorm = (x - mu_)  / sigma_;
  Scalar narrowLogProbability = 0.0;
  Scalar narrowMean = 0.0;
  Scalar narrowVarianceFactor = 0.0;
  if (computeNarrowStandardNormalInterval(aNorm_, bNorm_, narrowLogProbability, narrowMean, narrowVarianceFactor))
    return getNarrowConditionalCDF(aNorm_, bNorm_, xNorm);
  if (aNorm_ >= 0.0)
  {
    const Scalar logTailX = DistFunc::logpNormal(xNorm, true);
    const Scalar logTailB = DistFunc::logpNormal(bNorm_, true);
    return 1.0 - std::exp(normalizationFactor_ + logTailX + log1p(-std::exp(logTailB - logTailX)));
  }
  const Scalar logCDFA = DistFunc::logpNormal(aNorm_);
  const Scalar logCDFX = DistFunc::logpNormal(xNorm);
  return std::exp(normalizationFactor_ + logCDFX + log1p(-std::exp(logCDFA - logCDFX)));
}

Scalar TruncatedNormal::computeComplementaryCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if (x <= a_) return 1.0;
  if (x > b_) return 0.0;
  const Scalar xNorm = (x - mu_) / sigma_;
  Scalar narrowLogProbability = 0.0;
  Scalar narrowMean = 0.0;
  Scalar narrowVarianceFactor = 0.0;
  if (computeNarrowStandardNormalInterval(aNorm_, bNorm_, narrowLogProbability, narrowMean, narrowVarianceFactor))
    return getNarrowConditionalSurvival(aNorm_, bNorm_, xNorm);
  if (aNorm_ >= 0.0)
  {
    const Scalar logTailX = DistFunc::logpNormal(xNorm, true);
    const Scalar logTailB = DistFunc::logpNormal(bNorm_, true);
    return std::exp(normalizationFactor_ + logTailX + log1p(-std::exp(logTailB - logTailX)));
  }
  const Scalar logCDFB = DistFunc::logpNormal(bNorm_);
  const Scalar logCDFX = DistFunc::logpNormal(xNorm);
  return std::exp(normalizationFactor_ + logCDFB + log1p(-std::exp(logCDFX - logCDFB)));
}

/* Compute the entropy of the distribution */
Scalar TruncatedNormal::computeEntropy() const
{
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::computeEntropy();
  const Scalar inverseZ = 1.0 / z;
  return 0.5 - std::log(SpecFunc::ISQRT2PI * inverseZ / sigma_) + 0.5 * (aNormPhiA_ - bNormPhiB_) * inverseZ;
}

/* Get the product minimum volume interval containing a given probability of the distribution */
Interval TruncatedNormal::computeMinimumVolumeIntervalWithMarginalProbability(const Scalar prob, Scalar & marginalProb) const
{
  // Unimodal decreasing with mode at a_
  if (mu_ <= a_)
    return computeUnilateralConfidenceIntervalWithMarginalProbability(prob, false, marginalProb);
  // Unimodal increasing with mode at b_
  if (mu_ >= b_)
    return computeUnilateralConfidenceIntervalWithMarginalProbability(prob, true, marginalProb);
  // Unimodal with mode in (a, b)
  // Different cases here:
  // 1) PDF(a) >= PDF(b): let \alpha\in(a,b) be such that PDF(\alpha)==PDF(a)
  // 1a) P([a,\alpha])>=prob: the minimum volume interval (MVI) [c,d] is such that
  //     PDF(c)=PDF(d) and a <= c < d <= \alpha -> this is a root-finding MVI
  // 1b) P([a,\alpha])<prob: the MVI [c, d] is such that
  //     c == a, \alpha < d <= b -> this is an unilateral MVI
  // 2) PDF(a) < PDF(b): let \beta\in(a,b) be such that PDF(\beta)==PDF(b)
  // 2a) PDF([\beta,b])>=prob: the MVI [c,d] is such that
  //     PDF(c)=PDF(d) and beta <= c < d <= b -> this is a root-finding MVI
  // 2b) P([\beta,b])<prob: the minimum volume interval [c, d] is such that
  //     d == b, a <= c < \beta -> this is a tail unilateral MVI

  Function pdf(getPDF());
  // 1)
  if (phiANorm_ >= phiBNorm_)
  {
    // Find \alpha
    Brent solver(quantileEpsilon_, pdfEpsilon_, pdfEpsilon_, quantileIterations_);
    const Scalar alpha = solver.solve(pdf, std::exp(normalizationFactor_ + DistFunc::logdNormal(aNorm_)) / sigma_, mu_, b_);
    const Scalar probability = computeProbability(Interval(a_, alpha));
    // 1a)
    if (probability >= prob)
      return computeUnivariateMinimumVolumeIntervalByRootFinding(prob, marginalProb);
    // 1b)
    return computeUnilateralConfidenceIntervalWithMarginalProbability(prob, false, marginalProb);
  }
  // 2)
  // Find \beta
  Brent solver(quantileEpsilon_, pdfEpsilon_, pdfEpsilon_, quantileIterations_);
  const Scalar beta = solver.solve(pdf, std::exp(normalizationFactor_ + DistFunc::logdNormal(bNorm_)) / sigma_, a_, mu_);
  const Scalar probability = computeProbability(Interval(beta, b_));
  // 2a)
  if (probability >= prob)
    return computeUnivariateMinimumVolumeIntervalByRootFinding(prob, marginalProb);
  // 2b)
  return computeUnilateralConfidenceIntervalWithMarginalProbability(prob, true, marginalProb);
}

/* Get the minimum volume level set containing a given probability of the distribution */
LevelSet TruncatedNormal::computeMinimumVolumeLevelSetWithThreshold(const Scalar prob, Scalar & threshold) const
{
  const Interval interval(computeMinimumVolumeInterval(prob));
  const Scalar lower = interval.getLowerBound()[0];
  const Scalar upper = interval.getUpperBound()[0];
  Function minimumVolumeLevelSetFunction(MinimumVolumeLevelSetEvaluation(clone()).clone());
  minimumVolumeLevelSetFunction.setGradient(MinimumVolumeLevelSetGradient(clone()).clone());
  Scalar minusLogPDFThreshold = -1.0;
  if (lower == a_)
    minusLogPDFThreshold = -computeLogPDF(upper);
  else
    minusLogPDFThreshold = -computeLogPDF(lower);

  threshold = std::exp(-minusLogPDFThreshold);
  return LevelSet(minimumVolumeLevelSetFunction, LessOrEqual(), minusLogPDFThreshold);
}

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex TruncatedNormal::computeCharacteristicFunction(const Scalar x) const
{
  return std::exp(computeLogCharacteristicFunction(x));
}

/* Log-characteristic function, with phi(u) = exp(I*mu*u - sigma^2*u^2/2) * (Phi(zb) - Phi(za)) / (Phi(bNorm) - Phi(aNorm)),
 * where za = aNorm - I*sigma*u and zb = bNorm - I*sigma*u.
 * Both numerator and denominator are evaluated in log-scale: the lower tail Phi is used
 * when both bounds sit on the left, the upper tail 1 - Phi when they sit on the right,
 * so no direct subtraction of nearly equal CDFs occurs. */
Complex TruncatedNormal::computeLogCharacteristicFunction(const Scalar x) const
{
  if (x == 0.0) return Complex(0.0, 0.0);
  // The distribution is real: phi(-x) = conj(phi(x)).
  if (x < 0.0) return std::conj(computeLogCharacteristicFunction(-x));
  const Scalar s = x * sigma_;
  const Complex za(aNorm_, -s);
  const Complex zb(bNorm_, -s);
  const Scalar iSqrt2 = 1.0 / std::sqrt(2.0);
  // log(Phi(z)) for complex z
  auto logPhi = [&](const Complex & z) -> Complex
  {
    const Complex w = -z * iSqrt2;
    if (w.real() >= 0.0)
      return logHalfErfcPositiveReal(w);
    const Complex logTailValue = logHalfErfcPositiveReal(-w);
    return log1mexp(logTailValue);
  };
  // log(1 - Phi(z)) for complex z
  auto logTail = [&](const Complex & z) -> Complex
  {
    const Complex w = -z * iSqrt2;
    const Complex v = -w;
    if (v.real() >= 0.0)
      return logHalfErfcPositiveReal(v);
    const Complex logPhiValue = logHalfErfcPositiveReal(w);
    return log1mexp(logPhiValue);
  };
  // log(Phi(bNorm) - Phi(aNorm)): the stored log-scale normalization factor
  // already holds -log(Phi(bNorm) - Phi(aNorm)), no Erf/Erfc recomputation needed
  const Scalar logDenominator = -normalizationFactor_;
  Complex logDelta;
  if (bNorm_ < 0.0)
  {
    const Complex logFa = logPhi(za);
    const Complex logFb = logPhi(zb);
    logDelta = logFb + log1mexp(logFa - logFb);
  }
  else
  {
    const Complex logSa = logTail(za);
    const Complex logSb = logTail(zb);
    logDelta = logSa + log1mexp(logSb - logSa);
  }
  return Complex(-0.5 * s * s, x * mu_) + logDelta - logDenominator;
}

/* Get the PDFGradient of the distribution */
Point TruncatedNormal::computePDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  Point pdfGradient(4, 0.0);
  if ((x < a_) || (x > b_)) return pdfGradient;
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::computePDFGradient(point);
  const Scalar iSigma = 1.0 / sigma_;
  const Scalar xNorm = (x - mu_) * iSigma;
  const Scalar iDenom = iSigma / z;
  const Scalar iDenom2 = iDenom * iDenom;
  const Scalar factPhiXNorm = DistFunc::dNormal(xNorm) * iDenom2;
  pdfGradient[0] = factPhiXNorm * (xNorm * (PhiBNorm_ - PhiANorm_) + phiBNorm_ - phiANorm_);
  pdfGradient[1] = factPhiXNorm * ((xNorm * xNorm - 1.0) * (PhiBNorm_ - PhiANorm_) + bNormPhiB_ - aNormPhiA_);
  pdfGradient[2] = factPhiXNorm * phiANorm_;
  pdfGradient[3] = -factPhiXNorm * phiBNorm_;
  return pdfGradient;
}

/* Get the LogPDFGradient of the distribution */
Point TruncatedNormal::computeLogPDFGradient(const Point & point) const
{
  if (point.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "In TruncatedNormal::computeLogPDFGradient, the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  Point logPdfGradient(getParameterDimension());
  if (!(x > a_) || !(x < b_)) return logPdfGradient;
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::computeLogPDFGradient(point);
  const Scalar iSigma = 1.0 / sigma_;
  const Scalar xNorm = (x - mu_) * iSigma;
  const Scalar aNorm = (a_ - mu_) * iSigma;
  const Scalar bNorm = (b_ - mu_) * iSigma;
  const Scalar iDenom = iSigma / z;
  logPdfGradient[0] = xNorm * iSigma +  iDenom * (phiBNorm_ - phiANorm_);
  logPdfGradient[1] = iSigma * ( -1.0 + xNorm * xNorm ) + iDenom * (phiBNorm_ * bNorm - phiANorm_ * aNorm);
  logPdfGradient[2] = phiANorm_ * iDenom;
  logPdfGradient[3] = - phiBNorm_ * iDenom;
  return logPdfGradient;
}

/* Get the CDFGradient of the distribution */
Point TruncatedNormal::computeCDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  Point cdfGradient(4, 0.0);
  if ((x <= a_) || (x > b_)) return cdfGradient;
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::computeCDFGradient(point);
  const Scalar iSigma = 1.0 / sigma_;
  const Scalar xNorm = (x - mu_) * iSigma;
  const Scalar iDenom = iSigma / (z * z);
  const Scalar phiXNorm = DistFunc::dNormal(xNorm);
  const Scalar PhiXNorm = DistFunc::pNormal(xNorm);
  cdfGradient[0] = (phiANorm_ * PhiBNorm_ - PhiANorm_ * phiBNorm_ + phiXNorm * PhiANorm_ - PhiXNorm * phiANorm_ + phiBNorm_ * PhiXNorm - PhiBNorm_ * phiXNorm) * iDenom;
  cdfGradient[1] = (phiANorm_ * aNorm_ * PhiBNorm_ - PhiANorm_ * phiBNorm_ * bNorm_ + phiXNorm * xNorm * PhiANorm_ - PhiXNorm * phiANorm_ * aNorm_ + phiBNorm_ * bNorm_ * PhiXNorm - PhiBNorm_ * phiXNorm * xNorm) * iDenom;
  cdfGradient[2] = phiANorm_ * (PhiXNorm - PhiBNorm_) * iDenom;
  cdfGradient[3] = phiBNorm_ * (PhiANorm_ - PhiXNorm) * iDenom;
  return cdfGradient;
}

/* Get the quantile of the distribution */
Scalar TruncatedNormal::computeScalarQuantile(const Scalar prob,
    const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  // Direct inversion only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::computeScalarQuantile(prob, tail);
  if (tail) return mu_ + sigma_ * DistFunc::qNormal(PhiBNorm_ - prob * z);
  return mu_ + sigma_ * DistFunc::qNormal(PhiANorm_ + prob * z);
}

Scalar TruncatedNormal::computeProbability(const Interval & interval) const
{
  if (interval.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "computeProbability expected an interval of dimension=" << dimension_ << ", got dimension=" << interval.getDimension();
  return computeProbabilityGeneral1D(interval);
}

/* Compute the mean of the distribution */
void TruncatedNormal::computeMean() const
{
  Scalar narrowLogProbability = 0.0;
  Scalar narrowMean = 0.0;
  Scalar narrowVarianceFactor = 0.0;
  if (computeNarrowStandardNormalInterval(aNorm_, bNorm_, narrowLogProbability, narrowMean, narrowVarianceFactor))
  {
    mean_ = Point(1, mu_ + sigma_ * narrowMean);
    isAlreadyComputedMean_ = true;
    return;
  }
  const Scalar logphiA = DistFunc::logdNormal(aNorm_);
  const Scalar logphiB = DistFunc::logdNormal(bNorm_);
  if (logphiA == logphiB) mean_ = Point(1, mu_);
  else
  {
    if (logphiA > logphiB) mean_ = Point(1, mu_ + sigma_ * std::exp(normalizationFactor_ + logphiA + log1p(-std::exp(logphiB - logphiA))));
    else mean_ = Point(1, mu_ - sigma_ * std::exp(normalizationFactor_ + logphiB + log1p(-std::exp(logphiA - logphiB))));
  }
  isAlreadyComputedMean_ = true;
}

/* Get the standard deviation of the distribution */
Point TruncatedNormal::getStandardDeviation() const
{
  Scalar narrowLogProbability = 0.0;
  Scalar narrowMean = 0.0;
  Scalar narrowVarianceFactor = 0.0;
  if (computeNarrowStandardNormalInterval(aNorm_, bNorm_, narrowLogProbability, narrowMean, narrowVarianceFactor))
  {
    const Scalar halfWidth = 0.5 * (bNorm_ - aNorm_);
    return Point(1, sigma_ * halfWidth * std::sqrt(narrowVarianceFactor));
  }
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::getStandardDeviation();
  const Scalar inverseZ = 1.0 / z;
  const Scalar ratio = (phiBNorm_ - phiANorm_) * inverseZ;
  return Point(1, sigma_ * std::sqrt(1.0 - (bNormPhiB_ - aNormPhiA_) * inverseZ - ratio * ratio));
}

/* Get the skewness of the distribution */
Point TruncatedNormal::getSkewness() const
{
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::getSkewness();
  const Scalar inverseZ = 1.0 / z;
  const Scalar ratio = (phiBNorm_ - phiANorm_) * inverseZ;
  const Scalar ratio2 = ratio * ratio;
  const Scalar crossTerm1 = (bNormPhiB_ - aNormPhiA_) * inverseZ;
  const Scalar crossTerm2 = (bNorm2PhiB_ - aNorm2PhiA_) * inverseZ;
  return Point(1, (-2.0 * ratio * ratio2 - 3.0 * ratio * crossTerm1 + ratio - crossTerm2) / std::pow(1.0 - crossTerm1 - ratio2, 1.5));
}

/* Get the kurtosis of the distribution */
Point TruncatedNormal::getKurtosis() const
{
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  if (!(z >= minimalNaturalMass))
    return DistributionImplementation::getKurtosis();
  const Scalar inverseZ = 1.0 / z;
  const Scalar ratio = (phiBNorm_ - phiANorm_) * inverseZ;
  const Scalar ratio2 = ratio * ratio;
  const Scalar crossTerm1 = (bNormPhiB_ - aNormPhiA_) * inverseZ;
  const Scalar crossTerm2 = (bNorm2PhiB_ - aNorm2PhiA_) * inverseZ;
  const Scalar crossTerm3 = (bNorm3PhiB_ - aNorm3PhiA_) * inverseZ;
  return Point(1, (3.0 - 3.0 * ratio2 * ratio2 - 6.0 * ratio2 * crossTerm1 - 2.0 * ratio * (ratio + 2.0 * crossTerm2) - 3.0 * crossTerm1 - crossTerm3) / std::pow(1.0 - crossTerm1 - ratio2, 2.0));
}

/* Get the standard representative in the parametric family, associated with the standard moments */
Distribution TruncatedNormal::getStandardRepresentative() const
{
  TruncatedNormal standard((2.0 * mu_ - (b_ + a_)) / (b_ - a_), 2.0 * sigma_ / (b_ - a_), -1.0, 1.0);
  standard.setDescription(getDescription());
  return standard;
}

/* Compute the covariance of the distribution */
void TruncatedNormal::computeCovariance() const
{
  // Closed form only when the truncation mass is large enough for the
  // natural-scale formulas to stay accurate (see minimalNaturalMass)
  const Scalar z = PhiBNorm_ - PhiANorm_;
  Scalar narrowLogProbability = 0.0;
  Scalar narrowMean = 0.0;
  Scalar narrowVarianceFactor = 0.0;
  if (computeNarrowStandardNormalInterval(aNorm_, bNorm_, narrowLogProbability, narrowMean, narrowVarianceFactor))
  {
    covariance_ = CovarianceMatrix(1);
    const Scalar halfWidth = 0.5 * (bNorm_ - aNorm_);
    const Scalar standardDeviation = sigma_ * halfWidth * std::sqrt(narrowVarianceFactor);
    covariance_(0, 0) = standardDeviation * standardDeviation;
  }
  else if (!(z >= minimalNaturalMass))
    DistributionImplementation::computeCovariance();
  else
  {
    covariance_ = CovarianceMatrix(1);
    const Scalar inverseZ = 1.0 / z;
    const Scalar ratio = (phiBNorm_ - phiANorm_) * inverseZ;
    covariance_(0, 0) = sigma_ * sigma_ * (1.0 - (bNormPhiB_ - aNormPhiA_) * inverseZ - ratio * ratio);
  }
  isAlreadyComputedCovariance_ = true;
}

/* Parameters value accessor */
Point TruncatedNormal::getParameter() const
{
  return {mu_, sigma_, a_, b_};
}

void TruncatedNormal::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 4) throw InvalidArgumentException(HERE) << "Error: expected 4 values, got " << parameter.getSize();
  *this = TruncatedNormal(parameter[0], parameter[1], parameter[2], parameter[3]);
}

/* Parameters description accessor */
Description TruncatedNormal::getParameterDescription() const
{
  return {"mu", "sigma", "a", "b"};
}

/* Check if the distribution is elliptical */
Bool TruncatedNormal::isElliptical() const
{
  return std::abs(mu_ - 0.5 * (a_ + b_)) < ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon");
}

/* Mu accessor */
void TruncatedNormal::setMu(const Scalar mu)
{
  if (std::isnan(mu)) throw InvalidArgumentException(HERE) << "Mu MUST not be NaN";
  if (mu != mu_)
  {
    mu_ = mu;
    update();
  }
}

Scalar TruncatedNormal::getMu() const
{
  return mu_;
}


/* Sigma accessor */
void TruncatedNormal::setSigma(const Scalar sigma)
{
  if (!(sigma > 0.0)) throw InvalidArgumentException(HERE) << "Sigma MUST be positive";
  if (sigma != sigma_)
  {
    sigma_ = sigma;
    update();
  }
}

Scalar TruncatedNormal::getSigma() const
{
  return sigma_;
}


/* A accessor */
void TruncatedNormal::setA(const Scalar a)
{
  if (a != a_)
  {
    a_ = a;
    update();
  }
}

Scalar TruncatedNormal::getA() const
{
  return a_;
}


/* B accessor */
void TruncatedNormal::setB(const Scalar b)
{
  if (b != b_)
  {
    b_ = b;
    update();
  }
}

Scalar TruncatedNormal::getB() const
{
  return b_;
}

/* Recompute all the derived quantities after a parameter change */
void TruncatedNormal::update()
{
  const Scalar iSigma = 1.0 / sigma_;
  aNorm_ = (a_ - mu_) * iSigma;
  bNorm_ = (b_ - mu_) * iSigma;
  PhiANorm_ = DistFunc::pNormal(aNorm_);
  PhiBNorm_ = DistFunc::pNormal(bNorm_);
  // Log-scale normalization factor -log(Phi(bNorm) - Phi(aNorm)), evaluated
  // through the dominant tail for maximum accuracy: the lower tail when the
  // mass sits left of the mean of the underlying Normal distribution, the
  // upper tail otherwise. Accurate for arbitrarily far tails, including
  // infinite bounds as DistFunc::logpNormal(+-inf) is well-defined.
  normalizationFactor_ = -getStandardNormalIntervalLogProbability(aNorm_, bNorm_);
  phiANorm_ = DistFunc::dNormal(aNorm_);
  phiBNorm_ = DistFunc::dNormal(bNorm_);
  computeBoundProducts();
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  computeRange();
}

/* Method save() stores the object through the StorageManager */
void TruncatedNormal::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "mu_", mu_ );
  adv.saveAttribute( "sigma_", sigma_ );
  adv.saveAttribute( "a_", a_ );
  adv.saveAttribute( "b_", b_ );
  adv.saveAttribute( "aNorm_", aNorm_ );
  adv.saveAttribute( "bNorm_", bNorm_ );
  adv.saveAttribute( "phiANorm_", phiANorm_ );
  adv.saveAttribute( "phiBNorm_", phiBNorm_ );
  adv.saveAttribute( "PhiANorm_", PhiANorm_ );
  adv.saveAttribute( "PhiBNorm_", PhiBNorm_ );
  adv.saveAttribute( "normalizationFactor_", normalizationFactor_ );
}

/* Method load() reloads the object from the StorageManager */
void TruncatedNormal::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "mu_", mu_ );
  adv.loadAttribute( "sigma_", sigma_ );
  adv.loadAttribute( "a_", a_ );
  adv.loadAttribute( "b_", b_ );
  adv.loadAttribute( "aNorm_", aNorm_ );
  adv.loadAttribute( "bNorm_", bNorm_ );
  adv.loadAttribute( "phiANorm_", phiANorm_ );
  adv.loadAttribute( "phiBNorm_", phiBNorm_ );
  adv.loadAttribute( "PhiANorm_", PhiANorm_ );
  adv.loadAttribute( "PhiBNorm_", PhiBNorm_ );
  adv.loadAttribute( "normalizationFactor_", normalizationFactor_ );
  // Backward compatibility: the factor was stored either in natural scale
  // (1/Z, ancient files without the flag attribute or dual-scale files with
  // the flag false) or in log-scale (-log(Z), flag true). Everything derived,
  // including the factor, is recomputed from (mu, sigma, a, b) below, so any
  // file ever written loads into the canonical log-scale state.
  update();
}


END_NAMESPACE_OPENTURNS
