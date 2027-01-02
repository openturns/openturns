//                                               -*- C++ -*-
/**
 *  @brief Numerical evaluation of the Dirichlet distribution CDF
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
#include <limits>
#include <numeric>

#include "openturns/DirichletCDF.hxx"
#include "openturns/Indices.hxx"
#include "openturns/Matrix.hxx"
#include "openturns/CovarianceMatrix.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/JacobiFactory.hxx"
#include "openturns/LegendreFactory.hxx"
#include "openturns/Log.hxx"
#include "openturns/OSS.hxx"
#include "dd_real.h"

BEGIN_NAMESPACE_OPENTURNS

namespace
{

using special::cephes::detail::double_double;


/* log Gamma in double-double precision.  The prefactor of every CDF and
   probability route is

     logPre = logGamma(beta + sum_i theta_i) - logGamma(beta)
              - sum_i logGamma(theta_i)

   and the final probability is the exponential of logPre plus a log-scale
   accumulated over the quadrature nodes, a quantity of the same magnitude and
   opposite sign: for large shape parameters both reach 1e5 while their sum is
   of the order of one.  Evaluating them in double rounds each term at
   ulp(1e5) ~ 1e-11, which is the accuracy floor of the rules, and whose value
   depends on the libm log Gamma.  The prefactor is therefore evaluated in
   double-double, which carries ~32 digits and removes the dependence on libm
   altogether: the value of the CDF no longer depends on the host log Gamma.

   The Stirling series is used from 16 upward, with the first 16 terms of the
   asymptotic expansion, whose truncation is 6e-32 there and decreases with the
   argument (verified against mpmath in 60 digits: 1.3e-30 at 16, 8.7e-33 at
   17, exact to the precision of the reference at 1e4 and above).  Below 16 the
   recurrence logGamma(z) = logGamma(z + m) - sum_{k<m} log(z + k) lifts the
   argument into [16, 17), with the logarithms of the factors evaluated in
   double-double as well. */
double_double logGammaDoubleDouble(const Scalar z)
{
  /* Not reachable through the shape parameters, which are positive by
     construction; kept defined rather than undefined. */
  if (!(z > 0.0)) return double_double(SpecFunc::LogGamma(z));

  /* Raise the argument into the range of the series. */
  Scalar lifted = z;
  double_double shift(0.0);
  while (lifted < 16.0)
  {
    shift = shift + special::cephes::detail::log(double_double(lifted));
    lifted += 1.0;
  }

  /* The first 16 terms B_2k / (2k (2k - 1)) of the asymptotic series, each
     given with its double-double tail so that the coefficients do not limit
     the accuracy below the truncation of the series. */
  static const double_double coefficients[16] =
  {
    double_double(0.08333333333333333, 4.625929269271485e-18),
    double_double(-0.002777777777777778, 1.0601087908747154e-19),
    double_double(0.0007936507936507937, 6.883823317368282e-22),
    double_double(-0.0005952380952380953, 5.36938218754726e-20),
    double_double(0.0008417508417508417, 3.6870174889237694e-20),
    double_double(-0.0019175269175269176, 1.0675702776872475e-19),
    double_double(0.00641025641025641, 2.2240044563805217e-19),
    double_double(-0.029550653594771242, 4.861760957508855e-19),
    double_double(0.17964437236883057, -6.401600482710946e-19),
    double_double(-1.3924322169059011, 1.5837056989230303e-17),
    double_double(13.402864044168393, -6.154114101993966e-16),
    double_double(-156.84828462600203, 9.391823141715389e-15),
    double_double(2193.1033333333335, -1.3339255626002948e-13),
    double_double(-36108.77125372499, 5.897583353514365e-13),
    double_double(691472.268851313, 2.5585296305158e-11),
    double_double(-15238221.539407415, -8.76774522490625e-10)
  };

  const double_double argument(lifted);
  const double_double logArgument = special::cephes::detail::log(argument);
  /* log(sqrt(2 pi)) with its own double-double tail. */
  double_double value = (argument - 0.5) * logArgument - argument + double_double(0.9189385332046727, 7.223936088184323822005778e-17);
  const double_double inverse = 1.0 / argument;
  const double_double inverseSquare = inverse * inverse;
  double_double power = inverse;
  for (UnsignedInteger k = 0; k < 16; ++k)
  {
    value = value + coefficients[k] * power;
    power = power * inverseSquare;
  }
  return value - shift;
}


/* log Gamma of the prefactor arguments, summed in double-double. */
double_double logGammaSum(const Point & theta, const Scalar beta)
{
  /* The sum of the shape parameters is exact in double up to the rounding of
     the sum itself, which is orders of magnitude finer than the rounding the
     double-double arithmetic removes here. */
  double_double value = logGammaDoubleDouble(beta + std::accumulate(theta.begin(), theta.end(), 0.0)) - logGammaDoubleDouble(beta);
  for (const Scalar shape : theta) value = value - logGammaDoubleDouble(shape);
  return value;
}

/* Clip a value to [0, 1].  SpecFunc::Clip01 already performs the clipping;
   the only addition is the NaN fallback.  A NaN cannot be compared with the
   bounds, and letting it through would propagate into the public CDF, so the
   neutral midpoint of the probability range is returned instead. */
Scalar clipProbability(const Scalar value)
{
  if (!(value == value)) return 0.5;
  return SpecFunc::Clip01(value);
}


/* Relative slack granted above a probability bound when accepting a candidate
   estimate: 5e5 times SpecFunc::Precision is 1e-10 with the default precision.
   It absorbs the roundoff accumulated by the quadrature and inclusion-exclusion
   sums while still rejecting a violation of the bound. */
const Scalar boundTolerance = 5.0e5 * SpecFunc::Precision;


/* Exponential of a log-probability.  Unlike std::exp, the result is
   guaranteed to lie in [0, 1]: a non-negative log-probability already means
   a probability of at least one, so it is saturated to 1 instead of
   overflowing above 709; very negative values are flushed to 0 before
   std::exp enters the denormal range.  NaNs are propagated so that the
   caller can apply its fallback. */
Scalar expProbability(const Scalar logValue)
{
  if (!(logValue == logValue)) return logValue;
  if (logValue >= 0.0) return 1.0;
  if (logValue < SpecFunc::LogMinScalar) return 0.0;
  return std::exp(logValue);
}


/* Exponential of a log-probability without the upper saturation, single and
   double-double arguments.  The adaptive box rules compare successive
   quadrature orders on their raw estimate: two over-estimates that both exceed
   one are both saturated to 1.0 by expProbability, and would then look equal and
   converged.  The raw value keeps the difference, so an over-estimating rule is
   rejected instead of certified.  Only the estimates of one ladder use these
   functions; a value returned to the caller is clipped once, after acceptance
   (see insideFrechetBounds). */
Scalar expRawProbability(const Scalar logValue)
{
  if (!(logValue == logValue)) return logValue;
  if (logValue < SpecFunc::LogMinScalar) return 0.0;
  return std::exp(logValue);
}


/* On the log-scale path the double-double argument reaches minus several 1e4
   with the large shape parameters, and rounding it to double before
   exponentiating shifts the result by |argument| * eps, about 1e-12: this is
   the accuracy floor of the rule.  The argument is reduced modulo log(2) in
   double-double, the reduced exponential is evaluated in double-double and the
   power of two is applied by ldexp on the double-double components, which is
   exact, so the only remaining rounding is the one of the returned double. */
Scalar expLogRawProbability(const double_double & logValue)
{
  if (!(logValue.hi == logValue.hi)) return logValue.hi;
  if (logValue.hi < SpecFunc::LogMinScalar) return 0.0;
  if (logValue.hi > 709.0) return std::numeric_limits<Scalar>::infinity();
  const Scalar powerOfTwo = std::floor(logValue.hi / special::cephes::detail::LOG2.hi + 0.5);
  const double_double remainder = logValue - special::cephes::detail::LOG2 * powerOfTwo;
  const double_double mantissa = special::cephes::detail::exp(remainder);
  /* std::ldexp takes the exponent as an int; powerOfTwo is an integral value
     far inside the int range on this branch (|logValue| <= 709). */
  return std::ldexp(mantissa.hi + mantissa.lo, static_cast<int>(powerOfTwo));
}


/* Normalize a positive vector by its largest component and update a log-scale. */
Bool normalizeVector(Point & values, Scalar & logScale)
{
  Scalar maximum = 0.0;
  for (const Scalar value : values) maximum = std::max(maximum, std::abs(value));
  if (!(maximum > 0.0) || !std::isfinite(maximum)) return false;
  for (Scalar & value : values) value /= maximum;
  logScale += std::log(maximum);
  return true;
}


/* Asymptotic normal approximation of the Dirichlet CDF, used when the
   total shape parameter is so large that direct quadrature cannot resolve
   the boundary layer. The orthant probability is evaluated by
   DistFunc::pNormalND, whose quasi-Monte Carlo estimator is described in:
     A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
     Journal of Computational and Graphical Statistics, 1(2), 141-149,
     1992, DOI: 10.1080/10618600.1992.10477010. */
Scalar computeNormalApproximationCDF(const Point & x,
                                     const Point & theta,
                                     const Scalar beta)
{
  const UnsignedInteger n = x.getSize();
  Scalar totalTheta = beta;
  for (const Scalar value : theta) totalTheta += value;
  if (!(totalTheta > 0.0)) return -1.0;

  Point upper(n);
  Point ratio(n);
  CovarianceMatrix correlation(n);
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    ratio[i] = theta[i] / totalTheta;
    const Scalar variance = ratio[i] * (1.0 - ratio[i]) / (totalTheta + 1.0);
    if (!(variance > 0.0)) return -1.0;
    upper[i] = (x[i] - ratio[i]) / std::sqrt(variance);
    if (!(upper[i] == upper[i])) return -1.0;
    /* At eight standard deviations the marginal event is certain to
       double precision, and below minus thirty-eight it is negligible. */
    if (upper[i] > 8.0) upper[i] = 8.0;
    if (upper[i] < -38.0) return 0.0;
  }
  for (UnsignedInteger i = 0; i < n; ++i)
    for (UnsignedInteger j = i + 1; j < n; ++j)
    {
      const Scalar denominator = (1.0 - ratio[i]) * (1.0 - ratio[j]);
      if (!(denominator > 0.0)) return -1.0;
      const Scalar rho = -std::sqrt(ratio[i] * ratio[j] / denominator);
      correlation(i, j) = rho;
    }
  const Point lower(n, SpecFunc::LowestScalar);
  return DistFunc::pNormalND(lower, upper, correlation.computeCholesky());
}


/* Relative tolerance used to recognize an integer shape parameter.  It is
   set to five thousand times SpecFunc::Precision: this leaves room for the
   rounding error of a sum of shape parameters while staying far below any
   non-integer part chosen by the user. */
Bool isIntegerShapeParameter(const Scalar beta, const Scalar roundedBeta)
{
  return std::abs(beta - roundedBeta) <= 5.0e3 * SpecFunc::Precision * std::max(1.0, beta);
}


/* Exact CDF inside the simplex when beta is an integer >= 2.
   With beta = m + 1 and s = 1 - sum(x), expanding
   (s + sum(x_i (1 - t_i)))^m and integrating term by term yields a
   positive finite sum whose terms are convolutions.  This finite
   incomplete-beta expansion is used by the recursive Dirichlet CDF
   algorithms of:
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005;
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9. */
Bool computeIntegerBetaCDF(const Point & x,
                           const Point & theta,
                           const Scalar beta,
                           Scalar & value)
{
  const Scalar roundedBeta = std::round(beta);
  if (!isIntegerShapeParameter(beta, roundedBeta)) return false;
  if (roundedBeta < 2.0) return false;
  const UnsignedInteger m = static_cast<UnsignedInteger>(roundedBeta) - 1;
  if (m > ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumIntegerBeta")) return false;
  const UnsignedInteger n = x.getSize();
  const Scalar slack = 1.0 - std::accumulate(x.begin(), x.end(), 0.0);
  if (slack < 0.0) return false;

  Point g(m + 1, 0.0);
  Point h(m + 1, 0.0);
  Point next(m + 1, 0.0);
  g[0] = 1.0;
  for (UnsignedInteger k = 1; k <= m; ++k) g[k] = g[k - 1] * slack / k;
  Scalar logScale = 0.0;
  if (!normalizeVector(g, logScale)) return false;

  for (UnsignedInteger i = 0; i < n; ++i)
  {
    h[0] = 1.0;
    for (UnsignedInteger k = 1; k <= m; ++k) h[k] = h[k - 1] * x[i] / (theta[i] + k);
    if (!normalizeVector(h, logScale)) return false;
    std::fill(next.begin(), next.end(), 0.0);
    for (UnsignedInteger q = 0; q <= m; ++q)
    {
      Scalar sum = 0.0;
      for (UnsignedInteger j = 0; j <= q; ++j) sum += g[j] * h[q - j];
      next[q] = sum;
    }
    if (!normalizeVector(next, logScale)) return false;
    std::swap(g, next);
  }
  /* Below this value the normalised convolution carries no significant
     digit and the logarithmic term would be dominated by roundoff. */
  if (!(g[m] > 1.0e-280)) return false;
  const Scalar totalTheta = beta + std::accumulate(theta.begin(), theta.end(), 0.0);
  Scalar logPre = SpecFunc::LogGamma(totalTheta);
  for (UnsignedInteger i = 0; i < n; ++i)
    logPre += theta[i] * std::log(x[i]) - SpecFunc::LogGamma(theta[i] + 1.0);
  const Scalar logValue = logPre + logScale + std::log(g[m]);
  value = expProbability(logValue);
  return true;
}


/* Exton-Lauricella F_A representation of the Dirichlet CDF.  Only valid
   inside the simplex.  The F_A series is defined in:
     G. Lauricella, "Sulle funzioni ipergeometriche a piu variabili",
     Rendiconti del Circolo Matematico di Palermo, 7, 111-158, 1893,
     DOI: 10.1007/BF03012437.
   The representation of the Dirichlet CDF used here is given in:
     H. Exton, "Multiple Hypergeometric Functions and Applications",
     Ellis Horwood, Chichester, 1976. */
Bool computeExtonCDF(const Point & x,
                     const Point & theta,
                     const Scalar beta,
                     Scalar & value,
                     Scalar & cancellation)
{
  const UnsignedInteger n = x.getSize();
  const Scalar sumX = std::accumulate(x.begin(), x.end(), 0.0);
  if (sumX >= 1.0) return false;
  const Scalar totalTheta = beta + std::accumulate(theta.begin(), theta.end(), 0.0);
  Scalar logPre = SpecFunc::LogGamma(totalTheta) - SpecFunc::LogGamma(beta);
  for (UnsignedInteger i = 0; i < n; ++i)
    logPre += theta[i] * std::log(x[i]) - SpecFunc::LogGamma(theta[i] + 1.0);

  const Scalar a = 1.0 - beta;
  /* For large beta the alternating Lauricella series loses too many digits
     through cancellation, and the box or upper methods are both cheaper and
     more accurate.  The threshold 256 keeps the cancellation bounded. */
  if ((a != 0.0) && (beta > 256.0)) return false;

  Point c(n);
  for (UnsignedInteger i = 0; i < n; ++i) c[i] = theta[i] + 1.0;
  Scalar logFunction = 0.0;
  Scalar sign = 1.0;
  if (!SpecFunc::LogLauricellaF_A(a, theta, c, x, logFunction, cancellation, sign)) return false;

  value = sign * expProbability(logPre + logFunction);
  return true;
}


/* Mode of the density and width of the layer it concentrates in.  This layer
   diagnostic and the layer-adapted quadrature it drives are specific to this
   implementation; the numerical Dirichlet CDF algorithms they complement are
   described in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   Inside the
   simplex the density is proportional to
   prod_i u_i**(theta_i - 1) * (1 - sum_i u_i)**(beta - 1); with
   alpha_i = theta_i - 1 and D = beta - 1 + sum_i alpha_i, its mode is at
   mode_i = alpha_i / D with 1 - sum_i mode_i = (beta - 1) / D, and the Hessian
   there is diag(alpha_i / mode_i**2) plus the rank-one term
   (beta - 1) / (1 - sum_i mode_i)**2.  The variance of the equivalent
   Gaussian in coordinate i is the diagonal of the inverse Hessian,
     sigma_i**2 = alpha_i * (D - alpha_i) / D**3.
   A zero or negative exponent leaves no interior mode: the integrand is then
   monotone or singular at an endpoint, the Gauss-Jacobi weight absorbs the
   endpoint behaviour exactly, and no layer has to be resolved.  The function
   then returns false and the caller keeps the Gauss-Jacobi route. */
Bool boxLayerParameters(const Point & x,
                        const Point & theta,
                        const Scalar beta,
                        Point & mode,
                        Point & sigma)
{
  const UnsignedInteger n = x.getSize();
  const Scalar betaExponent = beta - 1.0;
  if (!(betaExponent > 0.0)) return false;
  Scalar sumAlpha = 0.0;
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    const Scalar alpha = theta[i] - 1.0;
    if (!(alpha > 0.0)) return false;
    sumAlpha += alpha;
  }
  const Scalar denominator = betaExponent + sumAlpha;
  mode = Point(n);
  sigma = Point(n);
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    const Scalar alpha = theta[i] - 1.0;
    mode[i] = alpha / denominator;
    /* sigma_i = sqrt(alpha * (D - alpha) / D) / D, written so that no
       intermediate product overflows before the square root. */
    const Scalar scaledVariance = alpha * (denominator - alpha) / denominator;
    sigma[i] = std::sqrt(scaledVariance) / denominator;
    if (!(sigma[i] > 0.0) || !std::isfinite(sigma[i])) return false;
  }
  return true;
}


/* Number of nodes per coordinate that a *uniform* tensor rule on the box
   [0, x_1] x ... x [0, x_n] needs to resolve the layer of the density, the
   smallest node spacing of such a rule being of the order of x_i / order.  The
   saturating order 1e6 lies far above the largest order the tensor node budget
   allows, so it cannot hide a feasible order.
   It has two uses.  A positive value means that every exponent is positive,
   i.e. that the density has an interior mode and that the layer-adapted rule
   applies; that rule needs an order which does not depend on the shape
   parameters, and which the estimate below therefore overstates.  When the
   Gauss-Jacobi rule is the one actually used, the same estimate measures how
   far it resolves the layer and is reported to the user when the order used is
   coarser.  Measured: 112 in dimension four at theta_i = 1e4, i.e. 1.6e8
   tensor nodes, against the 32 nodes per coordinate the layer-adapted rule
   needs there, and 388 in dimension two at 1e5. */
UnsignedInteger boxLayerOrder(const Point & x, const Point & theta, const Scalar beta)
{
  Point mode;
  Point sigma;
  if (!boxLayerParameters(x, theta, beta, mode, sigma)) return 0;
  Scalar requiredOrder = 0.0;
  for (UnsignedInteger i = 0; i < x.getSize(); ++i)
    requiredOrder = std::max(requiredOrder, x[i] / sigma[i]);
  if (!(requiredOrder < 1.0e6)) return 1000000;
  return static_cast<UnsignedInteger>(std::ceil(requiredOrder));
}


/* Composite Gauss-Legendre rule of coordinate i on [lower, upper], using the
   layer-adapted quadrature of the numerical Dirichlet CDF algorithms in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   The panels
   bracket the layer [mode - 12 * sigma, mode + 12 * sigma] intersected with the
   integration interval, because the kink of a panel boundary across the layer
   would be the dominant error, and each panel receives a number of nodes
   proportional to its share of the marginal integrand
   u**(shape - 1), so that the layer is resolved without paying for the
   exponential tail. */
void buildGradedRule(const Scalar lower,
                     const Scalar upper,
                     const Scalar shape,
                     const Scalar mode,
                     const Scalar sigma,
                     const UnsignedInteger order,
                     Point & nodes,
                     Point & weights)
{
  /* Whether the interval misses the layer, in which case the integrand is
     monotone over it and the panels are the geometric ones built below rather
     than a bracket of the layer.  The test is on the layer itself, not on the
     mode, which commonly falls exactly on the upper corner of the box. */
  /* Twelve standard deviations: the Gaussian tail beyond that is below 1e-32,
     so it is negligible, while the panel stays narrow enough for the node
     allocation below to resolve the layer.  Measured on the trivariate case at
     theta = 1e4, the value is stable to 5e-14 relative for any factor between
     six and twenty-four, and six leaves the tail inside the panel outside the
     layer where it is not resolved. */
  const Scalar halfWidth = 12.0 * sigma;
  Point cuts(1, lower);
  const Scalar lowerLayerEdge = mode - halfWidth;
  const Scalar upperLayerEdge = mode + halfWidth;
  if ((lowerLayerEdge > lower) && (lowerLayerEdge < upper)) cuts.add(lowerLayerEdge);
  if ((upperLayerEdge > lower) && (upperLayerEdge < upper)) cuts.add(upperLayerEdge);
  /* When the layer lies entirely outside the interval, the integrand is
     monotone over it and its decay is attached to the end closest to the mode,
     with a length of the order of (upper - lower) / (shape - 1).  Panels of
     geometrically decreasing width towards that end resolve the decay, the two
     extra decades putting the first nodes inside it. */
  const Bool outsideLayer = (mode + halfWidth <= lower) || (mode - halfWidth >= upper);
  if (outsideLayer)
  {
    const Scalar width = upper - lower;
    const UnsignedInteger depth = std::min(UnsignedInteger(12), static_cast<UnsignedInteger>(std::ceil(std::log10(std::max(2.0, shape)))) + 2);
    Point geometricCuts;
    for (UnsignedInteger k = depth; k > 0; --k)
    {
      const Scalar offset = width * std::pow(10.0, -1.0 * k);
      const Scalar cut = (mode <= lower ? lower + offset : upper - offset);
      if ((cut > lower) && (cut < upper)) geometricCuts.add(cut);
    }
    for (UnsignedInteger k = 0; k < geometricCuts.getSize(); ++k) cuts.add(geometricCuts[k]);
    std::sort(cuts.begin(), cuts.end());
  }
  if (cuts[cuts.getSize() - 1] < upper) cuts.add(upper);

  const UnsignedInteger numberOfPanels = cuts.getSize() - 1;
  /* The nodes follow the mass of the marginal integrand over the panels.  When
     the interval lies outside the layer the mass heuristic above does not
     apply: the panel widths are geometric there, so each of them carries a
     comparable share of the decay and an equal allocation is what makes the
     successive orders converge.  The mass-based allocation, applied there,
     starves the panels next to the edge of the interval, where the whole
     content lies, and the ladder converges to a wrong value. */
  Point logMass(numberOfPanels);
  for (UnsignedInteger k = 0; k < numberOfPanels; ++k)
  {
    const Scalar middle = 0.5 * (cuts[k] + cuts[k + 1]);
    logMass[k] = (outsideLayer ? 0.0 : std::log(cuts[k + 1] - cuts[k]) + (shape - 1.0) * std::log(middle));
  }
  Scalar maxLogMass = *std::max_element(logMass.begin(), logMass.end());
  Point mass(numberOfPanels);
  Scalar totalMass = 0.0;
  for (UnsignedInteger k = 0; k < numberOfPanels; ++k)
  {
    mass[k] = (std::isfinite(maxLogMass) ? std::exp(logMass[k] - maxLogMass) : 1.0);
    totalMass += mass[k];
  }
  nodes = Point(0);
  weights = Point(0);
  for (UnsignedInteger k = 0; k < numberOfPanels; ++k)
  {
    /* At least two nodes per panel so that a negligible panel still carries a
       Gauss-Legendre rule of its own. */
    const UnsignedInteger panelOrder = std::max(UnsignedInteger(2), static_cast<UnsignedInteger>(std::lround(order * mass[k] / totalMass)));
    Point panelWeights;
    const Point panelNodes(LegendreFactory().getNodesAndWeights(panelOrder, panelWeights));
    const Scalar panelLower = cuts[k];
    const Scalar width = cuts[k + 1] - panelLower;
    for (UnsignedInteger j = 0; j < panelOrder; ++j)
    {
      nodes.add(panelLower + 0.5 * width * (panelNodes[j] + 1.0));
      weights.add(width * panelWeights[j]);
    }
  }
}


/* Single Gauss-Legendre rule of coordinate i on [lower, upper], used when the
   density has no interior mode to grade the panels around, in the numerical
   Dirichlet CDF algorithms of:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005. */
void buildLegendreRule(const Scalar lower,
                       const Scalar upper,
                       const UnsignedInteger order,
                       Point & nodes,
                       Point & weights)
{
  Point panelWeights;
  const Point panelNodes(LegendreFactory().getNodesAndWeights(order, panelWeights));
  const Scalar width = upper - lower;
  nodes = Point(order);
  weights = Point(order);
  for (UnsignedInteger j = 0; j < order; ++j)
  {
    nodes[j] = lower + 0.5 * width * (panelNodes[j] + 1.0);
    weights[j] = width * panelWeights[j];
  }
}


/* Tensor product of the coordinate rules above on the box
   [lower_1, upper_1] x ... x [lower_n, upper_n], evaluated with the same
   logarithmic accumulation as the Gauss-Jacobi box rule.  The numerical
   Dirichlet CDF algorithms are described in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   Unlike that rule,
   the weight is identically one, so the full density has to be evaluated,
   including the factor prod_i u_i**(theta_i - 1) that the Gauss-Jacobi weight
   carries implicitly, and the prefactor therefore loses the x_i**theta_i
   factors.  When the box is anchored at the origin this is the layer-adapted
   CDF rule; a lower corner away from the origin gives the probability content
   of the box. */
Bool computeBoxProbabilityForOrder(const Point & lower,
                                   const Point & upper,
                                   const Point & theta,
                                   const Scalar beta,
                                   const UnsignedInteger order,
                                   Scalar & value,
                                   Bool & overBudget)
{
  const UnsignedInteger n = upper.getSize();
  Point mode;
  Point sigma;
  overBudget = false;
  const Bool graded = boxLayerParameters(upper, theta, beta, mode, sigma);
  if (!(std::accumulate(upper.begin(), upper.end(), 0.0) < 1.0)) return false;

  Point nodes;
  Point weights;
  Collection<Point> coordinateNodes(n);
  Collection<Point> coordinateWeights(n);
  const UnsignedInteger maxUnsigned = SpecFunc::MaxUnsignedInteger;
  const UnsignedInteger budget = ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes");
  UnsignedInteger numberOfNodes = 1;
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    if (graded) buildGradedRule(lower[i], upper[i], theta[i], mode[i], sigma[i], order, nodes, weights);
    else buildLegendreRule(lower[i], upper[i], order, nodes, weights);
    if (numberOfNodes > maxUnsigned / nodes.getSize())
    {
      overBudget = true;
      return false;
    }
    numberOfNodes *= nodes.getSize();
    coordinateNodes[i] = nodes;
    coordinateWeights[i] = weights;
  }
  /* Bound the memory and the number of terms of the tensor product. */
  if (numberOfNodes > budget)
  {
    overBudget = true;
    return false;
  }

  /* The weight is the full density normalisation, without the x_i**theta_i
     factors that the Gauss-Jacobi box rule absorbs.  It is accumulated in
     double-double because the log-scale path cancels it against the terms,
     each of the same magnitude, see logGammaDoubleDouble. */
  const double_double logPre = logGammaSum(theta, beta);
  const Bool useLog = (logPre.hi > 650.0);

  /* Precompute the contribution of every node to the product of the density
     factors, so that the tensor loop evaluates only the slack term.  The
     coordinate cost of the loop drops from n logarithms per node to one.  The
     logged contributions are kept in double-double: at theta = 1e4 a term is of
     the order of 1e4 and its double rounding, propagated to the exponential,
     is the accuracy floor of the rule once the prefactor is exact. */
  Collection<Collection<double_double> > logNodesWeighted(n);
  Collection<Point> powerNodesWeighted(n);
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    const UnsignedInteger coordinateOrder = coordinateNodes[i].getSize();
    if (useLog)
    {
      logNodesWeighted[i] = Collection<double_double>(coordinateOrder);
      for (UnsignedInteger j = 0; j < coordinateOrder; ++j)
      {
        /* A zero weight contributes nothing; the double-double arithmetic has
           no usable infinity (adding an infinite leading term to a finite one
           leaves a NaN in the error term), so the sentinel is a NaN, which the
           finiteness test of the accumulation rejects as well. */
        const double_double logWeight = (coordinateWeights[i][j] > 0.0 ? special::cephes::detail::log(double_double(coordinateWeights[i][j])) : special::cephes::detail::quiet_NaN());
        logNodesWeighted[i][j] = logWeight + (theta[i] - 1.0) * special::cephes::detail::log(double_double(coordinateNodes[i][j]));
      }
    }
    else
    {
      powerNodesWeighted[i] = Point(coordinateOrder);
      for (UnsignedInteger j = 0; j < coordinateOrder; ++j)
        powerNodesWeighted[i][j] = coordinateWeights[i][j] * std::pow(coordinateNodes[i][j], theta[i] - 1.0);
    }
  }

  Scalar total = 0.0;
  /* The largest term met so far and the sum of the terms relative to it.  The
     flag avoids an infinite sentinel, which the double-double arithmetic of
     the comparison and of the difference does not support. */
  Bool hasLogTerm = false;
  double_double maxLogTerm(0.0);
  double_double logTotal(0.0);
  Indices index(n, 0);
  while (true)
  {
    /* The slack 1 - sum is raised to the power beta - 1, so the log of the
       integrand carries (beta - 1) log(1 - sum): with the node coordinates
       summed in double, 1 - sum would be rounded at ulp(sum) and the log
       integrand would move by (beta - 1) * ulp(sum) / (1 - sum), i.e. 3e-12
       at beta = 1e5, which was the measured accuracy floor of the rule.  The
       sum of the n node doubles is exact in double-double, and so is the
       difference 1 - sum, which is why the logarithm below takes the slack
       itself instead of the log1p of an argument rounded to double. */
    double_double sum(0.0);
    Scalar weight = 1.0;
    double_double logIntegrand(0.0);
    for (UnsignedInteger i = 0; i < n; ++i)
    {
      sum = sum + coordinateNodes[i][index[i]];
      if (useLog) logIntegrand = logIntegrand + logNodesWeighted[i][index[i]];
      else weight *= powerNodesWeighted[i][index[i]];
    }
    /* The nodes lie in the box, so sum < 1 holds as soon as the upper corner
       is inside the simplex; the test keeps the rule correct on the boundary. */
    if (sum < 1.0)
    {
      if (useLog)
      {
        if (beta != 1.0) logIntegrand = logIntegrand + (beta - 1.0) * special::cephes::detail::log(double_double(1.0) - sum);
        if (std::isfinite(logIntegrand.hi))
        {
          if (!hasLogTerm)
          {
            maxLogTerm = logIntegrand;
            logTotal = double_double(1.0);
            hasLogTerm = true;
          }
          else if (maxLogTerm < logIntegrand)
          {
            logTotal = logTotal * std::exp(static_cast<double>(maxLogTerm - logIntegrand)) + 1.0;
            maxLogTerm = logIntegrand;
          }
          else logTotal = logTotal + std::exp(static_cast<double>(logIntegrand - maxLogTerm));
        }
      }
      else total += weight * std::pow(1.0 - (sum.hi + sum.lo), beta - 1.0);
    }
    UnsignedInteger position = 0;
    while (position < n)
    {
      ++index[position];
      if (index[position] < coordinateNodes[position].getSize()) break;
      index[position] = 0;
      ++position;
    }
    if (position == n) break;
  }

  if (useLog)
  {
    if (!hasLogTerm || !(logTotal.hi > 0.0) || !std::isfinite(maxLogTerm.hi)) value = 0.0;
    else value = expLogRawProbability(logPre + maxLogTerm + special::cephes::detail::log(logTotal));
  }
  else if (!(total > 0.0)) value = 0.0;
  else value = expRawProbability(logPre.hi + std::log(total));
  return true;
}


/* Ascending orders of the tensor rule on the box [lower, upper] until two
   successive values agree, in the numerical Dirichlet CDF algorithms of:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   The order is the number of nodes per coordinate,
   and the rule resolves the Gaussian core of the layer with an order that
   hardly depends on the shape parameters: the layer is rescaled by sigma, and
   the density is a fixed Gaussian in the scaled variable.  The ladder is capped
   at 64 nodes per coordinate, where a single evaluation already costs 1.7e7
   nodes in dimension four, and by the tensor node budget.  The last attempted
   order is returned even when the rule does not converge, so that the caller
   can report it. */
Bool computeBoxProbabilityAdaptive(const Point & lower,
                                   const Point & upper,
                                   const Point & theta,
                                   const Scalar beta,
                                   const UnsignedInteger maximumOrder,
                                   Scalar & value,
                                   UnsignedInteger & usedOrder,
                                   Bool & overBudget,
                                   Bool & converged)
{
  const Scalar tolerance = ResourceMap::GetAsScalar("Dirichlet-CDFBoxTolerance");
  const UnsignedInteger maximumGradedOrder = std::min(maximumOrder, UnsignedInteger(64));
  UnsignedInteger order = std::min(maximumGradedOrder, UnsignedInteger(8));
  usedOrder = 0;
  overBudget = false;
  converged = false;
  Scalar previous = 0.0;
  Bool hasPrevious = false;
  while (true)
  {
    Scalar current = 0.0;
    Bool rungOverBudget = false;
    if (!computeBoxProbabilityForOrder(lower, upper, theta, beta, order, current, rungOverBudget))
    {
      /* A rule rejected because its node count exceeds the tensor budget cannot
         be refined any further: the caller reports the budget as the limit. */
      overBudget = rungOverBudget;
      break;
    }
    usedOrder = order;
    if (!(current == current) || !std::isfinite(current))
    {
      value = previous;
      return hasPrevious;
    }
    if (hasPrevious && (std::abs(current - previous) <= tolerance * std::max(current, SpecFunc::MinScalar)))
    {
      value = current;
      converged = true;
      return true;
    }
    previous = current;
    hasPrevious = true;
    if (order >= maximumGradedOrder)
    {
      value = previous;
      return hasPrevious;
    }
    order = std::min(maximumGradedOrder, 2 * order);
  }
  /* The node budget rejects every remaining rung: keep the last completed
     value, if any, for the caller to accept with a warning; only a ladder
     with no completed evaluation has no estimate. */
  value = previous;
  return hasPrevious;
}


/* Tensor Gauss-Jacobi quadrature of the box [0,x_1] x ... x [0,x_n]
   when x is inside the simplex.  The numerical Dirichlet CDF algorithms are
   described in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005. */
Bool computeBoxCDF(const Point & x,
                   const Point & theta,
                   const Scalar beta,
                   const UnsignedInteger order,
                   Scalar & value)
{
  const UnsignedInteger n = x.getSize();
  UnsignedInteger numberOfNodes = 1;
  const UnsignedInteger maxUnsigned = SpecFunc::MaxUnsignedInteger;
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    if (numberOfNodes > maxUnsigned / order) return false;
    numberOfNodes *= order;
  }
  /* Bound the memory and the number of terms of the tensor product. */
  if (numberOfNodes > ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes")) return false;

  Matrix nodes(n, order);
  Matrix weights(n, order);
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    Point marginalWeights;
    const Point marginalNodes(JacobiFactory(theta[i], 1.0).getNodesAndWeights(order, marginalWeights));
    for (UnsignedInteger j = 0; j < order; ++j)
    {
      nodes(i, j) = 0.5 * (marginalNodes[j] + 1.0);
      weights(i, j) = marginalWeights[j];
    }
  }

  const Scalar totalTheta = beta + std::accumulate(theta.begin(), theta.end(), 0.0);
  Scalar logPre = SpecFunc::LogGamma(totalTheta) - SpecFunc::LogGamma(beta);
  for (UnsignedInteger i = 0; i < n; ++i)
    logPre += theta[i] * std::log(x[i]) - SpecFunc::LogGamma(theta[i] + 1.0);

  /* For large shape parameters logPre is large and the weighted sum
     underflows: accumulate it in logarithmic scale in that case.  The
     switch is set at 650, below log(max double) ~ 709, so that the final
     exponentiation cannot overflow, while staying well above the range
     where the direct sum is accurate. */
  const Bool useLog = (logPre > 650.0);
  Matrix logWeights;
  if (useLog)
  {
    logWeights = Matrix(n, order);
    for (UnsignedInteger i = 0; i < n; ++i)
      for (UnsignedInteger j = 0; j < order; ++j)
        logWeights(i, j) = (weights(i, j) > 0.0 ? std::log(weights(i, j)) : -std::numeric_limits<Scalar>::infinity());
  }

  Scalar total = 0.0;
  Scalar maxLogTerm = -std::numeric_limits<Scalar>::infinity();
  Scalar logTotal = 0.0;
  Indices index(n, 0);
  while (true)
  {
    Scalar sum = 0.0;
    Scalar weight = 1.0;
    Scalar logWeight = 0.0;
    for (UnsignedInteger i = 0; i < n; ++i)
    {
      sum += x[i] * nodes(i, index[i]);
      if (useLog) logWeight += logWeights(i, index[i]);
      else weight *= weights(i, index[i]);
    }
    if (sum < 1.0)
    {
      if (useLog)
      {
        const Scalar logIntegrand = (beta == 1.0 ? 0.0 : (beta - 1.0) * std::log1p(-sum));
        const Scalar logTerm = logWeight + logIntegrand;
        if (std::isfinite(logTerm))
        {
          if (logTerm > maxLogTerm)
          {
            logTotal = logTotal * std::exp(maxLogTerm - logTerm) + 1.0;
            maxLogTerm = logTerm;
          }
          else logTotal += std::exp(logTerm - maxLogTerm);
        }
      }
      else if (beta == 1.0) total += weight;
      else total += weight * std::pow(1.0 - sum, beta - 1.0);
    }
    UnsignedInteger position = 0;
    while (position < n)
    {
      ++index[position];
      if (index[position] < order) break;
      index[position] = 0;
      ++position;
    }
    if (position == n) break;
  }

  if (useLog)
  {
    if (!(logTotal > 0.0) || !std::isfinite(maxLogTerm)) value = 0.0;
    else
    {
      const Scalar logValue = logPre + maxLogTerm + std::log(logTotal);
      value = expRawProbability(logValue);
    }
  }
  else if (!(total > 0.0)) value = 0.0;
  else
  {
    const Scalar logValue = logPre + std::log(total);
    value = expRawProbability(logValue);
  }
  return true;
}


Bool computeBoxCDFAdaptive(const Point & x,
                           const Point & theta,
                           const Scalar beta,
                           const UnsignedInteger maximumOrder,
                           Scalar & value)
{
  const UnsignedInteger n = x.getSize();
  const Scalar tolerance = ResourceMap::GetAsScalar("Dirichlet-CDFBoxTolerance");
  /* Start from order 8, or 6 from dimension 6 where one tensor-product
     evaluation is already expensive, then refine until two successive
     orders agree or the user maximum order is reached. */
  UnsignedInteger order = std::min(maximumOrder, (n >= 6 ? 6UL : 8UL));
  Scalar previous = 0.0;
  Bool hasPrevious = false;
  while (true)
  {
    Scalar current = 0.0;
    if (!computeBoxCDF(x, theta, beta, order, current)) return false;
    if (!(current == current) || !std::isfinite(current)) return false;
    if (hasPrevious && (std::abs(current - previous) <= tolerance * std::max(current, SpecFunc::MinScalar)))
    {
      value = current;
      return true;
    }
    previous = current;
    hasPrevious = true;
    if (order >= maximumOrder)
    {
      value = previous;
      return false;
    }
    /* Refine by 4 or 8 so that convergence is reached in a few iterations;
       use 2 in dimension 6 and above, where each evaluation is expensive. */
    UnsignedInteger step = (order < 16 ? 4 : 8);
    if (n >= 6) step = 2;
    order = std::min(maximumOrder, order + step);
  }
}


/* Largest tensor-product order whose node count does not exceed the
   documented node budget.  It bounds the fallback cost in every dimension. */
UnsignedInteger maximumTensorOrder(const UnsignedInteger dimension)
{
  const UnsignedInteger budget = ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes");
  /* A tensor product of dimension zero or one has no node-count constraint
     beyond the budget itself. */
  if (dimension <= 1) return std::max(UnsignedInteger(1), budget);
  UnsignedInteger maximumOrder = 1;
  for (UnsignedInteger order = 2; ; ++order)
  {
    UnsignedInteger numberOfNodes = 1;
    Bool fits = true;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      if (numberOfNodes > budget / order)
      {
        fits = false;
        break;
      }
      numberOfNodes *= order;
    }
    if (!fits) return maximumOrder;
    maximumOrder = order;
  }
}


/* Order of the single fallback evaluation of the box quadrature, used when
   the adaptive rule stops at the user order without certifying convergence.
   One escalation step, four times the user order, reaches the measured
   accuracy of the large-shape cases.  When four times the user order does
   not fit the tensor budget, the largest order that does fit is used instead
   of halving, which would discard part of the available budget. */
UnsignedInteger boxFallbackOrder(const UnsignedInteger dimension,
                                 const UnsignedInteger standardOrder)
{
  const UnsignedInteger factor = 4;
  UnsignedInteger escalatedOrder = standardOrder;
  if (standardOrder <= std::numeric_limits<UnsignedInteger>::max() / factor) escalatedOrder = factor * standardOrder;
  return std::max(standardOrder, std::min(escalatedOrder, maximumTensorOrder(dimension)));
}


UnsignedInteger upperQuadratureOrder(const UnsignedInteger subsetDimension,
                                     const UnsignedInteger maximumOrder,
                                     const Bool singular)
{
  /* Quadrature orders of an upper corner of dimension k.  They are chosen
     so that the Gauss-Jacobi rule resolves the smooth part of the
     integrand: singular shapes need a higher order because of the
     integrable power behaviour near the corner, while the cost grows like
     order^k.  The result is capped by the user maximum order and floored
     at 3 to keep at least three nodes in the rule. */
  UnsignedInteger order = 12;
  if (singular)
  {
    if (subsetDimension <= 2) order = 40;
    else if (subsetDimension == 3) order = 32;
    else if (subsetDimension == 4) order = 20;
    else if (subsetDimension == 5) order = 14;
    else if (subsetDimension == 6) order = 10;
    else order = 8;
  }
  else
  {
    if (subsetDimension <= 2) order = 16;
    else if (subsetDimension == 3) order = 12;
    else if (subsetDimension == 4) order = 8;
    else if (subsetDimension == 5) order = 5;
    else order = 4;
  }
  return std::max(3UL, std::min(maximumOrder, order));
}


/* Integral of the upper corner {X_i > x_i, i in subset}, following the
   numerical Dirichlet CDF algorithms of:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   The case of a singleton is exact and computed with the beta survival function. */
Bool computeUpperCornerIntegral(const Point & x,
                                const Point & theta,
                                const Scalar beta,
                                const Indices & subset,
                                const UnsignedInteger order,
                                Scalar & value)
{
  const UnsignedInteger k = subset.getSize();
  const Scalar totalTheta = beta + std::accumulate(theta.begin(), theta.end(), 0.0);
  if (k == 1)
  {
    const UnsignedInteger i = subset[0];
    value = DistFunc::pBeta(theta[i], totalTheta - theta[i], x[i], true);
    return true;
  }
  Scalar subsetTheta = 0.0;
  Scalar subsetX = 0.0;
  for (const UnsignedInteger i : subset)
  {
    subsetTheta += theta[i];
    subsetX += x[i];
  }
  const Scalar slack = 1.0 - subsetX;
  if (!(slack > 0.0)) return false;
  const Scalar betaSubset = totalTheta - subsetTheta;

  Matrix nodes(k, order);
  Matrix weights(k, order);
  for (UnsignedInteger j = 0; j < k; ++j)
  {
    const Scalar alpha = betaSubset - 1.0 + (1.0 * (k - 1 - j));
    const Scalar shape = alpha + 1.0;
    /* Above one million the Jacobi nodes become expensive to compute and
       the large-shape normal approximation is both cheaper and accurate. */
    if (!(shape > 0.0) || !std::isfinite(shape) || (shape > 1.0e6)) return false;
    Point marginalWeights;
    const Point marginalNodes(JacobiFactory(1.0, shape).getNodesAndWeights(order, marginalWeights));
    for (UnsignedInteger q = 0; q < order; ++q)
    {
      nodes(j, q) = 0.5 * (marginalNodes[q] + 1.0);
      weights(j, q) = marginalWeights[q] / shape;
    }
  }

  Scalar logC = SpecFunc::LogGamma(totalTheta) - SpecFunc::LogGamma(betaSubset);
  for (const UnsignedInteger i : subset) logC -= SpecFunc::LogGamma(theta[i]);
  const Scalar logScale = logC + (betaSubset + k - 1.0) * std::log(slack);

  /* For large shape parameters the weighted sum underflows: accumulate it
     in logarithmic scale in that case. */
  /* Same log-scale switch as in the box quadrature: 650 is below
     log(max double) ~ 709 to keep the final exponentiation finite. */
  const Bool useLog = (logScale > 650.0);
  Matrix logWeights;
  if (useLog)
  {
    logWeights = Matrix(k, order);
    for (UnsignedInteger j = 0; j < k; ++j)
      for (UnsignedInteger q = 0; q < order; ++q)
        logWeights(j, q) = (weights(j, q) > 0.0 ? std::log(weights(j, q)) : -std::numeric_limits<Scalar>::infinity());
  }

  Scalar total = 0.0;
  Scalar maxLogTerm = -std::numeric_limits<Scalar>::infinity();
  Scalar logTotal = 0.0;
  Indices index(k, 0);
  Point z(k, 0.0);
  while (true)
  {
    Scalar running = 1.0;
    Scalar weight = 1.0;
    Scalar logWeight = 0.0;
    for (UnsignedInteger j = 0; j < k; ++j)
    {
      const Scalar node = nodes(j, index[j]);
      z[j] = running * node;
      running *= 1.0 - node;
      if (useLog) logWeight += logWeights(j, index[j]);
      else weight *= weights(j, index[j]);
    }
    Scalar product = 1.0;
    Scalar logProduct = 0.0;
    for (UnsignedInteger j = 0; j < k; ++j)
    {
      const UnsignedInteger i = subset[j];
      const Scalar base = x[i] + slack * z[j];
      if (!(base > 0.0)) return false;
      if (useLog) logProduct += (theta[i] - 1.0) * std::log(base);
      else product *= std::pow(base, theta[i] - 1.0);
    }
    if (useLog)
    {
      const Scalar logTerm = logWeight + logProduct;
      if (std::isfinite(logTerm))
      {
        if (logTerm > maxLogTerm)
        {
          logTotal = logTotal * std::exp(maxLogTerm - logTerm) + 1.0;
          maxLogTerm = logTerm;
        }
        else logTotal += std::exp(logTerm - maxLogTerm);
      }
    }
    else total += weight * product;
    UnsignedInteger position = 0;
    while (position < k)
    {
      ++index[position];
      if (index[position] < order) break;
      index[position] = 0;
      ++position;
    }
    if (position == k) break;
  }

  Scalar logValue = 0.0;
  if (useLog)
  {
    if (!(logTotal > 0.0) || !std::isfinite(maxLogTerm)) return false;
    logValue = logScale + maxLogTerm + std::log(logTotal);
  }
  else
  {
    if (!(total > 0.0) || !std::isfinite(total)) return false;
    logValue = logScale + std::log(total);
  }
  value = expProbability(logValue);
  return true;
}


/* Node count of a tensor product of order**dimension nodes, rejecting an
   overflow.  A rule rejected by the node budget cannot be evaluated further. */
Bool tensorNodeCount(const UnsignedInteger dimension,
                     const UnsignedInteger order,
                     UnsignedInteger & numberOfNodes)
{
  const UnsignedInteger maximumUnsigned = SpecFunc::MaxUnsignedInteger;
  numberOfNodes = 1;
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (numberOfNodes > maximumUnsigned / order) return false;
    numberOfNodes *= order;
  }
  return true;
}


/* Whether the base Gauss-Jacobi rule of an upper corner integrates its
   integrand exactly, in the upper-corner route of:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   The shifted powers (x_i + slack z_i)**(theta_i - 1) are
   polynomials of total degree sum_{i in subset}(theta_i - 1) when every shape
   theta_i of the subset is an integer at least one; the Gauss-Jacobi weight
   absorbs the remaining betaSubset factor for any betaSubset > 0 and an order
   m rule is exact up to degree 2 m - 1. */
Bool upperCornerBaseRuleIsExact(const Point & theta,
                                const Indices & subset,
                                const UnsignedInteger order)
{
  const UnsignedInteger k = subset.getSize();
  if (k <= 1) return true;
  const Scalar maximumDegree = 2.0 * (1.0 * order) - 1.0;
  Scalar degree = 0.0;
  for (const UnsignedInteger i : subset)
  {
    const Scalar roundedShape = std::round(theta[i]);
    if ((roundedShape < 1.0) || !isIntegerShapeParameter(theta[i], roundedShape)) return false;
    degree += roundedShape - 1.0;
    if (degree > maximumDegree) return false;
  }
  return true;
}


/* Integrate an upper corner with the order chosen for its dimension, then
   refine until two successive orders agree, in the upper-corner route of:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   A corner whose quadrature
   cannot be refined, because the user order or the tensor-node budget
   forbids a second evaluation, keeps its base-order value.  The tensor-node
   budget is shared by every corner and refinement of the inclusion-exclusion
   sum: each evaluation subtracts its node count from remainingNodes. */
Bool computeUpperCornerAdaptive(const Point & x,
                                const Point & theta,
                                const Scalar beta,
                                const Indices & subset,
                                const UnsignedInteger maximumOrder,
                                const Bool singular,
                                UnsignedInteger & remainingNodes,
                                Scalar & value)
{
  const UnsignedInteger k = subset.getSize();
  const UnsignedInteger order = upperQuadratureOrder(k, maximumOrder, singular);
  Scalar integral = 0.0;
  if (k > 1)
  {
    UnsignedInteger numberOfNodes = 0;
    if (!tensorNodeCount(k, order, numberOfNodes) || (numberOfNodes > remainingNodes)) return false;
    remainingNodes -= numberOfNodes;
  }
  if (!computeUpperCornerIntegral(x, theta, beta, subset, order, integral)) return false;
  if (k > 1)
  {
    const Scalar cornerTolerance = ResourceMap::GetAsScalar("Dirichlet-CDFUpperQuadratureTolerance");
    Bool compared = false;
    Bool converged = false;
    UnsignedInteger currentOrder = order;
    Scalar current = integral;
    /* The refinement is bounded independently of the user order so that
       the inclusion-exclusion cost stays predictable; the box fallback
       covers the cases that need more. */
    const UnsignedInteger maximumRefinements = 8;
    UnsignedInteger refinements = 0;
    while (refinements < maximumRefinements)
    {
      /* The usual step is four orders; a smaller step is only needed when
         the sum would overflow an UnsignedInteger. */
      const UnsignedInteger refinedOrder = (currentOrder > std::numeric_limits<UnsignedInteger>::max() - 4)
                                           ? maximumOrder
                                           : std::min(maximumOrder, currentOrder + 4);
      if (refinedOrder <= currentOrder) break;
      UnsignedInteger refinedNodes = 0;
      if (!tensorNodeCount(k, refinedOrder, refinedNodes) || (refinedNodes > remainingNodes)) break;
      remainingNodes -= refinedNodes;
      ++refinements;
      Scalar refined = 0.0;
      if (!computeUpperCornerIntegral(x, theta, beta, subset, refinedOrder, refined)) return false;
      compared = true;
      const Scalar scale = std::max(std::max(std::abs(refined), std::abs(current)), SpecFunc::MinScalar);
      if (std::abs(refined - current) <= cornerTolerance * scale)
      {
        current = refined;
        converged = true;
        break;
      }
      current = refined;
      currentOrder = refinedOrder;
    }
    if (compared && !converged) return false;
    /* Without a second evaluation, the base rule is certified only when it
       integrates the polynomial integrand exactly. */
    if (!compared && !upperCornerBaseRuleIsExact(theta, subset, order)) return false;
    integral = current;
  }
  value = integral;
  return true;
}


/* Inclusion-exclusion over the upper corners, each corner integral being
   evaluated by Gauss-Jacobi quadrature.  This is the algorithm described
   in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005. */
Bool computeUpperCDF(const Point & x,
                     const Point & theta,
                     const Scalar beta,
                     const UnsignedInteger maximumOrder,
                     Scalar & value,
                     Scalar & absoluteSum)
{
  const UnsignedInteger n = x.getSize();
  if (n > ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumQuadratureDimension")) return false;
  Bool singular = (beta < 1.0);
  for (const Scalar shape : theta) singular = singular || (shape < 1.0);
  /* High-order tensor quadrature is too expensive for singular shapes
     beyond the box dimension. */
  if (singular && (n > ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumBoxDimension"))) return false;
  Scalar sum = 0.0;
  absoluteSum = 0.0;
  UnsignedInteger remainingNodes = ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes");
  Indices subset;
  /* The subsets are enumerated with a bit mask: protect the shift when a
     user raises the maximum dimension above the word size. */
  if (n >= static_cast<UnsignedInteger>(std::numeric_limits<UnsignedInteger>::digits)) return false;
  const UnsignedInteger numberOfSubsets = (static_cast<UnsignedInteger>(1) << n);
  for (UnsignedInteger mask = 1; mask < numberOfSubsets; ++mask)
  {
    subset.clear();
    Scalar subsetX = 0.0;
    for (UnsignedInteger i = 0; i < n; ++i)
      if (mask & (static_cast<UnsignedInteger>(1) << i))
      {
        subset.add(i);
        subsetX += x[i];
      }
    if (subsetX >= 1.0) continue;
    Scalar integral = 0.0;
    if (!computeUpperCornerAdaptive(x, theta, beta, subset, maximumOrder, singular, remainingNodes, integral)) return false;
    const UnsignedInteger k = subset.getSize();
    const Scalar signedIntegral = ((k % 2) == 1 ? integral : -integral);
    sum += signedIntegral;
    absoluteSum += integral;
  }
  value = 1.0 - sum;
  return true;
}


/* Recursive conditional integration, following the recursive Dirichlet
   CDF algorithm of:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   It is slower than the other methods but remains positive and is used
   for very small probabilities or when inclusion-exclusion suffers from
   cancellation. */
Bool computeRecursiveCDF(Point x,
                         Point theta,
                         Scalar beta,
                         const UnsignedInteger order,
                         Scalar & value)
{
  Point activeX;
  Point activeTheta;
  for (UnsignedInteger i = 0; i < x.getSize(); ++i)
  {
    if (x[i] <= 0.0)
    {
      value = 0.0;
      return true;
    }
    if (x[i] < 1.0)
    {
      activeX.add(x[i]);
      activeTheta.add(theta[i]);
    }
    else beta += theta[i];
  }
  const UnsignedInteger n = activeX.getSize();
  if (n == 0)
  {
    value = 1.0;
    return true;
  }
  if (n == 1)
  {
    value = DistFunc::pBeta(activeTheta[0], beta, activeX[0]);
    /* A positive beta CDF at a positive point is positive; a zero or NaN
       value means its evaluation underflowed or failed. */
    return value > 0.0;
  }

  UnsignedInteger pivot = 0;
  for (UnsignedInteger i = 1; i < n; ++i)
    if (activeTheta[i] > activeTheta[pivot]) pivot = i;
  const Scalar x0 = activeX[pivot];
  const Scalar theta0 = activeTheta[pivot];
  Scalar sumTheta = beta;
  for (const Scalar activeShape : activeTheta) sumTheta += activeShape;
  const Scalar s = sumTheta - theta0;
  const Scalar logPre = -SpecFunc::LogBeta(theta0, s)
                        + std::log(x0 / theta0) + (theta0 - 1.0) * std::log(x0);
  const Scalar inverseTheta0 = 1.0 / theta0;

  Point otherX;
  Point otherTheta;
  for (UnsignedInteger i = 0; i < n; ++i)
    if (i != pivot)
    {
      otherX.add(activeX[i]);
      otherTheta.add(activeTheta[i]);
    }

  Point cuts;
  cuts.add(0.0);
  cuts.add(1.0);
  for (const Scalar xx : otherX)
  {
    const Scalar tCut = 1.0 - xx;
    if ((tCut > 0.0) && (tCut < x0))
    {
      const Scalar uCut = std::pow(tCut / x0, theta0);
      if ((uCut > 0.0) && (uCut < 1.0)) cuts.add(uCut);
    }
  }
  std::sort(cuts.begin(), cuts.end());
  cuts.erase(std::unique(cuts.begin(), cuts.end()), cuts.end());

  Point legendreWeights;
  const Point legendreNodes(LegendreFactory().getNodesAndWeights(order, legendreWeights));
  /* The nested conditional integrals use a slightly lower order than the
     outer one to keep the total cost polynomial in the order. */
  const UnsignedInteger subOrder = (order > 16 ? order - 8 : 12);
  Scalar total = 0.0;
  for (UnsignedInteger segment = 0; segment + 1 < cuts.getSize(); ++segment)
  {
    const Scalar lower = cuts[segment];
    const Scalar upper = cuts[segment + 1];
    if (!(upper > lower)) continue;
    const Scalar halfWidth = 0.5 * (upper - lower);
    for (UnsignedInteger q = 0; q < order; ++q)
    {
      const Scalar u = lower + halfWidth * (legendreNodes[q] + 1.0);
      const Scalar t = x0 * std::pow(u, inverseTheta0);
      const Scalar oneMinusT = 1.0 - t;
      if (!(oneMinusT > 0.0)) continue;
      Point z(otherX.getSize());
      for (UnsignedInteger i = 0; i < otherX.getSize(); ++i)
        z[i] = std::min(otherX[i] / oneMinusT, 1.0);
      Scalar inner = 0.0;
      if (!computeRecursiveCDF(z, otherTheta, beta, subOrder, inner)) return false;
      total += (upper - lower) * legendreWeights[q] * std::pow(oneMinusT, s - 1.0) * inner;
    }
  }
  if (!(total > 0.0) || !std::isfinite(total)) return false;
  const Scalar logValue = logPre + std::log(total);
  if (!(logValue == logValue)) return false;
  const Scalar result = expProbability(logValue);
  /* A positive integral whose probability underflows to zero is not a
     resolved zero mass: the caller must try its fallback instead of clamping
     the zero into a positive Frechet lower bound. */
  if (!(result > 0.0)) return false;
  value = result;
  return true;
}

} /* anonymous namespace */

namespace
{

/* Main deterministic CDF dispatcher.  The recursive integration, the
   upper-corner inclusion-exclusion and the Frechet bounds follow:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   The Exton-Lauricella series is defined in:
     G. Lauricella, "Sulle funzioni ipergeometriche a piu variabili",
     Rendiconti del Circolo Matematico di Palermo, 7, 111-158, 1893,
     DOI: 10.1007/BF03012437;
     H. Exton, "Multiple Hypergeometric Functions and Applications",
     Ellis Horwood, Chichester, 1976.
   The dispatcher also tries the integer-beta finite series, the
   Exton-Lauricella representation and the box quadrature when they
   apply.
   Returns true and stores the CDF value when at least one numerical route
   produced an accepted value.  Returns false and stores the Frechet midpoint
   when every route failed; the warning is emitted only when warnMidpoint is
   set, so that a probability caller can fall back without reporting a CDF
   warning. */
Bool computeDirichletCDF(const Point & point,
                         const Point & theta,
                         Scalar beta,
                         const UnsignedInteger maximumOrder,
                         const Bool warnMidpoint,
                         Scalar & result)
{
  Point x;
  Point activeTheta;
  for (UnsignedInteger i = 0; i < point.getSize(); ++i)
  {
    if (point[i] <= 0.0)
    {
      result = 0.0;
      return true;
    }
    if (point[i] < 1.0)
    {
      x.add(point[i]);
      activeTheta.add(theta[i]);
    }
    else beta += theta[i];
  }
  const UnsignedInteger n = x.getSize();
  if (n == 0)
  {
    result = 1.0;
    return true;
  }
  if (n == 1)
  {
    result = DistFunc::pBeta(activeTheta[0], beta, x[0]);
    return true;
  }

  const Scalar totalTheta = beta + std::accumulate(activeTheta.begin(), activeTheta.end(), 0.0);
  Point marginalCDF(n);
  for (UnsignedInteger i = 0; i < n; ++i)
    marginalCDF[i] = DistFunc::pBeta(activeTheta[i], totalTheta - activeTheta[i], x[i]);
  Scalar upper = marginalCDF[0];
  Scalar sumSurvival = 0.0;
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    upper = std::min(upper, marginalCDF[i]);
    sumSurvival += 1.0 - marginalCDF[i];
  }
  Scalar lower = std::max(0.0, 1.0 - sumSurvival);
  if (lower > upper)
  {
    const Scalar middle = 0.5 * (lower + upper);
    lower = middle;
    upper = middle;
  }
  if (upper <= 0.0)
  {
    result = 0.0;
    return true;
  }
  /* upper is a minimum of marginal CDFs, so its roundoff is a few ulps:
     a complement below 1e-15 is indistinguishable from zero here. */
  if (1.0 - upper <= 1.0e-15)
  {
    result = 1.0;
    return true;
  }

  const Scalar sumX = std::accumulate(x.begin(), x.end(), 0.0);
  const auto finish = [&](const Scalar candidate)
  {
    if (!(candidate == candidate)) return clipProbability(0.5 * (lower + upper));
    return clipProbability(std::max(lower, std::min(upper, candidate)));
  };
  const auto accept = [&](const Scalar candidate)
  {
    result = finish(candidate);
    return true;
  };

  const UnsignedInteger maximumBoxDimension = ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumBoxDimension");
  const UnsignedInteger maximumQuadratureDimension = ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumQuadratureDimension");
  const UnsignedInteger maximumIntegerBeta = ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumIntegerBeta");
  const Scalar extonMaximumCancellation = ResourceMap::GetAsScalar("Dirichlet-CDFExtonMaximumCancellation");
  const Scalar upperMaximumCancellation = ResourceMap::GetAsScalar("Dirichlet-CDFUpperMaximumCancellation");
  const Scalar normalMinimumProbability = ResourceMap::GetAsScalar("Dirichlet-CDFNormalMinimumProbability");
  /* A candidate outside the rigorous Frechet interval is a failed estimate, not
     a value to clip: clipping a saturated quadrature value of 1.0 to the upper
     bound returned the marginal CDF in dimension two, wrong by the survival
     probability of the other coordinate and indistinguishable from a computed
     value.  Such a candidate is rejected and the next route is tried; the
     clipping in finish() then only removes the roundoff of an accepted value. */
  const auto insideFrechetBounds = [&](const Scalar candidate)
  {
    return (candidate >= lower - boundTolerance)
           && (candidate <= upper * (1.0 + boundTolerance));
  };
  Scalar minShape = beta;
  for (const Scalar value : activeTheta) minShape = std::min(minShape, value);
  const Bool normalEligible = (n <= maximumQuadratureDimension)
                              && (totalTheta >= ResourceMap::GetAsScalar("Dirichlet-CDFNormalMinimumTotal"))
                              && (minShape >= ResourceMap::GetAsScalar("Dirichlet-CDFNormalMinimumShape"));

  if (sumX < 1.0)
  {
    const Scalar roundedBeta = std::round(beta);
    if (isIntegerShapeParameter(beta, roundedBeta)
        && (roundedBeta >= 2.0) && (roundedBeta <= maximumIntegerBeta))
    {
      Scalar value = 0.0;
      if (computeIntegerBetaCDF(x, activeTheta, beta, value)) return accept(value);
    }

    if (beta == 1.0)
    {
      Scalar value = 0.0;
      Scalar cancellation = 1.0;
      if (computeExtonCDF(x, activeTheta, beta, value, cancellation)) return accept(value);
    }

    /* Near the upper boundary the complement is small: inclusion-exclusion
       gives a much better relative accuracy than the box integral.  Below a
       complement of 1e-3 the cancellation error of the inclusion-exclusion
       stays acceptable, above it the box integral is preferred. */
    if ((n <= maximumQuadratureDimension) && (1.0 - upper < 1.0e-3))
    {
      Scalar value = 0.0;
      Scalar absoluteSum = 0.0;
      /* A candidate above the marginal upper bound by more than
         boundTolerance is rejected. */
      if (computeUpperCDF(x, activeTheta, beta, maximumOrder, value, absoluteSum)
          && (value > 0.0) && (value <= upper * (1.0 + boundTolerance))) return accept(value);
    }

    Scalar boxCandidate = 0.0;
    Bool hasBoxCandidate = false;
    Bool hasGradedCandidate = false;
    UnsignedInteger boxOrder = maximumOrder;
    if (n == 4) boxOrder = std::min(maximumOrder, 28UL);
    else if (n == 5) boxOrder = std::min(maximumOrder, 16UL);
    else if (n == 6) boxOrder = std::min(maximumOrder, 12UL);
    else if (n >= 7) boxOrder = std::min(maximumOrder, 10UL);
    UnsignedInteger gradedOrder = 0;
    Bool gradedOverBudget = false;
    Bool gradedConverged = false;
    if (n <= maximumBoxDimension)
    {
      Scalar value = 0.0;
      /* When the density has an interior mode, the layer-adapted composite
         rule resolves the layer with orders that do not grow with the shape
         parameters, where the uniform Gauss-Jacobi rule needs more nodes than
         the tensor budget allows.  It is only an improvement in that regime:
         for monotone or singular integrands the Gauss-Jacobi weight is exact
         and the layer-adapted rule is not even attempted. */
      if (boxLayerOrder(x, activeTheta, beta) > 0)
      {
        const Point origin(n, 0.0);
        if (computeBoxProbabilityAdaptive(origin, x, activeTheta, beta, std::min(maximumOrder, maximumTensorOrder(n)), value, gradedOrder, gradedOverBudget, gradedConverged)
            && gradedConverged && insideFrechetBounds(value)) return accept(value);
        if ((value > 0.0) && std::isfinite(value) && insideFrechetBounds(value))
        {
          boxCandidate = value;
          hasBoxCandidate = true;
          hasGradedCandidate = true;
        }
      }
      Scalar jacobiValue = 0.0;
      if (computeBoxCDFAdaptive(x, activeTheta, beta, boxOrder, jacobiValue)
          && insideFrechetBounds(jacobiValue)) return accept(jacobiValue);
      if (!hasBoxCandidate && (jacobiValue > 0.0) && std::isfinite(jacobiValue)
          && insideFrechetBounds(jacobiValue))
      {
        boxCandidate = jacobiValue;
        hasBoxCandidate = true;
      }
    }

    {
      Scalar value = 0.0;
      Scalar cancellation = 0.0;
      /* The Exton series is only accurate to about 1e-8 here, hence the
         looser relative acceptance tolerance. */
      if (computeExtonCDF(x, activeTheta, beta, value, cancellation)
          && (cancellation < extonMaximumCancellation)
          && (value > 0.0) && (value <= upper * (1.0 + 1.0e-8))) return accept(value);
    }

    if (n <= maximumQuadratureDimension)
    {
      Scalar value = 0.0;
      Scalar absoluteSum = 0.0;
      if (computeUpperCDF(x, activeTheta, beta, maximumOrder, value, absoluteSum)
          && (value > 0.0) && (value <= upper * (1.0 + boundTolerance))
          && (absoluteSum < upperMaximumCancellation * value)) return accept(value);
    }

    /* The normal approximation and the recursive conditional integration are
       last resorts, used only when no quadrature candidate exists: once the
       layer-adapted rule has produced a candidate, its finest evaluation is a
       converged discretisation of the exact integral and both of them are far
       less accurate (measured at 1e-2 against 1e-9 on the large-shape cases).
       A layer-adapted ladder that was rejected by the Frechet bounds leaves no
       candidate and does not disable them. */
    if (normalEligible && !hasGradedCandidate)
    {
      const Scalar value = computeNormalApproximationCDF(x, activeTheta, beta);
      if ((value > normalMinimumProbability) && std::isfinite(value)) return accept(value);
    }

    if ((n <= 5) && !hasGradedCandidate)
    {
      /* The recursive conditional integration is the last resort.  Its cost
         grows quickly with the order, so cap the order at 48 in dimension 3
         and below and at 32 in dimensions 4 and 5, unless the user maximum
         order is smaller. */
      const UnsignedInteger fallbackOrder = std::min(maximumOrder, (n <= 3 ? 48UL : 32UL));
      Scalar value = 0.0;
      if (computeRecursiveCDF(x, activeTheta, beta, fallbackOrder, value) && (value > 0.0))
        return accept(value);
    }
    if (hasBoxCandidate)
    {
      /* When the layer-adapted rule ran, its finest evaluation is the best
         available estimate, and the uniform diagnostic does not apply to it:
         it resolves the layer with a fraction of the nodes a uniform rule
         needs.  The callers are told that the agreement was not reached. */
      if (hasGradedCandidate)
      {
        String limit;
        if (gradedOverBudget) limit = OSS() << "the next order exceeds the tensor node budget Dirichlet-CDFMaximumTensorNodes=" << ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes");
        else limit = "the largest order the rule allows";
        LOGWARN(OSS() << "Dirichlet::computeCDF: the layer-adapted quadrature stopped at " << gradedOrder
                << " nodes per coordinate, " << limit
                << ", without reaching the requested agreement for the shape parameters "
                << activeTheta << ", the returned CDF is not certified");
        return accept(boxCandidate);
      }
      /* The adaptive box stopped at the user order without certifying
         convergence: one evaluation at the fallback order recovers the
         accuracy measured on large shapes, within the tensor-node budget. */
      const UnsignedInteger escalatedOrder = boxFallbackOrder(n, boxOrder);
      Scalar escalated = 0.0;
      const Bool escalationSucceeded = (escalatedOrder > boxOrder)
                                       && computeBoxCDF(x, activeTheta, beta, escalatedOrder, escalated)
                                       && (escalated > 0.0) && std::isfinite(escalated)
                                       && insideFrechetBounds(escalated);
      /* The layer diagnostic tells whether the order actually used resolves
         the integrand; when it does not, the value is returned anyway because
         it improves on the Frechet midpoint, but the caller is told. */
      const UnsignedInteger layerOrder = boxLayerOrder(x, activeTheta, beta);
      const UnsignedInteger usedOrder = escalationSucceeded ? escalatedOrder : boxOrder;
      if (layerOrder > usedOrder)
        LOGWARN(OSS() << "Dirichlet::computeCDF: the box quadrature used " << usedOrder
                << " nodes per coordinate while about " << layerOrder
                << " are needed to resolve the layer of the density for the shape parameters "
                << activeTheta << ", the returned CDF is not certified");
      if (escalationSucceeded) return accept(escalated);
      return accept(boxCandidate);
    }
    if (warnMidpoint)
      LOGWARN(OSS() << "Dirichlet::computeCDF: only Frechet bounds are available in dimension " << n << ", returning their midpoint [" << lower << ", " << upper << "]");
    result = finish(0.5 * (lower + upper));
    return false;
  }

  /* Outside the simplex, inclusion-exclusion is the primary method.  When
     the event is so rare that the complement suffers from cancellation,
     switch to the positive recursive integration. */
  if (n <= maximumQuadratureDimension)
  {
    Scalar value = 0.0;
    Scalar absoluteSum = 0.0;
    if (computeUpperCDF(x, activeTheta, beta, maximumOrder, value, absoluteSum)
        && (value > 0.0) && (value <= upper * (1.0 + boundTolerance))
        && (absoluteSum < upperMaximumCancellation * value)) return accept(value);
  }

  if (normalEligible)
  {
    const Scalar value = computeNormalApproximationCDF(x, activeTheta, beta);
    if ((value > normalMinimumProbability) && std::isfinite(value)) return accept(value);
  }

  if (n <= 5)
  {
    /* Same last-resort recursive order as in the inside-simplex branch. */
    const UnsignedInteger fallbackOrder = std::min(maximumOrder, (n <= 3 ? 48UL : 32UL));
    Scalar value = 0.0;
    if (computeRecursiveCDF(x, activeTheta, beta, fallbackOrder, value) && (value > 0.0))
      return accept(value);
  }
  if (warnMidpoint)
    LOGWARN(OSS() << "Dirichlet::computeCDF: only Frechet bounds are available in dimension " << n << ", returning their midpoint [" << lower << ", " << upper << "]");
  result = finish(0.5 * (lower + upper));
  return false;
}


/* Probability content of a box by inclusion-exclusion over the corners of the
   CDF.  The Dirichlet probability algorithms are described in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005.
   A coordinate with a zero lower bound contributes a single corner, since
   P(X_i <= 0) = 0, so only the coordinates with a positive lower bound are
   enumerated: the cost is 2**k CDF evaluations for a box whose lower corner has
   k positive coordinates.  The alternating sum is accumulated with Neumaier's
   compensation, which does not remove the cancellation of the method but keeps
   the summation from adding to it, and the result is clipped to [0, 1].
   Returns false when a corner CDF has no numerical route or when the result
   cannot be resolved relative to the sum of the term magnitudes: the caller
   then falls back to positive density integration. */
Bool computeBoxProbabilityByCorners(const Interval & interval,
                                    const Point & theta,
                                    const Scalar beta,
                                    const UnsignedInteger maximumOrder,
                                    Scalar & probability)
{
  const UnsignedInteger n = interval.getDimension();
  const Point lower(interval.getLowerBound());
  const Point upper(interval.getUpperBound());
  Indices active;
  for (UnsignedInteger i = 0; i < n; ++i)
    if (lower[i] > 0.0) active.add(i);
  const UnsignedInteger activeCount = active.getSize();
  /* The enumeration is a bit mask: protect the shift when the dimension is
     large, the caller bounds it before calling this function. */
  const UnsignedInteger numberOfCorners = (static_cast<UnsignedInteger>(1) << activeCount);
  Scalar sum = 0.0;
  Scalar compensation = 0.0;
  Scalar absoluteSum = 0.0;
  Point corner(upper);
  for (UnsignedInteger mask = 0; mask < numberOfCorners; ++mask)
  {
    UnsignedInteger numberOfLowerBounds = 0;
    for (UnsignedInteger j = 0; j < activeCount; ++j)
    {
      const UnsignedInteger index = active[j];
      if (mask & (static_cast<UnsignedInteger>(1) << j))
      {
        corner[index] = lower[index];
        ++numberOfLowerBounds;
      }
      else corner[index] = upper[index];
    }
    Scalar cdf = 0.0;
    if (!computeDirichletCDF(corner, theta, beta, maximumOrder, false, cdf)) return false;
    const Scalar term = ((numberOfLowerBounds % 2) == 0 ? cdf : -cdf);
    absoluteSum += std::abs(term);
    const Scalar next = sum + term;
    compensation += (std::abs(sum) >= std::abs(term) ? (sum - next) + term : (term - next) + sum);
    sum = next;
  }
  const Scalar value = sum + compensation;
  /* A result at the roundoff level of the summed terms has lost the box
     probability to cancellation; reject it rather than returning roundoff.
     An identically zero sum of zero terms is resolved, not cancelled. */
  if (!std::isfinite(value)) return false;
  if ((absoluteSum > 0.0) && !(std::abs(value) > boundTolerance * absoluteSum)) return false;
  probability = clipProbability(value);
  return true;
}

} /* anonymous namespace */

/* Probability content of an interval for the Dirichlet distribution, using
   the positive box rules or the corner inclusion-exclusion described in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005. */
Bool DirichletProbability(const Interval & interval,
                          const Point & theta,
                          const Scalar beta,
                          const UnsignedInteger maximumOrder,
                          Scalar & probability)
{
  /* A quadrature rule needs at least three nodes, as in the Dirichlet
     class wrapper; a smaller order would divide by zero in the
     tensor-product node count. */
  const UnsignedInteger quadratureOrder = std::max(3UL, maximumOrder);
  const UnsignedInteger n = interval.getDimension();
  const Point lower(interval.getLowerBound());
  const Point upper(interval.getUpperBound());

  /* A box of zero content carries no probability, and the quadrature must not
     be handed a zero-length panel.  So does a box whose lower corner already
     lies beyond the simplex: the density vanishes there, and asking the
     alternating sum over the corners to cancel a full probability out of
     itself would only leave its roundoff. */
  for (UnsignedInteger i = 0; i < n; ++i)
    if (!(lower[i] < upper[i]))
    {
      probability = 0.0;
      return true;
    }
  const Scalar lowerSum = std::accumulate(lower.begin(), lower.end(), 0.0);
  if (lowerSum >= 1.0)
  {
    probability = 0.0;
    return true;
  }

  /* A box anchored at the origin is exactly the CDF. */
  Bool anchored = true;
  for (UnsignedInteger i = 0; i < n; ++i)
    if (lower[i] > 0.0)
    {
      anchored = false;
      break;
    }
  if (anchored)
  {
    Scalar result = 0.0;
    if (!computeDirichletCDF(upper, theta, beta, quadratureOrder, false, result)) return false;
    probability = result;
    return true;
  }

  /* A box strictly inside the simplex carries no boundary singularity, so the
     positive tensor rule computes its content without the cancellation of the
     alternating sum.  The layer-adapted panels resolve a box that contains the
     mode with a bounded order; away from the mode the required order grows
     with the variation of the density on the box, and the ladder reports the
     orders it actually reached.  A lower bound at zero with a shape below one
     is an integrable endpoint singularity of the density that the ordinary
     Gauss-Legendre rule of this path does not resolve: leave the box to the
     corner CDF route, which is accurate there. */
  Bool zeroLowerSingularity = false;
  for (UnsignedInteger i = 0; i < n; ++i)
    if ((lower[i] <= 0.0) && (theta[i] < 1.0))
    {
      zeroLowerSingularity = true;
      break;
    }
  if (!zeroLowerSingularity && (std::accumulate(upper.begin(), upper.end(), 0.0) < 1.0))
  {
    Scalar value = 0.0;
    UnsignedInteger usedOrder = 0;
    Bool overBudget = false;
    Bool converged = false;
    const UnsignedInteger tensorMaximumOrder = maximumTensorOrder(n);
    const UnsignedInteger maximumDirectOrder = std::min(quadratureOrder, tensorMaximumOrder);
    const Bool budgetCappedDirectOrder = (maximumDirectOrder < quadratureOrder);
    /* A value above one is an over-estimate by definition: the raw exponentials
       of the ladder are not saturated, so the bound is still available here. */
    if (computeBoxProbabilityAdaptive(lower, upper, theta, beta, maximumDirectOrder, value, usedOrder, overBudget, converged)
        && (value > 0.0) && std::isfinite(value) && (value <= 1.0 + boundTolerance))
    {
      /* The finest rung is the best estimate available even when the ladder
         stopped before reaching the requested agreement: on a narrow box the
         alternating sum over the corners is far less accurate, its terms
         cancelling by the inverse of the probability.  The caller is told
         which value it received. */
      if (!converged)
      {
        String limit;
        if (overBudget || budgetCappedDirectOrder) limit = OSS() << "the next order exceeds the tensor node budget Dirichlet-CDFMaximumTensorNodes=" << ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes");
        else limit = "the largest order Dirichlet-DefaultIntegrationSize allows";
        LOGWARN(OSS() << "Dirichlet::computeProbability: the box quadrature stopped at " << usedOrder
                << " nodes per coordinate, " << limit
                << ", without reaching the agreement Dirichlet-CDFBoxTolerance="
                << ResourceMap::GetAsScalar("Dirichlet-CDFBoxTolerance")
                << " for the shape parameters " << theta
                << ", the returned probability is not certified");
      }
      probability = clipProbability(value);
      return true;
    }
  }

  /* When the upper bounds do not clip the part of the simplex above the lower
     corner, the box event is the upper corner {X_i >= lower_i}.  For integer
     theta the shifted integrand is polynomial, so the positive Gauss-Jacobi
     quadrature is exact and avoids the cancellation of the alternating sum
     over the CDF corners. */
  Bool upperInactive = true;
  for (UnsignedInteger i = 0; i < n; ++i)
    if (upper[i] < 1.0 - (lowerSum - lower[i]))
    {
      upperInactive = false;
      break;
    }
  if (upperInactive && (n <= ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumQuadratureDimension")))
  {
    Bool integerShapes = true;
    for (const Scalar shape : theta)
    {
      const Scalar roundedShape = std::round(shape);
      if ((roundedShape < 1.0) || !isIntegerShapeParameter(shape, roundedShape))
      {
        integerShapes = false;
        break;
      }
    }
    if (integerShapes)
    {
      Bool singular = (beta < 1.0);
      for (const Scalar shape : theta) singular = singular || (shape < 1.0);
      Indices subset(n);
      for (UnsignedInteger i = 0; i < n; ++i) subset[i] = i;
      Scalar value = 0.0;
      UnsignedInteger remainingNodes = ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumTensorNodes");
      if (computeUpperCornerAdaptive(lower, theta, beta, subset, quadratureOrder, singular, remainingNodes, value)
          && (value > 0.0) && std::isfinite(value) && (value <= 1.0 + boundTolerance))
      {
        probability = clipProbability(value);
        return true;
      }
    }
  }

  /* Otherwise the alternating sum over the CDF corners, whose number is bounded
     by the same dimension limit as the one the CDF itself applies to its
     inclusion-exclusion.  Above the limit the caller falls back to the generic
     multidimensional integration. */
  if (n > ResourceMap::GetAsUnsignedInteger("Dirichlet-CDFMaximumQuadratureDimension")) return false;
  if (n >= static_cast<UnsignedInteger>(std::numeric_limits<UnsignedInteger>::digits)) return false;
  if (!computeBoxProbabilityByCorners(interval, theta, beta, quadratureOrder, probability)) return false;
  return true;
}


/* CDF of the Dirichlet distribution at a point, through the dispatcher above.
   The numerical Dirichlet CDF algorithms are described in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005. */
Scalar DirichletCDF(const Point & point,
                    const Point & theta,
                    const Scalar beta,
                    const UnsignedInteger maximumOrder)
{
  /* A quadrature rule needs at least three nodes, as in the Dirichlet
     class wrapper; a smaller order would divide by zero in the
     tensor-product node count. */
  const UnsignedInteger quadratureOrder = std::max(3UL, maximumOrder);
  Scalar result = 0.0;
  computeDirichletCDF(point, theta, beta, quadratureOrder, true, result);
  return result;
}

END_NAMESPACE_OPENTURNS
