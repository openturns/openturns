//                                               -*- C++ -*-
/**
 *  @brief The Wrapped Normal distribution on Torus T^n and Circle S^1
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
#include "openturns/WrappedNormal.hxx"
#include "openturns/Sample.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/CovarianceMatrix.hxx"
#include "openturns/TriangularMatrix.hxx"
#include "openturns/FastLegendre.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(WrappedNormal)

static const Factory<WrappedNormal> Factory_WrappedNormal;

namespace
{

// Enumerate the integer vectors m with (m - center)^T A (m - center) <= radiusSquare
// by Cholesky recursion (Fincke-Pohst), where lower holds the lower Cholesky
// factor of the SPD matrix A. At most budget points are collected, and the
// recursion visits at most budget * (dimension + 1) nodes: a needle-shaped
// ellipsoid can hold many partial lattice vectors but few complete points,
// so the point budget alone does not bound the traversal.
void EnumerateEllipsoidLevel(const SquareMatrix & lower,
                             const Point & center,
                             const Scalar radiusSquare,
                             const UnsignedInteger budget,
                             Point & current,
                             const UnsignedInteger level,
                             const Scalar doneSquare,
                             UnsignedInteger & nodeVisits,
                             Sample & pointsOut,
                             Bool & truncated)
{
  const UnsignedInteger d = center.getDimension();
  if (truncated) return;
  ++nodeVisits;
  if (1.0 * nodeVisits > 1.0 * budget * (d + 1))
  {
    truncated = true;
    return;
  }
  Scalar shift = 0.0;
  for (UnsignedInteger k = level + 1; k < d; ++k)
    shift += lower(k, level) * (current[k] - center[k]);
  const Scalar remaining = radiusSquare - doneSquare;
  if (remaining < 0.0) return;
  const Scalar root = std::sqrt(remaining);
  const Scalar yLow = (-root - shift) / lower(level, level);
  const Scalar yHigh = (root - shift) / lower(level, level);
  const Signed64BitsInteger mLow = static_cast<Signed64BitsInteger>(std::ceil(center[level] + yLow));
  const Signed64BitsInteger mHigh = static_cast<Signed64BitsInteger>(std::floor(center[level] + yHigh));
  for (Signed64BitsInteger m = mLow; m <= mHigh && !truncated; ++m)
  {
    current[level] = (1.0 * m);
    const Scalar residual = lower(level, level) * (current[level] - center[level]) + shift;
    if (level == 0)
    {
      pointsOut.add(current);
      if (pointsOut.getSize() > budget)
      {
        truncated = true;
        return;
      }
    }
    else
    {
      EnumerateEllipsoidLevel(lower, center, radiusSquare, budget, current, level - 1, doneSquare + residual * residual, nodeVisits, pointsOut, truncated);
      if (truncated) return;
    }
  }
}

// Log-volume of the ellipsoid {m : (m - center)^T A (m - center) <= radiusSquare}
Scalar LogEllipsoidVolume(const UnsignedInteger d,
                          const Scalar logDetA,
                          const Scalar radiusSquare)
{
  return 0.5 * (1.0 * d) * std::log(M_PI) - SpecFunc::LogGamma(0.5 * (1.0 * d) + 1.0)
         + 0.5 * (1.0 * d) * std::log(radiusSquare) - 0.5 * logDetA;
}

// Log-density of the one-dimensional wrapped normal with mean mu, variance
// sigma^2 and period p. The direct lattice sum needs O(sigma / p) terms and
// the dual Fourier series O(p / sigma) terms, so the shortest representation
// is used. This gives an accurate and cheap evaluation when a diagonal
// covariance factorizes into independent wrapped normals.
Scalar LogWrappedNormalPDF1D(const Scalar x,
                             const Scalar mu,
                             const Scalar variance,
                             const Scalar period)
{
  // The density is period-periodic in x: reduce the argument before summing
  // so that a huge x cannot overflow the Fourier phase. A non-finite phase
  // gives a NaN sum, which used to start a direct lattice loop of size
  // O(sigma / period) instead of returning the density.
  if (!std::isfinite(x))
    return -SpecFunc::Infinity;
  Scalar delta = std::remainder(x, period) - std::remainder(mu, period);
  if (delta > 0.5 * period)
    delta -= period;
  else if (delta < -0.5 * period)
    delta += period;
  const Scalar sigma = std::sqrt(variance);
  const Scalar cut = -2.0 * std::log(SpecFunc::Precision);
  const Scalar latticeHalfWidth = std::ceil(std::sqrt(cut) * sigma / period);
  const Scalar fourierModeNumber = std::ceil(std::sqrt(cut) * period / (SpecFunc::TWOPI * sigma));
  if (fourierModeNumber < latticeHalfWidth)
  {
    const Scalar omega = SpecFunc::TWOPI / period;
    const UnsignedInteger modeNumber = static_cast<UnsignedInteger>(fourierModeNumber);
    Scalar sum = 1.0;
    for (UnsignedInteger m = 1; m <= modeNumber; ++m)
    {
      const Scalar mode = 1.0 * m;
      sum += 2.0 * std::exp(-0.5 * mode * mode * omega * omega * variance) * std::cos(mode * omega * delta);
    }
    if (sum > 0.0) return std::log(sum) - std::log(period);
  }
  // Choose K such that the tail of the normal is below SpecFunc::Precision
  const UnsignedInteger kMax = std::max(UnsignedInteger(1),
                                        static_cast<UnsignedInteger>(latticeHalfWidth));
  const Scalar logNormalization = std::log(sigma) + 0.5 * std::log(SpecFunc::TWOPI);
  Scalar logSum = -SpecFunc::Infinity;
  for (SignedInteger k = -static_cast<SignedInteger>(kMax); k <= static_cast<SignedInteger>(kMax); ++k)
  {
    const Scalar z = (delta + (1.0 * k) * period) / sigma;
    logSum = SpecFunc::LogSumExp(logSum, -0.5 * z * z - logNormalization);
  }
  return logSum;
}

} // anonymous namespace

namespace
{

// Default values of the quadrature budget keys, as registered in
// openturns.conf: they are needed to tell an explicit override of the
// deprecated key from its default value. The quadrature stops on the first
// pair of successive orders which agree, so it evaluates the orders n, 2n, ...
// up to twice the order it reports: a budget of 2^20 nodes covers dimension 3,
// whose moments converge at the order 64 (64^3 = 262144 <= 2^20), and refuses
// dimension 4, which needs the order 64 as well (64^4 = 16777216) and would take
// minutes of lattice sums
constexpr UnsignedInteger DefaultQuadratureMaximumPoints = 1048576;
constexpr UnsignedInteger DefaultGaussHermiteMaximumPoints = 4096;

/* Number of quadrature nodes allowed on the fundamental domain.
   WrappedNormal-QuadratureMaximumPoints replaces the former
   WrappedNormal-GaussHermiteMaximumPoints, whose name referred to the
   quadrature which computed the moments. The former key is kept as a
   deprecated alias: when it has been set to a value different from its default
   and the new key has been left to its own default, the deprecated key wins, so
   that an existing override keeps its effect. The new key wins when both are
   set. */
UnsignedInteger GetQuadratureMaximumPoints()
{
  UnsignedInteger maximumPoints = ResourceMap::GetAsUnsignedInteger("WrappedNormal-QuadratureMaximumPoints");
  if (maximumPoints == DefaultQuadratureMaximumPoints)
  {
    const UnsignedInteger deprecatedMaximumPoints = ResourceMap::GetAsUnsignedInteger("WrappedNormal-GaussHermiteMaximumPoints");
    if (deprecatedMaximumPoints != DefaultGaussHermiteMaximumPoints)
      maximumPoints = deprecatedMaximumPoints;
  }
  return maximumPoints;
}

/* Compensated (Neumaier) summation of the weighted contributions. A rule of
   order n in dimension d sums n^d positive terms in double precision: the
   accumulation error of the naive sum grows as the square root of the number
   of terms, which is the floor that prevented the moments from converging in
   three dimensions, where two successive orders disagreed by about 3e-13
   whatever their resolution instead of reaching the precision of the density
   itself. The compensation is what makes the convergence criterion meaningful
   independently of the size of the grid. */
class CompensatedSum
{
public:
  void add(const Scalar term)
  {
    const Scalar updated = sum_ + term;
    if (std::abs(sum_) >= std::abs(term)) compensation_ += (sum_ - updated) + term;
    else compensation_ += (term - updated) + sum_;
    sum_ = updated;
  }

  Scalar value() const
  {
    return sum_ + compensation_;
  }

private:
  Scalar sum_ = 0.0;
  Scalar compensation_ = 0.0;
};

/* First order of the tensor rule. The order is doubled until the moments stop
   changing, so the comparison of two successive orders is what establishes
   convergence: the first order is the largest power of two not above the
   default which leaves its double within the budget. Without this, a dimension
   whose doubled order exceeds the budget would throw at the first iteration,
   before any comparison, as dimension 4 would at the default budget since
   64^4 = 16777216 > 1048576. */
UnsignedInteger GetInitialQuadratureOrder(const UnsignedInteger dimension,
    const Scalar budget)
{
  UnsignedInteger order = 8;
  while ((order > 2) && (std::pow(2.0 * order, 1.0 * dimension) > budget))
    order /= 2;
  return order;
}

/* Nodes and weights of the Gauss-Legendre rule which integrates the density in
   one coordinate. A weakly wrapped coordinate is integrated over the whole
   period. A strongly wrapped one has its density concentrated in a peak of
   width sqrt(-2 log(Precision)) times the standard deviation, outside of which
   every term of the lattice sum is below the precision, so that the mass lies
   in this peak: refining the whole period would only add nodes where the
   density is negligible, and the rule would not see the peak at all when the
   period is many orders of magnitude larger than its width.

   The moments are integrated against the coordinate of the fundamental domain.
   A peak window which crosses one of its bounds is therefore cut at the bound
   and each piece is integrated with its own nodes, the piece beyond the bound
   being taken one period below. The window is not moved as a whole: only the
   density is period-periodic, not the abscissa, so translating the window would
   drop the part of the peak beyond the bound and bias the mean of this part by
   a full period. The rule then holds twice as many nodes as requested, which
   the callers include in their budget. */
void BuildCoordinateRule(const Scalar mu,
                         const Scalar variance,
                         const Scalar period,
                         const UnsignedInteger order,
                         Point & nodes,
                         Point & weights)
{
  Point standardNodes(order);
  Point standardWeights(order);
  FastLegendre::ComputeNodesAndWeights(order, const_cast<Scalar *>(standardNodes.data()), const_cast<Scalar *>(standardWeights.data()));
  const Scalar halfCut = std::sqrt(-2.0 * std::log(SpecFunc::Precision));
  const Scalar halfWidth = halfCut * std::sqrt(variance);
  const Scalar halfPeriod = 0.5 * period;
  // The density is evaluated at the distance to the mean of the fundamental
  // domain, one period of shift leaving it unchanged
  const Scalar center = std::remainder(mu, period);
  nodes = Point(0);
  weights = Point(0);
  const auto appendRule = [&](const Scalar lowerBound, const Scalar upperBound)
  {
    const Scalar windowCenter = 0.5 * (lowerBound + upperBound);
    const Scalar halfLength = 0.5 * (upperBound - lowerBound);
    for (UnsignedInteger j = 0; j < order; ++j)
    {
      nodes.add(windowCenter + halfLength * standardNodes[j]);
      weights.add(halfLength * standardWeights[j]);
    }
  };
  // A peak at least as wide as the period is the whole period, a peak inside
  // the domain is its own window, and a peak which crosses a bound is cut there
  const Scalar lower = center - halfWidth;
  const Scalar upper = center + halfWidth;
  if (!(2.0 * halfWidth < period))
    appendRule(-halfPeriod, halfPeriod);
  else if ((lower >= -halfPeriod) && (upper <= halfPeriod))
    appendRule(lower, upper);
  else if (upper > halfPeriod)
  {
    appendRule(lower, halfPeriod);
    appendRule(-halfPeriod, upper - period);
  }
  else
  {
    appendRule(lower + period, halfPeriod);
    appendRule(-halfPeriod, upper);
  }
}

} // anonymous namespace

WrappedNormal::WrappedNormal()
  : DistributionImplementation()
  , dimension_(2)
  , mu_(2)
  , sigma_(2)
  , period_(2.0 * M_PI)
  , maxLatticeTerms_(ResourceMap::GetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms"))
  , logNormalization_(0.0)
  , sigmaInv_(2)
  , sigmaDet_(1.0)
  , sigmaEigVec_(2)
  , sigmaEig_(2)
{
  mu_[0] = 0.0;
  mu_[1] = 0.0;
  sigma_(0, 0) = 1.0;
  sigma_(1, 1) = 1.0;
  sigma_(0, 1) = 0.0;
  setName("WrappedNormal");
  setDimension(2);
  computeNormalization();
  computeRange();
}

WrappedNormal::WrappedNormal(const Point & mu,
                             const CovarianceMatrix & sigma,
                             const Scalar period)
  : DistributionImplementation()
  , dimension_(mu.getDimension())
  , mu_(mu)
  , sigma_(sigma.getDimension())
  , period_(period)
  , maxLatticeTerms_(ResourceMap::GetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms"))
  , logNormalization_(0.0)
  , sigmaInv_(sigma.getDimension())
  , sigmaDet_(1.0)
  , sigmaEigVec_(sigma.getDimension())
  , sigmaEig_(sigma.getDimension())
{
  const UnsignedInteger d = dimension_;
  if (d < 1)
    throw InvalidArgumentException(HERE) << "in WrappedNormal: dimension must be >= 1, got d=" << d;
  if (sigma.getDimension() != d)
    throw InvalidArgumentException(HERE) << "in WrappedNormal: sigma must be of dimension " << d << ", got dimension=" << sigma.getDimension();
  if (period_ <= 0.0)
    throw InvalidArgumentException(HERE) << "in WrappedNormal: period must be > 0, got period=" << period_;

  // Check sigma is positive definite
  SymmetricMatrix sigma_sym(sigma);
  SquareMatrix sigmaEigVec(d);
  const Point sigmaEig = sigma_sym.computeEVInPlace(sigmaEigVec);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    if (sigmaEig[i] <= SpecFunc::ScalarEpsilon)
      throw InvalidArgumentException(HERE) << "in WrappedNormal: sigma must be positive definite";
  }

  sigma_ = sigma;
  // The wrapped mean belongs to the fundamental domain [-period/2, period/2]
  // where the distribution lives: wrap it here so that getMu and getMean are
  // consistent with the support of the distribution.
  mu_ = wrap(mu);
  setName("WrappedNormal");
  setDimension(d);
  computeNormalization();
  computeRange();
}

Bool WrappedNormal::operator ==(const WrappedNormal & other) const
{
  if (this == &other) return true;
  return (dimension_ == other.dimension_)
         && (mu_ == other.mu_)
         && (sigma_ == other.sigma_)
         && (period_ == other.period_);
}

Bool WrappedNormal::equals(const DistributionImplementation & other) const
{
  const WrappedNormal* p_other = dynamic_cast<const WrappedNormal*>(&other);
  return p_other && (*this == *p_other);
}

String WrappedNormal::__repr__() const
{
  OSS oss(true);
  oss << "class=" << WrappedNormal::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " mu=" << mu_
      << " sigma=" << sigma_
      << " period=" << period_;
  return oss;
}

String WrappedNormal::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(mu = " << mu_ << ", sigma = " << sigma_ << ", period = " << period_ << ")";
  return oss;
}

WrappedNormal * WrappedNormal::clone() const
{
  return new WrappedNormal(*this);
}

void WrappedNormal::computeRange()
{
  const Scalar halfPeriod = period_ / 2.0;
  Point lower(dimension_, -halfPeriod);
  Point upper(dimension_, halfPeriod);
  setRange(Interval(lower, upper));
}

Point WrappedNormal::wrap(const Point & x) const
{
  Point result(dimension_);
  const Scalar halfP = period_ / 2.0;
  for (UnsignedInteger i = 0; i < dimension_; ++i)
  {
    // Wrap to [-period/2, period/2). std::remainder is exact for huge
    // arguments, whereas adding halfP before the modulo would lose it.
    Scalar val = std::remainder(x[i], period_);
    if (val >= halfP) val -= period_;
    else if (val < -halfP) val += period_;
    result[i] = val;
  }
  return result;
}

void WrappedNormal::computeNormalization()
{
  const UnsignedInteger d = dimension_;

  // Normalization for wrapped normal:
  // The density is a sum over Z^d of Gaussians
  // p(x) = sum_{k in Z^d} (2*pi)^{-d/2} |sigma|^{-1/2}
  //        exp(-1/2 (x - mu + k*period)^T sigma^{-1} (x - mu + k*period))
  // The normalization is 1 because it's a probability density on the torus
  // (the sum integrates to 1 over the fundamental domain)

  // Compute log determinant and inverse of sigma
  SymmetricMatrix sigmaSym(sigma_);
  sigmaEigVec_ = SquareMatrix(d);
  sigmaEig_ = sigmaSym.computeEVInPlace(sigmaEigVec_);
  Scalar logDetSigma = 0.0;
  for (UnsignedInteger i = 0; i < d; ++i)
    logDetSigma += std::log(sigmaEig_[i]);
  sigmaDet_ = std::exp(logDetSigma);
  sigmaInv_ = sigma_.inverse();

  // Log normalization constant for the base Gaussian
  logNormalization_ = 0.5 * d * std::log(2.0 * M_PI) + 0.5 * logDetSigma;

  // The wrapped normal sums over lattice points
  // For practical computation, we truncate the sum
  // The normalization is handled by the fact that we sum over k
}

Point WrappedNormal::getRealization() const
{
  const UnsignedInteger d = dimension_;

  // Sample from N(mu, sigma) in R^d, then wrap to torus
  Point z(d);
  for (UnsignedInteger i = 0; i < d; ++i)
    z[i] = DistFunc::rNormal();

  // Apply sigma^{1/2} and add mu using cached eigendecomposition
  Point sample(d);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    sample[i] = mu_[i];
    for (UnsignedInteger j = 0; j < d; ++j)
      sample[i] += sigmaEigVec_(i, j) * std::sqrt(sigmaEig_[j]) * z[j];
  }

  // Wrap to torus
  return wrap(sample);
}

Scalar WrappedNormal::computePDF(const Point & point) const
{
  if (point.getDimension() != dimension_)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension_ << ", here dimension=" << point.getDimension();

  const Scalar logPDF = computeLogPDF(point);
  return std::exp(logPDF);
}

Scalar WrappedNormal::computeLogPDF(const Point & point) const
{
  if (point.getDimension() != dimension_)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension_ << ", here dimension=" << point.getDimension();

  const UnsignedInteger d = dimension_;
  for (UnsignedInteger i = 0; i < d; ++i)
    if (!std::isfinite(point[i]))
      return -SpecFunc::Infinity;
  // The density is period-periodic in each coordinate: work on the wrapped
  // point so that a huge argument cannot overflow the lattice sums.
  const Point wrappedPoint(wrap(point));

  // Sum over lattice points (truncated for numerical stability)
  // p(x) = sum_{k in Z^d} N(x + k*period; mu, sigma)
  // We sum over k in [-K, K]^d where K is chosen based on sigma

  // Compute sum of Gaussians over an ellipsoidal lattice set, or over the
  // dual Fourier ellipsoid when it holds fewer points. Both truncations keep
  // the terms above SpecFunc::Precision relative to the peak term, so the
  // uniform fallback below only triggers when neither side is affordable.
  const Scalar cut = -2.0 * std::log(SpecFunc::Precision);
  Scalar logCountDirect = 0.0;
  Scalar logCountFourier = 0.0;
  computeLatticeTermNumbers(logCountDirect, logCountFourier);
  const Scalar logBudget = std::log((1.0 * maxLatticeTerms_));
  if (std::min(logCountDirect, logCountFourier) > logBudget)
  {
    // Even the cheapest ellipsoidal sum requires too many terms: the density
    // is essentially uniform on the torus, so use the uniform limit 1/period^d
    // which is properly normalized.
    OSS oss;
    oss << "WrappedNormal: ellipsoidal lattice sums exceed WrappedNormal-MaxLatticeTerms (" << maxLatticeTerms_ << "), using the uniform limit";
    LOGWARN(oss.str());
    return -(1.0 * d) * std::log(period_);
  }

  Scalar logSum = -SpecFunc::Infinity;
  // Evaluate the cheapest branch first. If its enumeration is truncated
  // (the lattice count exceeds the continuous volume estimate, eg a needle
  // ellipsoid whose integer-point count dwarfs its volume), try the dual
  // branch before the uniform limit below, so anisotropic covariances keep
  // their concentrated directions instead of being flattened to uniform.
  Bool evaluated = false;
  for (UnsignedInteger attempt = 0; attempt < 2 && !evaluated; ++attempt)
  {
    const Bool tryDirect = (attempt == 0) ? (logCountDirect <= logCountFourier) : (logCountDirect > logCountFourier);
    if (tryDirect)
    {
      // Direct sum over the k-ellipsoid
      SymmetricMatrix shapeSym(d);
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j <= i; ++j)
          shapeSym(i, j) = period_ * period_ * sigmaInv_(i, j);
      CovarianceMatrix shapeCov(d);
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j <= i; ++j)
          shapeCov(i, j) = shapeSym(i, j);
      const TriangularMatrix chol(shapeCov.computeCholesky());
      SquareMatrix lower(d);
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j <= i; ++j)
          lower(i, j) = chol(i, j);
      Point center(d);
      for (UnsignedInteger i = 0; i < d; ++i)
        center[i] = (mu_[i] - wrappedPoint[i]) / period_;
      Sample latticePoints(0, d);
      Point current(d);
      UnsignedInteger nodeVisits = 0;
      Bool truncated = false;
      EnumerateEllipsoidLevel(lower, center, cut, maxLatticeTerms_, current, d - 1, 0.0, nodeVisits, latticePoints, truncated);
      if (truncated) continue;
      for (UnsignedInteger t = 0; t < latticePoints.getSize(); ++t)
      {
        const Point latticePoint(latticePoints[t]);
        Point diff(d);
        for (UnsignedInteger i = 0; i < d; ++i)
          diff[i] = wrappedPoint[i] - mu_[i] + latticePoint[i] * period_;

        // Quadratic form
        Scalar quad = 0.0;
        for (UnsignedInteger i = 0; i < d; ++i)
          for (UnsignedInteger j = 0; j < d; ++j)
            quad += diff[i] * sigmaInv_(i, j) * diff[j];

        const Scalar logTerm = -0.5 * quad - logNormalization_;
        logSum = SpecFunc::LogSumExp(logSum, logTerm);
      }
      evaluated = true;
    }
    else
    {
      // Dual Fourier series over the m-ellipsoid:
      // p(x) = (1/period^d) sum_m exp(-(2*pi*m/period)^T sigma (2*pi*m/period)/2) cos(2*pi*m.(x-mu)/period)
      SymmetricMatrix shapeSym(d);
      const Scalar omega = SpecFunc::TWOPI / period_;
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j <= i; ++j)
          shapeSym(i, j) = omega * omega * sigma_(i, j);
      CovarianceMatrix shapeCov(d);
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j <= i; ++j)
          shapeCov(i, j) = shapeSym(i, j);
      const TriangularMatrix chol(shapeCov.computeCholesky());
      SquareMatrix lower(d);
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j <= i; ++j)
          lower(i, j) = chol(i, j);
      const Point center(d);
      Sample latticePoints(0, d);
      Point current(d);
      UnsignedInteger nodeVisits = 0;
      Bool truncated = false;
      EnumerateEllipsoidLevel(lower, center, cut, maxLatticeTerms_, current, d - 1, 0.0, nodeVisits, latticePoints, truncated);
      if (truncated) continue;
      const Scalar omegaSquare = omega * omega;
      Scalar sum = 0.0;
      for (UnsignedInteger t = 0; t < latticePoints.getSize(); ++t)
      {
        const Point mode(latticePoints[t]);
        // Quadratic form m^T sigma m
        Scalar quad = 0.0;
        for (UnsignedInteger i = 0; i < d; ++i)
          for (UnsignedInteger j = 0; j < d; ++j)
            quad += mode[i] * sigma_(i, j) * mode[j];
        // Phase 2*pi*m.(x-mu)/period
        Scalar phase = 0.0;
        for (UnsignedInteger i = 0; i < d; ++i)
          phase += mode[i] * (wrappedPoint[i] - mu_[i]);
        sum += std::exp(-0.5 * omegaSquare * quad) * std::cos(omega * phase);
      }
      if (!(sum > 0.0))
      {
        // Truncation drove the alternating sum non-positive in the deep tails:
        // the direct sum is the right tool there
        LOGWARN("WrappedNormal: Fourier sum is non-positive, this point is out of scope");
        return -SpecFunc::Infinity;
      }
      logSum = std::log(sum) - (1.0 * d) * std::log(period_);
      evaluated = true;
    }
  }
  if (!evaluated)
  {
    // A diagonal covariance factorizes into independent one-dimensional
    // wrapped normals: evaluate each marginal exactly instead of replacing
    // the density by its uniform limit, which would erase the concentrated
    // directions of a needle-shaped covariance.
    Bool diagonal = true;
    for (UnsignedInteger i = 0; i < d; ++i)
      for (UnsignedInteger j = 0; j < i; ++j)
        if (sigma_(i, j) != 0.0) diagonal = false;
    if (diagonal)
    {
      Scalar logPDF = 0.0;
      for (UnsignedInteger i = 0; i < d; ++i)
        logPDF += LogWrappedNormalPDF1D(wrappedPoint[i], mu_[i], sigma_(i, i), period_);
      return logPDF;
    }
    throw NotYetImplementedException(HERE) << "WrappedNormal: direct and Fourier lattice enumerations exceed WrappedNormal-MaxLatticeTerms ("
                                           << maxLatticeTerms_
                                           << ") and the covariance is not diagonal, the density cannot be evaluated accurately";
  }

  return logSum;
}

/* Log of the number of terms of the two ellipsoidal lattice sums of the
   density, the direct one and its dual Fourier series, at the truncation level
   used by computeLogPDF. Both estimates depend on the parameters only, not on
   the evaluation point, so the budget they define is a property of the
   distribution. */
void WrappedNormal::computeLatticeTermNumbers(Scalar & logDirectCount,
    Scalar & logFourierCount) const
{
  const UnsignedInteger d = dimension_;
  const Scalar cut = -2.0 * std::log(SpecFunc::Precision);
  Scalar logDetSigma = 0.0;
  for (UnsignedInteger i = 0; i < d; ++i)
    logDetSigma += std::log(sigmaEig_[i]);
  // Direct ellipsoid: (x - mu + k p)^T Sigma^{-1} (x - mu + k p) <= cut,
  // i.e. (k - c)^T A (k - c) <= cut with A = p^2 Sigma^{-1}, c = (mu - x)/p
  const Scalar logDetDirect = 2.0 * (1.0 * d) * std::log(period_) - logDetSigma;
  logDirectCount = LogEllipsoidVolume(d, logDetDirect, cut);
  // Fourier ellipsoid: (2 pi m / p)^T Sigma (2 pi m / p) <= cut
  const Scalar logDetFourier = 2.0 * (1.0 * d) * std::log(SpecFunc::TWOPI / period_) + logDetSigma;
  logFourierCount = LogEllipsoidVolume(d, logDetFourier, cut);
}

/* The moments and the entropy are integrals of the density over the
   fundamental domain. When the lattice budget is too small for the density
   itself, computeLogPDF falls back on its uniform limit, which is a budget
   fallback and not the limit of the distribution: integrating it would cache
   the moments and the entropy of the uniform distribution whatever the
   parameters, and a caller who lowered the budget would silently get them. The
   evaluation is refused instead, naming the key which bounds the cost. */
void WrappedNormal::checkLatticeBudget(const String & quantity) const
{
  Scalar logDirectCount = 0.0;
  Scalar logFourierCount = 0.0;
  computeLatticeTermNumbers(logDirectCount, logFourierCount);
  if (std::min(logDirectCount, logFourierCount) > std::log((1.0 * maxLatticeTerms_)))
    throw NotYetImplementedException(HERE) << "Error: computing the " << quantity
                                           << " of the wrapped variable requires the integral of its density, which is only available under its uniform limit here: the ellipsoidal lattice sums require more than WrappedNormal-MaxLatticeTerms="
                                           << maxLatticeTerms_ << " terms. Raise this budget to integrate the density itself";
}


/* Mean and covariance of the wrapped variable on the fundamental domain.

   The density of the wrapped normal is the lattice sum evaluated by
   computeLogPDF. It is analytic and periodic on the torus. The moments on the
   fundamental domain are obtained by a tensor product Gauss-Legendre rule: the
   rule converges exponentially for an analytic integrand, whereas the previous
   tensor Gauss-Hermite rule sampled the moments through the fold
   wrap(mu + L u) of the normal antecedent and had to integrate a function that
   jumps across each face of the fundamental domain. At sigma = 10 and
   p = 2*pi the variance was 3.7512 instead of pi^2/3 = 3.28987 and its
   sequence over the number of points was not monotone, see #3502.

   Each coordinate is integrated over the whole period, or over the peak of its
   marginal density when this peak is narrower than the period, see
   BuildCoordinateRule. The number of nodes is doubled until the normalized
   moments and the total mass stop changing at the target precision. The node
   budget is WrappedNormal-QuadratureMaximumPoints; exceeding it raises
   NotYetImplementedException instead of returning an unconverged value. */
void WrappedNormal::computeQuadratureMoments() const
{
  const UnsignedInteger d = dimension_;
  const Scalar budget = 1.0 * GetQuadratureMaximumPoints();
  const Scalar tolerance = 100.0 * SpecFunc::Precision;
  // Loose sanity check that the grid resolves the density; convergence of the
  // moments and of the entropy is checked separately
  const Scalar massTolerance = 1.0e-8;
  // The density must be the true one at every node: its uniform limit is a
  // budget fallback whose moments are not those of the wrapped variable
  checkLatticeBudget("moments");
  const UnsignedInteger initialOrder = GetInitialQuadratureOrder(d, budget);
  UnsignedInteger nodeNumber = initialOrder;
  Point previousMean(0);
  SquareMatrix previousCovariance(0);
  Bool hasPrevious = false;
  while (true)
  {
    // A coordinate whose peak crosses a bound of the fundamental domain is
    // integrated on two pieces, hence the number of nodes of the tensor grid is
    // the product of the number of nodes of each coordinate and not nodeNumber^d
    Collection<Point> scaledNodes(d);
    Collection<Point> scaledWeights(d);
    Scalar total = 1.0;
    for (UnsignedInteger i = 0; i < d; ++i)
    {
      BuildCoordinateRule(mu_[i], sigma_(i, i), period_, nodeNumber, scaledNodes[i], scaledWeights[i]);
      total *= 1.0 * scaledNodes[i].getSize();
    }
    if (total > budget)
      throw NotYetImplementedException(HERE) << "Error: the moments of the wrapped variable are integrated on a grid of "
                                             << total << " nodes, i.e. " << nodeNumber
                                             << " nodes per coordinate in dimension " << d
                                             << ", which exceeds WrappedNormal-QuadratureMaximumPoints=" << budget
                                             << ": the dimension is too large for the moments on the fundamental domain to be computed with this budget";
    const UnsignedInteger gridSize = static_cast<UnsignedInteger>(total);
    Sample nodes(gridSize, d);
    Point logWeightedDensities(gridSize);
    Scalar maxLogWeightedDensity = -SpecFunc::Infinity;
    Indices counter(d, 0);
    for (UnsignedInteger t = 0; t < gridSize; ++t)
    {
      Point node(d);
      Scalar nodeLogWeight = 0.0;
      for (UnsignedInteger i = 0; i < d; ++i)
      {
        node[i] = scaledNodes[i][counter[i]];
        nodeLogWeight += std::log(scaledWeights[i][counter[i]]);
      }
      const Scalar logDensity = computeLogPDF(node);
      // Both the quadrature weight and the density are kept in the log domain:
      // the density of a strongly wrapped variable reaches values whose
      // exponential overflows although the weighted contribution to the
      // integral is finite, as for a period of 1e-105 where the density is about
      // exp(725), and the product of one weight per coordinate underflows to a
      // subnormal number, where its logarithm is no longer accurate
      const Scalar logWeightedDensity = std::isfinite(logDensity) ? nodeLogWeight + logDensity : -SpecFunc::Infinity;
      nodes[t] = node;
      logWeightedDensities[t] = logWeightedDensity;
      maxLogWeightedDensity = std::max(maxLogWeightedDensity, logWeightedDensity);
      for (UnsignedInteger i = 0; i < d; ++i)
      {
        if (++counter[i] < scaledNodes[i].getSize()) break;
        counter[i] = 0;
      }
    }
    // The moments are ratios of weighted sums, so they are invariant by the
    // common factor exp(maxLogWeightedDensity) factored out here; the total
    // mass is recovered from the remaining sum in the log domain
    Point weightedDensities(gridSize);
    CompensatedSum weightSum;
    Collection<CompensatedSum> meanSums(d);
    for (UnsignedInteger t = 0; t < gridSize; ++t)
    {
      const Scalar weightedDensity = std::isfinite(logWeightedDensities[t]) ? std::exp(logWeightedDensities[t] - maxLogWeightedDensity) : 0.0;
      weightedDensities[t] = weightedDensity;
      weightSum.add(weightedDensity);
      for (UnsignedInteger i = 0; i < d; ++i)
        meanSums[i].add(weightedDensity * nodes(t, i));
    }
    const Scalar weightMass = weightSum.value();
    Point mean(d, 0.0);
    for (UnsignedInteger i = 0; i < d; ++i)
      mean[i] = meanSums[i].value();
    const Scalar logMass = (weightMass > 0.0) ? maxLogWeightedDensity + std::log(weightMass) : -SpecFunc::Infinity;
    Bool validMass = (weightMass > 0.0) && std::isfinite(logMass) && (std::abs(std::exp(logMass) - 1.0) <= massTolerance);
    if (weightMass > 0.0)
    {
      for (UnsignedInteger i = 0; i < d; ++i)
        mean[i] /= weightMass;
    }
    SquareMatrix covariance(d);
    if (weightMass > 0.0)
    {
      // The centered sum runs over the whole grid for each of the d (d + 1) / 2
      // entries, hence the same compensation as the mean
      Collection<CompensatedSum> covarianceSums(d * d);
      for (UnsignedInteger t = 0; t < gridSize; ++t)
      {
        const Point & node = nodes[t];
        const Scalar weightedDensity = weightedDensities[t];
        if (!(weightedDensity > 0.0)) continue;
        for (UnsignedInteger i = 0; i < d; ++i)
        {
          const Scalar centeredI = node[i] - mean[i];
          for (UnsignedInteger j = 0; j <= i; ++j)
            covarianceSums[i + j * d].add(weightedDensity * centeredI * (node[j] - mean[j]));
        }
      }
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j <= i; ++j)
        {
          covariance(i, j) = covarianceSums[i + j * d].value() / weightMass;
          covariance(j, i) = covariance(i, j);
        }
    }
    Scalar varianceScale = 0.0;
    for (UnsignedInteger i = 0; i < d; ++i)
      varianceScale = std::max(varianceScale, covariance(i, i));
    Bool converged = validMass && hasPrevious;
    if (converged)
    {
      for (UnsignedInteger i = 0; i < d; ++i)
      {
        const Scalar meanScale = std::max(period_, std::abs(mean[i]));
        if (!(std::abs(mean[i] - previousMean[i]) <= tolerance * meanScale))
          converged = false;
        for (UnsignedInteger j = 0; j <= i; ++j)
        {
          const Scalar covarianceScale = std::max(varianceScale, std::abs(covariance(i, j)));
          if (!(std::abs(covariance(i, j) - previousCovariance(i, j)) <= tolerance * covarianceScale))
            converged = false;
        }
      }
    }
    if (converged)
    {
      mean_ = mean;
      covariance_ = CovarianceMatrix(d);
      for (UnsignedInteger i = 0; i < d; ++i)
        for (UnsignedInteger j = 0; j < d; ++j)
          covariance_(i, j) = covariance(i, j);
      isAlreadyComputedMean_ = true;
      isAlreadyComputedCovariance_ = true;
      return;
    }
    previousMean = mean;
    previousCovariance = covariance;
    hasPrevious = true;
    nodeNumber *= 2;
  }
}

void WrappedNormal::computeMean() const
{
  // The mean is the expectation of the fundamental-domain coordinate, not
  // necessarily the wrapped parameter mu: it tends to mu for a weak wrapping
  // and to 0, the centre of the domain, for a strong wrapping.
  computeQuadratureMoments();
}

void WrappedNormal::computeCovariance() const
{
  // Both moments come from the same quadrature over the fundamental domain:
  // the covariance tends to Sigma for a weak wrapping and to period^2 / 12
  // times the identity for a strong wrapping.
  computeQuadratureMoments();
}

Scalar WrappedNormal::computeCDF(const Point & point) const
{
  if (point.getDimension() != dimension_)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension_ << ", here dimension=" << point.getDimension();
  if (dimension_ != 1)
    return DistributionImplementation::computeCDF(point);

  // On the circle, the CDF over the fundamental domain is
  // F(x) = sum_{k in Z} [Phi((x - mu + k p)/sigma) - Phi((-p/2 - mu + k p)/sigma)]
  // or, integrating the dual Fourier series of the density term by term,
  // F(x) = (x + p/2)/p
  //        + sum_{m >= 1} exp(-2 pi^2 m^2 sigma^2 / p^2)
  //          * [sin(2 pi m (x - mu)/p) - sin(2 pi m (-p/2 - mu)/p)] / (pi m).
  // The direct sum needs O(sigma/p) terms and the Fourier series O(p/sigma)
  // terms, so evaluating the shortest of the two keeps the loop bounded.
  const Scalar halfP = period_ / 2.0;
  const Scalar x = point[0];
  const Scalar mu = mu_[0];
  const Scalar sigma = std::sqrt(sigma_(0, 0));
  const Scalar xMin = -halfP;
  const Scalar targetLog = std::log(SpecFunc::Precision);
  const Scalar latticeHalfWidth = std::ceil(std::sqrt(-2.0 * sigma * sigma * targetLog) / period_);
  const Scalar fourierModeNumber = std::ceil(std::sqrt(-2.0 * targetLog) * period_ / (SpecFunc::TWOPI * sigma));
  Scalar cdf = 0.0;
  if (fourierModeNumber < latticeHalfWidth)
  {
    const Scalar omega = SpecFunc::TWOPI / period_;
    cdf = (x - xMin) / period_;
    const UnsignedInteger modeNumber = static_cast<UnsignedInteger>(fourierModeNumber);
    for (UnsignedInteger m = 1; m <= modeNumber; ++m)
    {
      const Scalar mode = 1.0 * m;
      const Scalar decay = std::exp(-0.5 * mode * mode * omega * omega * sigma * sigma);
      cdf += decay * (std::sin(mode * omega * (x - mu)) - std::sin(mode * omega * (xMin - mu))) / (M_PI * mode);
    }
  }
  else
  {
    // Choose K such that the tail of the normal is below SpecFunc::Precision
    const UnsignedInteger K = std::max(static_cast<UnsignedInteger>(1),
                                       static_cast<UnsignedInteger>(latticeHalfWidth));
    for (SignedInteger k = -static_cast<SignedInteger>(K); k <= static_cast<SignedInteger>(K); ++k)
    {
      const Scalar shift = (1.0 * k) * period_;
      cdf += DistFunc::pNormal((x - mu + shift) / sigma)
             - DistFunc::pNormal((-halfP - mu + shift) / sigma);
    }
  }
  return std::min(std::max(cdf, 0.0), 1.0);
}

Point WrappedNormal::getParameter() const
{
  const UnsignedInteger d = dimension_;
  Point point(d + d * d + 1);
  for (UnsignedInteger i = 0; i < d; ++i)
    point[i] = mu_[i];
  UnsignedInteger idx = d;
  for (UnsignedInteger i = 0; i < d; ++i)
    for (UnsignedInteger j = 0; j < d; ++j)
      point[idx++] = sigma_(i, j);
  point[idx] = period_;
  return point;
}

void WrappedNormal::setParameter(const Point & parameter)
{
  // Infer the dimension from the size d^2 + d + 1 of the parameter vector
  const UnsignedInteger size = parameter.getSize();
  const Scalar root = (std::sqrt((1.0 * (1 + 4 * (size - 1)))) - 1.0) / 2.0;
  const UnsignedInteger d = static_cast<UnsignedInteger>(std::round(root));
  if (d * (d + 1) + 1 != size)
    throw InvalidArgumentException(HERE) << "Error: expected a parameter vector of size d^2 + d + 1 for some d >= 1, got size=" << size;

  Point mu(d);
  CovarianceMatrix sigma(d);
  for (UnsignedInteger i = 0; i < d; ++i)
    mu[i] = parameter[i];
  UnsignedInteger idx = d;
  for (UnsignedInteger i = 0; i < d; ++i)
    for (UnsignedInteger j = 0; j < d; ++j)
      sigma(i, j) = parameter[idx++];
  const Scalar period = parameter[idx];

  *this = WrappedNormal(mu, sigma, period);
}

Description WrappedNormal::getParameterDescription() const
{
  const UnsignedInteger d = dimension_;
  Description description(d + d * d + 1);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    OSS oss;
    oss << "mu_" << i;
    description[i] = oss.str();
  }
  UnsignedInteger idx = d;
  for (UnsignedInteger i = 0; i < d; ++i)
    for (UnsignedInteger j = 0; j < d; ++j)
    {
      OSS oss;
      oss << "sigma_" << i << "_" << j;
      description[idx++] = oss.str();
    }
  description[idx] = "period";
  return description;
}

void WrappedNormal::setMu(const Point & mu)
{
  const UnsignedInteger d = dimension_;
  if (mu.getDimension() != d)
    throw InvalidArgumentException(HERE) << "in WrappedNormal::setMu: mu must have dimension " << d << ", got dimension=" << mu.getDimension();

  if (mu != mu_)
  {
    mu_ = wrap(mu);
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
  }
}

Point WrappedNormal::getMu() const
{
  return mu_;
}

void WrappedNormal::setSigma(const CovarianceMatrix & sigma)
{
  const UnsignedInteger d = dimension_;
  if (sigma.getDimension() != d)
    throw InvalidArgumentException(HERE) << "in WrappedNormal::setSigma: sigma must be of dimension " << d << ", got dimension=" << sigma.getDimension();

  SymmetricMatrix sigma_sym(sigma);
  SquareMatrix sigmaEigVec(d);
  const Point sigmaEig = sigma_sym.computeEVInPlace(sigmaEigVec);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    if (sigmaEig[i] <= SpecFunc::ScalarEpsilon)
      throw InvalidArgumentException(HERE) << "in WrappedNormal::setSigma: sigma must be positive definite";
  }

  if (sigma != sigma_)
  {
    sigma_ = sigma;
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
    computeNormalization();
  }
}

CovarianceMatrix WrappedNormal::getSigma() const
{
  return sigma_;
}

void WrappedNormal::setPeriod(const Scalar period)
{
  if (period <= 0.0)
    throw InvalidArgumentException(HERE) << "in WrappedNormal::setPeriod: period must be > 0, got period=" << period;

  if (period != period_)
  {
    period_ = period;
    // Keep mu_ in the new fundamental domain
    mu_ = wrap(mu_);
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
    computeRange();
  }
}

Scalar WrappedNormal::getPeriod() const
{
  return period_;
}

void WrappedNormal::setMaxLatticeTerms(const UnsignedInteger maxTerms)
{
  if (maxTerms != maxLatticeTerms_)
  {
    maxLatticeTerms_ = maxTerms;
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
  }
}

UnsignedInteger WrappedNormal::getMaxLatticeTerms() const
{
  return maxLatticeTerms_;
}

/* Entropy of the wrapped variable, integrated on the fundamental domain by
   the same tensor Gauss-Legendre rule as the moments, applied to the smooth
   periodic integrand -p log p. */
Scalar WrappedNormal::computeEntropy() const
{
  const UnsignedInteger d = dimension_;
  const Scalar budget = 1.0 * GetQuadratureMaximumPoints();
  const Scalar tolerance = 100.0 * SpecFunc::Precision;
  // Loose sanity check that the grid resolves the density; convergence of the
  // moments and of the entropy is checked separately
  const Scalar massTolerance = 1.0e-8;
  // As for the moments, the uniform limit of the density is a budget fallback
  // and not the distribution whose entropy is requested
  checkLatticeBudget("entropy");
  const UnsignedInteger initialOrder = GetInitialQuadratureOrder(d, budget);
  UnsignedInteger nodeNumber = initialOrder;
  Scalar previousEntropy = 0.0;
  Bool hasPrevious = false;
  while (true)
  {
    // As for the moments, a coordinate whose peak crosses a bound of the
    // fundamental domain is integrated on two pieces
    Collection<Point> scaledNodes(d);
    Collection<Point> scaledWeights(d);
    Scalar total = 1.0;
    for (UnsignedInteger i = 0; i < d; ++i)
    {
      BuildCoordinateRule(mu_[i], sigma_(i, i), period_, nodeNumber, scaledNodes[i], scaledWeights[i]);
      total *= 1.0 * scaledNodes[i].getSize();
    }
    if (total > budget)
      throw NotYetImplementedException(HERE) << "Error: the entropy of the wrapped variable is integrated on a grid of "
                                             << total << " nodes, i.e. " << nodeNumber
                                             << " nodes per coordinate in dimension " << d
                                             << ", which exceeds WrappedNormal-QuadratureMaximumPoints=" << budget
                                             << ": the dimension is too large for the entropy on the fundamental domain to be computed with this budget";
    const UnsignedInteger gridSize = static_cast<UnsignedInteger>(total);
    Point logWeightedDensities(gridSize);
    Point logDensities(gridSize);
    Scalar maxLogWeightedDensity = -SpecFunc::Infinity;
    Indices counter(d, 0);
    for (UnsignedInteger t = 0; t < gridSize; ++t)
    {
      Point node(d);
      Scalar nodeLogWeight = 0.0;
      for (UnsignedInteger i = 0; i < d; ++i)
      {
        node[i] = scaledNodes[i][counter[i]];
        nodeLogWeight += std::log(scaledWeights[i][counter[i]]);
      }
      const Scalar logDensity = computeLogPDF(node);
      // Both the mass and the entropy are combinations of weighted densities,
      // which are accumulated in the log domain so that a density far above
      // one does not overflow before its contribution is weighted, and so that
      // the product of the coordinate weights does not underflow
      const Scalar logWeightedDensity = std::isfinite(logDensity) ? nodeLogWeight + logDensity : -SpecFunc::Infinity;
      logWeightedDensities[t] = logWeightedDensity;
      logDensities[t] = logDensity;
      maxLogWeightedDensity = std::max(maxLogWeightedDensity, logWeightedDensity);
      for (UnsignedInteger i = 0; i < d; ++i)
      {
        if (++counter[i] < scaledNodes[i].getSize()) break;
        counter[i] = 0;
      }
    }
    CompensatedSum weightSum;
    CompensatedSum entropySum;
    for (UnsignedInteger t = 0; t < gridSize; ++t)
    {
      if (!std::isfinite(logWeightedDensities[t])) continue;
      const Scalar weightedDensity = std::exp(logWeightedDensities[t] - maxLogWeightedDensity);
      weightSum.add(weightedDensity);
      entropySum.add(-weightedDensity * logDensities[t]);
    }
    // The entropy is a ratio of weighted sums, hence invariant by the common
    // factor exp(maxLogWeightedDensity) factored out above, whereas the total
    // mass needs this factor to be restored in the log domain
    const Scalar weightMass = weightSum.value();
    const Scalar logMass = (weightMass > 0.0) ? maxLogWeightedDensity + std::log(weightMass) : -SpecFunc::Infinity;
    const Bool validMass = (weightMass > 0.0) && std::isfinite(logMass) && (std::abs(std::exp(logMass) - 1.0) <= massTolerance);
    const Scalar currentEntropy = (weightMass > 0.0) ? entropySum.value() / weightMass : 0.0;
    if (validMass && hasPrevious && (std::abs(currentEntropy - previousEntropy) <= tolerance * (1.0 + std::abs(currentEntropy))))
      return currentEntropy;
    previousEntropy = currentEntropy;
    hasPrevious = true;
    nodeNumber *= 2;
  }
}

Bool WrappedNormal::isContinuous() const
{
  return true;
}

void WrappedNormal::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("mu_", mu_);
  adv.saveAttribute("sigma_", sigma_);
  adv.saveAttribute("period_", period_);
  adv.saveAttribute("maxLatticeTerms_", maxLatticeTerms_);
  adv.saveAttribute("logNormalization_", logNormalization_);
  adv.saveAttribute("sigmaInv_", sigmaInv_);
  adv.saveAttribute("sigmaDet_", sigmaDet_);
}

void WrappedNormal::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute("mu_", mu_);
  adv.loadAttribute("sigma_", sigma_);
  adv.loadAttribute("period_", period_);
  // The class shadows the base dimension_ member: restore it from mu_
  dimension_ = mu_.getDimension();
  if (adv.hasAttribute("maxLatticeTerms_"))
    adv.loadAttribute("maxLatticeTerms_", maxLatticeTerms_);
  else
    maxLatticeTerms_ = ResourceMap::GetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms");
  adv.loadAttribute("logNormalization_", logNormalization_);
  adv.loadAttribute("sigmaInv_", sigmaInv_);
  adv.loadAttribute("sigmaDet_", sigmaDet_);
  // Regenerate the diagonalization cache and the range
  computeNormalization();
  computeRange();
}

END_NAMESPACE_OPENTURNS