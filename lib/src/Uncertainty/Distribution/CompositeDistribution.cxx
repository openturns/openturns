//                                               -*- C++ -*-
/**
 *  @brief The CompositeDistribution distribution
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
#include <vector>

#include "openturns/CompositeDistribution.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/MethodBoundEvaluation.hxx"
#include "openturns/Brent.hxx"
#include "openturns/GoldenSectionSearch.hxx"
#include "openturns/Interval.hxx"
#include "openturns/OptimizationProblem.hxx"
#include "openturns/SobolSequence.hxx"
#include "openturns/IdentityFunction.hxx"
#include "openturns/ComposedFunction.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace
{
// Build the root-finding solver. Its absolute tolerance is rescaled by the
// width of the antecedent range for narrow supports, but capped at the solver
// epsilon so that a very wide support, e.g. resulting from placeholder
// infinite bounds, does not yield a tolerance larger than the scale of the
// distribution itself.
Brent BuildSolver(const Distribution & antecedent)
{
  const Scalar epsilon = ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon");
  const Scalar rangeLength = antecedent.getRange().getUpperBound()[0] - antecedent.getRange().getLowerBound()[0];
  return Brent(epsilon * std::min(1.0, rangeLength), epsilon, epsilon);
}
}

CLASSNAMEINIT(CompositeDistribution)

static const Factory<CompositeDistribution> Factory_CompositeDistribution;

/* Default constructor */
CompositeDistribution::CompositeDistribution()
  : DistributionImplementation()
  , function_(IdentityFunction(1))
  , antecedent_(Uniform(0.0, 1.0))
  , bounds_(0)
  , values_(0)
  , probabilities_(0)
  , increasing_(0)
  , solver_(Brent(ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon"), ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon"), ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon")))
{
  setParallel(false);
  setName("CompositeDistribution");
  setDimension(1);
  // Update the derivative attributes. It also recompute the range
  update();
}

/* Parameters constructor */
CompositeDistribution::CompositeDistribution(const Function & function,
    const Distribution & antecedent)
  : DistributionImplementation()
  , function_(function)
  , antecedent_(antecedent)
  , bounds_(0)
  , values_(0)
  , probabilities_(0)
  , increasing_(0)
  , solver_(BuildSolver(antecedent))
{
  setName("CompositeDistribution");
  // This method check everything and call the update() method.
  setFunctionAndAntecedent(function, antecedent);
}

/* Parameters constructor */
CompositeDistribution::CompositeDistribution(const Function & function,
    const Distribution & antecedent,
    const Point & bounds,
    const Point & values)
  : DistributionImplementation()
  , function_(function)
  , antecedent_(antecedent)
  , bounds_(bounds)
  , values_(values)
  , probabilities_(0)
  , increasing_(0)
  , solver_(BuildSolver(antecedent))
{
  // We don't know if the function is thread-safe and it could be called in parallel in computePDF()
  setParallel(false);
  setName("CompositeDistribution");
  if (function.getInputDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the function must have an input dimension equal to 1, here input dimension=" << function.getInputDimension();
  if (function.getOutputDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the function must have an output dimension equal to 1, here input dimension=" << function.getOutputDimension();
  if (antecedent.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the antecedent must have dimension 1. Here dimension=" << antecedent.getDimension();
  const UnsignedInteger size = bounds.getSize();
  if (size < 2) throw InvalidArgumentException(HERE) << "Error: there must be at least two bounds.";
  if (size != values.getSize()) throw InvalidArgumentException(HERE) << "Error: the size of the bounds=" << bounds.getSize() << " is not equal to the size of the values=" << values.getSize();
  probabilities_ = Point(size, 0.0);
  // Compute the probabilities
  // We start at i=1 because the first bound is the lower bound of the range, where CDF == 0.0
  for (UnsignedInteger i = 1; i < size - 1; ++i) probabilities_[i] = antecedent.computeCDF(bounds[i]);
  probabilities_[size - 1] = 1.0;
  increasing_ = Indices(size - 1);
  // Compute the variations
  for (UnsignedInteger i = 0; i < size - 1; ++i) increasing_[i] = values_[i + 1] > values[i];
  // Compute the range
  const Scalar xMin = *std::min_element(values.begin(), values.end());
  const Scalar xMax = *std::max_element(values.begin(), values.end());
  // Range based on interval arithmetic
  setRange(Interval(xMin, xMax));
}

/* Constructor with an explicit choice of the partition algorithm. It is
   reserved for the minimum volume level sets, which fall back to the legacy
   derivative partition when the PDF of a univariate distribution is not smooth
   enough for the paranoid check */
CompositeDistribution::CompositeDistribution(const Function & function,
    const Distribution & antecedent,
    const Bool checkMonotonicity)
  : DistributionImplementation()
  , function_(function)
  , antecedent_(antecedent)
  , bounds_(0)
  , values_(0)
  , probabilities_(0)
  , increasing_(0)
  , solver_(Brent(ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon") * (antecedent.getRange().getUpperBound()[0] - antecedent.getRange().getLowerBound()[0]), ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon"), ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon")))
{
  setParallel(false);
  setName("CompositeDistribution");
  setFunctionAndAntecedentWithMode(function, antecedent, checkMonotonicity);
}

/* Constructor from a complete description of the monotonicity partition, without
   any check nor search of the partition. It is meant for the distribution
   arithmetic methods, which know the partition analytically and need the
   fastest possible construction, see DistributionImplementation::sqr() */
CompositeDistribution::CompositeDistribution(const Function & function,
    const Distribution & antecedent,
    const Point & bounds,
    const Point & values,
    const Point & probabilities,
    const Indices & increasing)
  : DistributionImplementation()
  , function_(function)
  , antecedent_(antecedent)
  , bounds_(bounds)
  , values_(values)
  , probabilities_(probabilities)
  , increasing_(increasing)
  , solver_(Brent(ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon") * (antecedent.getRange().getUpperBound()[0] - antecedent.getRange().getLowerBound()[0]), ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon"), ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon")))
{
  // We don't know if the function is thread-safe and it could be called in parallel in computePDF()
  setParallel(false);
  setName("CompositeDistribution");
  // The range is the smallest interval containing the values at the bounds of
  // the partition, which are the extrema of the function on its definition domain
  setRange(Interval(*std::min_element(values_.begin(), values_.end()),
                    *std::max_element(values_.begin(), values_.end())));
}

/* Set the function and antecedent with check */
void CompositeDistribution::setFunctionAndAntecedent(const Function & function,
    const Distribution & antecedent)
{
  setFunctionAndAntecedentWithMode(function, antecedent, ResourceMap::GetAsBool("CompositeDistribution-Paranoid"));
}

/* Set the function and antecedent and build the partition with the chosen algorithm */
void CompositeDistribution::setFunctionAndAntecedentWithMode(const Function & function,
    const Distribution & antecedent,
    const Bool checkMonotonicity)
{
  if (function.getInputDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the function must have an input dimension equal to 1, here input dimension=" << function.getInputDimension();
  if (function.getOutputDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the function must have an output dimension equal to 1, here input dimension=" << function.getOutputDimension();
  if (antecedent.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the antecedent must have dimension 1. Here dimension=" << antecedent.getDimension();
  // If the antecedent is itself a composite distribution, compose the two
  // functions so that the antecedent remains non composite, see issue #1479
  const CompositeDistribution * compositeAntecedent = dynamic_cast<const CompositeDistribution *>(antecedent.getImplementation().get());
  if (compositeAntecedent)
  {
    setFunctionAndAntecedentWithMode(Function(new ComposedFunction(function, compositeAntecedent->getFunction())), compositeAntecedent->getAntecedent(), checkMonotonicity);
    return;
  }
  // The candidate state is only committed when its partition can be built: a
  // rejection leaves the previous distribution untouched and usable, so that a
  // caller can try another function or another antecedent, or catch the
  // exception and go on with the distribution it had. Committing the inputs
  // before the check would leave the rejected function installed, with the
  // partition of the previous one, and a second call with the same function
  // would not even check it again
  const Function previousFunction(function_);
  const Distribution previousAntecedent(antecedent_);
  const Point previousBounds(bounds_);
  const Point previousValues(values_);
  const Point previousProbabilities(probabilities_);
  const Indices previousIncreasing(increasing_);
  const Solver previousSolver(solver_);
  const Interval previousRange(getRange());
  const Bool previousIsParallel(isParallel_);
  const Bool previousAlreadyComputedMean(isAlreadyComputedMean_);
  const Bool previousAlreadyComputedCovariance(isAlreadyComputedCovariance_);
  function_ = function;
  antecedent_ = antecedent;
  // When the antecedent is a composite distribution, it has been flattened
  // above: the range of the actual antecedent may differ a lot from the range
  // used to initialize the solver, so restart the solver on this range, see #1479
  solver_ = BuildSolver(antecedent);
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  setParallel(function.getImplementation()->isParallel() && antecedent.getImplementation()->isParallel());
  try
  {
    if (checkMonotonicity) updateParanoid();
    else updateLegacy();
  }
  catch (...)
  {
    function_ = previousFunction;
    antecedent_ = previousAntecedent;
    bounds_ = previousBounds;
    values_ = previousValues;
    probabilities_ = previousProbabilities;
    increasing_ = previousIncreasing;
    solver_ = previousSolver;
    setRange(previousRange);
    isParallel_ = previousIsParallel;
    isAlreadyComputedMean_ = previousAlreadyComputedMean;
    isAlreadyComputedCovariance_ = previousAlreadyComputedCovariance;
    throw;
  }
}

// Structure used to wrap the gradient of the function into a Function
class CompositeDistributionDerivativeEvaluation : public EvaluationImplementation
{
public:
  explicit CompositeDistributionDerivativeEvaluation(const Function & function)
    : EvaluationImplementation()
    , function_(function)
  {}

  CompositeDistributionDerivativeEvaluation * clone() const override
  {
    return new CompositeDistributionDerivativeEvaluation(*this);
  }

  Point operator()(const Point & point) const override
  {
    Point value(1, function_.gradient(point)(0, 0));
    return value;
  }

  UnsignedInteger getInputDimension() const override
  {
    return function_.getInputDimension();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }
private:
  const Function & function_;
};


/* Build the monotonicity partition from the given split points, the zeros of
   the derivative being located inside each of the associated intervals */
void CompositeDistribution::buildPartition(const Function & derivative,
    const Point & splitPoints)
{
  const UnsignedInteger size = splitPoints.getSize();
  const Scalar xMin = splitPoints[0];
  const Scalar xMax = splitPoints[size - 1];
  const Scalar solverEpsilon = ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon");
  // Two bounds closer than this resolution cannot be distinguished
  const Scalar resolution = solverEpsilon * (xMax - xMin);
  // The derivative is evaluated once at every split point: it tells whether a
  // cell can contain a zero of the derivative, and whether a split point where
  // the derivative vanishes is an extremum
  Point slopes(size);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar abscissa = splitPoints[i];
    try
    {
      slopes[i] = derivative(Point(1, abscissa))[0];
    }
    catch (...)
    {
      throw NotDefinedException(HERE) << "Error: cannot evaluate the derivative at x=" << abscissa;
    }
    if (!std::isfinite(slopes[i])) throw NotDefinedException(HERE) << "Error: cannot evaluate the derivative at x=" << abscissa;
  }
  // The bounds of the partition are the bounds of the range and the zeros of
  // the derivative located inside the intervals between two consecutive split
  // points
  Point candidates(1, xMin);
  // The roots are collected apart from the other candidates: when a root lies
  // within the partition resolution of a split point, the root must replace
  // the split point rather than be dropped, otherwise the cell around the
  // extremum is taken for a monotone one
  Point roots(0);
  for (UnsignedInteger i = 1; i < size; ++i)
  {
    const Scalar a = splitPoints[i - 1];
    const Scalar b = splitPoints[i];
    const Scalar fpA = slopes[i - 1];
    const Scalar fpB = slopes[i];
    // The sign of the derivative is only known at the bounds of the interval
    // where it does not vanish, and a zero of the derivative is looked for only
    // when these signs differ
    if ((fpA == 0.0) || (fpB == 0.0) || ((fpA > 0.0) == (fpB > 0.0))) continue;
    try
    {
      const Scalar root = solver_.solve(derivative, 0.0, a, b, fpA, fpB);
      if (std::isfinite(root)) roots.add(root);
    }
    catch(...)
    {
      // Nothing to do: the derivative does not change sign in this interval
    }
  }
  // A split point where the derivative vanishes is a candidate when the
  // derivative has opposite signs on its two sides: it is then an extremum, and
  // the two cells it separates are skipped by the search above, since one of
  // their bounds is exactly this stationary point. A stationary point whose
  // derivative keeps the same sign around it is not an extremum and is left
  // alone
  for (UnsignedInteger i = 1; i + 1 < size; ++i)
  {
    if (slopes[i] != 0.0) continue;
    Bool hasLowerSlope = false;
    Scalar lowerSlope = 0.0;
    for (UnsignedInteger j = i; j > 0; --j)
      if (slopes[j - 1] != 0.0)
      {
        lowerSlope = slopes[j - 1];
        hasLowerSlope = true;
        break;
      }
    Bool hasUpperSlope = false;
    Scalar upperSlope = 0.0;
    for (UnsignedInteger j = i + 1; j < size; ++j)
      if (slopes[j] != 0.0)
      {
        upperSlope = slopes[j];
        hasUpperSlope = true;
        break;
      }
    if (hasLowerSlope && hasUpperSlope && ((lowerSlope > 0.0) != (upperSlope > 0.0)))
      candidates.add(splitPoints[i]);
  }
  candidates.add(xMax);
  std::sort(candidates.begin(), candidates.end());
  std::sort(roots.begin(), roots.end());
  // The bounds of the partition are the distinct candidates, in increasing
  // order. A root takes precedence over a split point it nearly coincides with
  Point partitionBounds(0);
  UnsignedInteger rootIndex = 0;
  UnsignedInteger candidateIndex = 0;
  Bool lastIsRoot = false;
  Bool lastIsOuterBound = false;
  while ((rootIndex < roots.getSize()) || (candidateIndex < candidates.getSize()))
  {
    Bool takeRoot = true;
    if (rootIndex >= roots.getSize()) takeRoot = false;
    else if (candidateIndex >= candidates.getSize()) takeRoot = true;
    else takeRoot = roots[rootIndex] <= candidates[candidateIndex];
    const Scalar candidate = takeRoot ? roots[rootIndex++] : candidates[candidateIndex++];
    const Bool isOuterBound = !takeRoot && ((candidate == xMin) || (candidate == xMax));
    if ((partitionBounds.getSize() == 0) || (candidate - partitionBounds[partitionBounds.getSize() - 1] > resolution))
    {
      partitionBounds.add(candidate);
      lastIsRoot = takeRoot;
      lastIsOuterBound = isOuterBound;
    }
    else if (isOuterBound)
    {
      // An outer bound is never dropped in favour of a nearby root or split
      // point: both are kept so that no cell loses its antecedent probability
      if (candidate != partitionBounds[partitionBounds.getSize() - 1])
      {
        partitionBounds.add(candidate);
        lastIsRoot = false;
        lastIsOuterBound = true;
      }
    }
    else if (takeRoot && lastIsOuterBound)
    {
      // A root near an outer bound is kept next to it for the same reason
      if (candidate != partitionBounds[partitionBounds.getSize() - 1])
      {
        partitionBounds.add(candidate);
        lastIsRoot = true;
        lastIsOuterBound = false;
      }
    }
    else if (takeRoot && !lastIsRoot)
    {
      partitionBounds[partitionBounds.getSize() - 1] = candidate;
      lastIsRoot = true;
    }
  }
  const UnsignedInteger boundNumber = partitionBounds.getSize();
  bounds_ = partitionBounds;
  values_ = Point(boundNumber);
  probabilities_ = Point(boundNumber);
  increasing_ = Indices(boundNumber - 1);
  for (UnsignedInteger i = 0; i < boundNumber; ++i)
  {
    const Scalar abscissa = partitionBounds[i];
    try
    {
      values_[i] = function_(Point(1, abscissa))[0];
    }
    catch (...)
    {
      throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << abscissa;
    }
    if (!std::isfinite(values_[i])) throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << abscissa;
    probabilities_[i] = antecedent_.computeCDF(abscissa);
    if (i > 0) increasing_[i - 1] = values_[i] > values_[i - 1];
  }
  const Scalar fMin = *std::min_element(values_.begin(), values_.end());
  const Scalar fMax = *std::max_element(values_.begin(), values_.end());
  setRange(Interval(fMin, fMax));
}

/* Check the monotonicity of the function on the partition */
String CompositeDistribution::checkMonotonicity(const Function & derivative,
    Scalar & intervalLowerBound,
    Scalar & intervalUpperBound,
    UnsignedInteger & intervalIndex,
    Scalar & violationLowerAbscissa,
    Scalar & violationUpperAbscissa) const
{
  const Scalar epsilon = ResourceMap::GetAsScalar("CompositeDistribution-MonotonicityEpsilon");
  // The resolution of the check is defined as a probability of the antecedent:
  // it sets which intervals and sampled violations the check investigates,
  // whatever the scale of the abscissas, and the probability below which two
  // abscissas are considered as coincident
  const Scalar delta = ResourceMap::GetAsScalar("CompositeDistribution-ParanoidDelta");
  // The samples are placed at equal probabilities of the antecedent, so that no
  // sample is wasted in a tail of small probability and, the abscissas being
  // given by the antecedent itself, they cannot be aligned with a fixed period
  // of the function as the points of a regular grid can
  const UnsignedInteger sampleNumber = 4;
  for (UnsignedInteger k = 0; k < increasing_.getSize(); ++k)
  {
    const Scalar a = bounds_[k];
    const Scalar b = bounds_[k + 1];
    const Scalar intervalProbability = probabilities_[k + 1] - probabilities_[k];
    // An interval of probability below delta is not checked: the threshold
    // sets which intervals the check investigates
    if (intervalProbability <= delta) continue;
    // A cell between two consecutive extrema of the function legitimately has a
    // vanishing derivative at both bounds. It is pathological only when the
    // derivative vanishes inside as well while the function goes from one value
    // to another one: it is then piecewise constant with jumps, so its image has
    // a gap in its support which a CompositeDistribution does not represent, and
    // no sampling of the values can repair the partition there
    Scalar derivativeLowerBound = 0.0;
    Scalar derivativeUpperBound = 0.0;
    try
    {
      derivativeLowerBound = derivative(Point(1, a))[0];
      derivativeUpperBound = derivative(Point(1, b))[0];
    }
    catch (...)
    {
      // Nothing to check where the derivative cannot be evaluated
      derivativeLowerBound = 1.0;
      derivativeUpperBound = -1.0;
    }
    const Scalar boundsRoundingTolerance = 4.0 * SpecFunc::Precision * (std::abs(values_[k]) + std::abs(values_[k + 1]));
    if ((derivativeLowerBound == 0.0) && (derivativeUpperBound == 0.0) && (std::abs(values_[k + 1] - values_[k]) > boundsRoundingTolerance))
    {
      // A zero derivative below the resolution of the symbolic differentiator
      // is reported as zero: Ev3 treats the coefficients below 1e-10 as null,
      // so the strictly increasing g(x) = 1e-15 x has a zero derivative
      // everywhere and would be taken for a piecewise constant function. The
      // diagnosis is corroborated by local constancy: a function which is
      // piecewise constant keeps its value on a neighbourhood of each sample,
      // whereas the slope of g shows at any offset scale. Only a function
      // whose derivative vanishes and which is locally constant is piecewise
      // constant with jumps, its image having a gap in its support.
      const Scalar localOffset = 1.0e-6 * (b - a);
      Bool derivativeVanishes = true;
      for (UnsignedInteger j = 1; j <= sampleNumber; ++j)
      {
        const Scalar abscissa = antecedent_.computeScalarQuantile(probabilities_[k] + (j * intervalProbability) / (sampleNumber + 1));
        Scalar sampleValue = 0.0;
        Scalar shiftedValue = 0.0;
        Scalar derivativeValue = 1.0;
        try
        {
          sampleValue = function_(Point(1, abscissa))[0];
          shiftedValue = function_(Point(1, abscissa + localOffset))[0];
          derivativeValue = derivative(Point(1, abscissa))[0];
        }
        catch (...)
        {
          derivativeVanishes = false;
          break;
        }
        if (!std::isfinite(sampleValue) || !std::isfinite(shiftedValue))
        {
          derivativeVanishes = false;
          break;
        }
        const Scalar sampleRoundingTolerance = 4.0 * SpecFunc::Precision * (std::abs(sampleValue) + std::abs(shiftedValue));
        if (!(derivativeValue == 0.0) || (std::abs(shiftedValue - sampleValue) > sampleRoundingTolerance))
        {
          derivativeVanishes = false;
          break;
        }
      }
      if (derivativeVanishes)
        throw InvalidArgumentException(HERE) << "Error: the derivative of the function vanishes at the bounds of the interval [" << a << ", " << b << "] of the antecedent, of probability " << intervalProbability << ", and at every point where the interval is sampled, where the function goes from " << values_[k] << " to " << values_[k + 1] << ": the function is piecewise constant with jumps, so its image has a gap in its support, which a CompositeDistribution does not represent. Use the four-argument constructor to give the monotonicity intervals explicitly.";
    }
    const Bool isIncreasing = increasing_[k] == 1;
    Scalar previousAbscissa = a;
    Scalar previousValue = values_[k];
    // The interior is sampled at sampleNumber abscissas of equal probability,
    // and the last sample is compared with the value at the upper bound of the
    // interval: the sampleNumber + 1 subintervals of equal probability are all
    // checked, including the last one, which a loop over the interior samples
    // followed by the bound does not cover
    for (UnsignedInteger j = 1; j <= sampleNumber + 1; ++j)
    {
      const Bool isBound = (j == sampleNumber + 1);
      const Scalar abscissa = isBound ? b : antecedent_.computeScalarQuantile(probabilities_[k] + (j * intervalProbability) / (sampleNumber + 1));
      Scalar value = values_[k + 1];
      if (!isBound)
      {
        try
        {
          value = function_(Point(1, abscissa))[0];
        }
        catch (...)
        {
          // Nothing to check at a point where the function cannot be evaluated
          continue;
        }
        if (!std::isfinite(value)) continue;
      }
      const Scalar probability = std::abs(antecedent_.computeCDF(Point(1, abscissa)) - antecedent_.computeCDF(Point(1, previousAbscissa)));
      const Scalar tolerance = epsilon * (1.0 + std::abs(previousValue) + std::abs(value));
      const Bool isViolated = isIncreasing ? (previousValue > value + tolerance) : (value > previousValue + tolerance);
      // A monotone function taking the same value at two abscissas is constant
      // between them, so the image of an antecedent interval of positive
      // probability is a single point: the image distribution is not continuous,
      // which a CompositeDistribution cannot represent. The test uses the
      // rounding error of the values rather than the tolerance of the
      // monotonicity test, which is far larger, and it ignores the pairs of
      // abscissas closer than delta in probability. It comes after the
      // monotonicity one, as coming back to a previous value through a change
      // of direction is a violation before being a flat part. The threshold is
      // proportional to the magnitude of the values, so that a function whose
      // values are scaled far below one is not seen as constant.
      const Scalar roundingTolerance = 4.0 * SpecFunc::Precision * (std::abs(previousValue) + std::abs(value));
      if ((probability > delta) && (!(std::abs(value - previousValue) > roundingTolerance)))
      {
        OSS oss;
        oss << "Error: the function is constant on the interval [" << previousAbscissa << ", " << abscissa << "] of the antecedent, of probability " << probability << ", its value being " << previousValue << " at both bounds: the image distribution would not be continuous on this interval, and a CompositeDistribution is defined for a function which is not constant on a set of positive probability.";
        throw InvalidArgumentException(HERE) << oss.str();
      }
      if (isViolated && (probability > delta))
      {
        // The monotonicity which is contradicted is the one assumed on the whole
        // interval of the partition: this interval is where the extremum
        // responsible for the violation is to be searched, which may be far from
        // the two abscissas exhibiting the violation
        intervalLowerBound = a;
        intervalUpperBound = b;
        intervalIndex = k;
        violationLowerAbscissa = previousAbscissa;
        violationUpperAbscissa = abscissa;
        OSS oss;
        oss << "Error: the function is not monotone on the interval [" << a << ", " << b << "] of the partition used to build the distribution: f(" << previousAbscissa << ")=" << previousValue << " and f(" << abscissa << ")=" << value << " contradict the " << (isIncreasing ? "increasing" : "decreasing") << " monotonicity assumed on this interval. The monotonicity intervals are located from the zeros of the derivative on a regular grid of CompositeDistribution-StepNumber=" << ResourceMap::GetAsUnsignedInteger("CompositeDistribution-StepNumber") << " subintervals of the range of the antecedent, which assumes that the function is monotone between two consecutive zeros of its derivative. Use the four-argument constructor to give the monotonicity intervals explicitly, or set CompositeDistribution-Paranoid to false if the function is known to be nice.";
        return oss.str();
      }
      previousAbscissa = abscissa;
      previousValue = value;
    }
  }
  return String();
}

/* Compute all the derivative attributes */
void CompositeDistribution::update()
{
  if (ResourceMap::GetAsBool("CompositeDistribution-Paranoid")) updateParanoid();
  else updateLegacy();
}

/* Compute all the derivative attributes with the legacy derivative partition,
   which is the behaviour of the versions before issue #3501 */
void CompositeDistribution::updateLegacy()
{
  // First, compute the roots of the gradient
  const Scalar xMin = antecedent_.getRange().getLowerBound()[0] + ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon");
  const Scalar xMax = antecedent_.getRange().getUpperBound()[0] - ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon");
  if (!std::isfinite(xMin) || !std::isfinite(xMax)) throw NotDefinedException(HERE) << "Error: cannot build a CompositeDistribution over an antecedent with infinite range bounds";
  bounds_ = Point(1, xMin);
  try
  {
    values_ = function_(Point(1, xMin));
  }
  catch (...)
  {
    throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << xMin;
  }
  if (!std::isfinite(values_[0])) throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << xMin;
  probabilities_ = Point(1, antecedent_.computeCDF(xMin));
  increasing_ = Indices(0);
  const UnsignedInteger n = ResourceMap::GetAsUnsignedInteger("CompositeDistribution-StepNumber");
  const Function derivative(new CompositeDistributionDerivativeEvaluation(function_));
  Scalar a = xMin;
  Scalar fpA = -1.0;
  try
  {
    fpA = derivative(Point(1, a))[0];
  }
  catch (...)
  {
    throw NotDefinedException(HERE) << "Error: cannot evaluate the derivative at x=" << a;
  }
  if (!std::isfinite(fpA)) throw NotDefinedException(HERE) << "Error: cannot evaluate the derivative at x=" << a;
  Scalar b = a;
  Scalar fpB = fpA;
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    a = b;
    fpA = fpB;
    b = ((i + 1) * xMax + (n - i) * xMin) / (n + 1);
    try
    {
      fpB = derivative(Point(1, b))[0];
    }
    catch (...)
    {
      throw NotDefinedException(HERE) << "Error: cannot evaluate the derivative at x=" << b;
    }
    if (!std::isfinite(fpB)) throw NotDefinedException(HERE) << "Error: cannot evaluate the derivative at x=" << b;
    try
    {
      const Scalar root = solver_.solve(derivative, 0.0, a, b, fpA, fpB);
      bounds_.add(root);
      Scalar value = -1.0;
      try
      {
        value = function_(Point(1, root))[0];
      }
      catch (...)
      {
        throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << root;
      }
      if (!std::isfinite(value)) throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << root;
      increasing_.add(value > values_[values_.getSize() - 1]);
      values_.add(value);
      probabilities_.add(antecedent_.computeCDF(root));
    }
    catch (...)
    {
      // Nothing to do
    }
  }
  bounds_.add(xMax);
  Scalar value = -1.0;
  try
  {
    value = function_(Point(1, xMax))[0];
  }
  catch (...)
  {
    throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << xMax;
  }
  if (!std::isfinite(value)) throw NotDefinedException(HERE) << "Error: cannot evaluate the function at x=" << xMax;
  increasing_.add(value > values_[values_.getSize() - 1]);
  values_.add(value);
  probabilities_.add(Point(1, antecedent_.computeCDF(xMax)));
  const Scalar fMin = *std::min_element(values_.begin(), values_.end());
  const Scalar fMax = *std::max_element(values_.begin(), values_.end());
  setRange(Interval(fMin, fMax));
}

/* Compute all the derivative attributes with the paranoid check and repair */
void CompositeDistribution::updateParanoid()
{
  // The partition is built on the range of the antecedent, slightly shrunk to
  // avoid the singularities of the function at the bounds of an open interval
  const Scalar xMin = antecedent_.getRange().getLowerBound()[0] + ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon");
  const Scalar xMax = antecedent_.getRange().getUpperBound()[0] - ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon");
  if (!std::isfinite(xMin) || !std::isfinite(xMax)) throw NotDefinedException(HERE) << "Error: cannot build a CompositeDistribution over an antecedent with infinite range bounds";
  // The zeros of the derivative, located on a regular grid of split points,
  // give the monotonicity intervals as long as the function is monotone between
  // two consecutive zeros.
  const Function derivative(new CompositeDistributionDerivativeEvaluation(function_));
  const UnsignedInteger stepNumber = ResourceMap::GetAsUnsignedInteger("CompositeDistribution-StepNumber");
  Point splitPoints(stepNumber + 2);
  for (UnsignedInteger i = 0; i <= stepNumber + 1; ++i)
    splitPoints[i] = xMin + (1.0 * i) * (xMax - xMin) / (1.0 * (stepNumber + 1));
  // The resolution of the check, defined as a probability of the antecedent:
  // it sets which intervals and sampled violations the check investigates
  const Scalar delta = ResourceMap::GetAsScalar("CompositeDistribution-ParanoidDelta");
  if (!(delta > 0.0) || !(delta <= 1.0)) throw InvalidArgumentException(HERE) << "Error: the resolution of the paranoid check must be in (0, 1], here CompositeDistribution-ParanoidDelta=" << delta;
  // One extremum is repaired at each attempt and each repair divides the
  // probability of the violating interval, so that ceil(-log2(delta)) attempts
  // are enough to reach the resolution delta; the margin absorbs the repairs
  // which do not reduce the interval that fast. The logarithm avoids the
  // reciprocal 1 / delta, which would overflow for a tiny delta.
  const UnsignedInteger maximumAttempt = 1 + static_cast<UnsignedInteger>(std::ceil(-std::log2(delta))) + 8;
  const Scalar epsilon = ResourceMap::GetAsScalar("CompositeDistribution-MonotonicityEpsilon");
  const Scalar solverEpsilon = ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon");
  String violation;
  for (UnsignedInteger attempt = 0; attempt < maximumAttempt; ++attempt)
  {
    buildPartition(derivative, splitPoints);
    Scalar intervalLowerBound = 0.0;
    Scalar intervalUpperBound = 0.0;
    UnsignedInteger intervalIndex = 0;
    Scalar violationLowerAbscissa = 0.0;
    Scalar violationUpperAbscissa = 0.0;
    violation = checkMonotonicity(derivative, intervalLowerBound, intervalUpperBound, intervalIndex, violationLowerAbscissa, violationUpperAbscissa);
    if (violation.empty()) return;
    // A smooth extremum splits the interval into two monotone parts. It is
    // located on the values of the function rather than on the zeros of its
    // derivative, which may be unusable exactly where the partition is wrong,
    // see issue #3501
    const Bool maximize = increasing_[intervalIndex] == 1;
    OptimizationProblem extremumProblem(function_);
    extremumProblem.setMinimization(!maximize);
    extremumProblem.setBounds(Interval(Point(1, intervalLowerBound), Point(1, intervalUpperBound)));
    GoldenSectionSearch extremumSearch(extremumProblem);
    // The extremum is only located with the precision of the golden section
    // search, which is limited by the square root of the machine precision of
    // the abscissas: it is located accurately enough to bracket the zero of the
    // derivative, not to classify the function at the scale of delta
    extremumSearch.setMaximumAbsoluteError(0.0);
    extremumSearch.setMaximumRelativeError(solverEpsilon);
    extremumSearch.run();
    const Scalar extremum = extremumSearch.getResult().getOptimalPoint()[0];
    // An extremum at a bound of the violating interval is not a smooth extremum
    // of the interval, so that adding it to the partition would not repair the
    // violation. The two abscissas where the monotonicity is contradicted are
    // then bisected, keeping the half on which the contradiction holds, until
    // the pair reaches the resolution delta: the values then stay apart
    // whatever the scale, which is the signature of a jump
    if (!(extremum > intervalLowerBound) || !(extremum < intervalUpperBound))
    {
      const Bool isIncreasing = increasing_[intervalIndex] == 1;
      const auto isViolated = [isIncreasing, epsilon](const Scalar firstValue, const Scalar secondValue) -> Bool
      {
        const Scalar tolerance = epsilon * (1.0 + std::abs(firstValue) + std::abs(secondValue));
        return isIncreasing ? (firstValue > secondValue + tolerance) : (secondValue > firstValue + tolerance);
      };
      Scalar leftAbscissa = violationLowerAbscissa;
      Scalar rightAbscissa = violationUpperAbscissa;
      Scalar leftValue = function_(Point(1, leftAbscissa))[0];
      Scalar rightValue = function_(Point(1, rightAbscissa))[0];
      Bool located = false;
      while (std::abs(antecedent_.computeCDF(Point(1, rightAbscissa)) - antecedent_.computeCDF(Point(1, leftAbscissa))) > delta)
      {
        const Scalar middleAbscissa = 0.5 * (leftAbscissa + rightAbscissa);
        // The bisection stops when the abscissas cannot be separated any more
        if (!(middleAbscissa > leftAbscissa) || !(middleAbscissa < rightAbscissa)) break;
        const Scalar middleValue = function_(Point(1, middleAbscissa))[0];
        const Bool lowerHalfViolated = isViolated(leftValue, middleValue);
        const Bool upperHalfViolated = isViolated(middleValue, rightValue);
        // A single jump leaves the contradiction on exactly one side
        if (lowerHalfViolated == upperHalfViolated) break;
        located = true;
        if (lowerHalfViolated)
        {
          rightAbscissa = middleAbscissa;
          rightValue = middleValue;
        }
        else
        {
          leftAbscissa = middleAbscissa;
          leftValue = middleValue;
        }
      }
      OSS oss;
      oss << violation;
      if (located)
        oss << " The discontinuity is located in [" << leftAbscissa << ", " << rightAbscissa << "], where the function goes from " << leftValue << " to " << rightValue << " at a scale below CompositeDistribution-ParanoidDelta=" << delta << ": the image distribution has a gap in its support, which a CompositeDistribution does not represent. Use the four-argument constructor to give the monotonicity intervals explicitly.";
      else
        oss << " The violation cannot be isolated on a smaller interval, so that it cannot be repaired by splitting the partition at the resolution CompositeDistribution-ParanoidDelta=" << delta << ". Use the four-argument constructor to give the monotonicity intervals explicitly.";
      throw InvalidArgumentException(HERE) << oss.str();
    }
    // A smooth extremum and a jump are told apart by the way each side
    // approaches the value at the extremum when the abscissa spread shrinks:
    // the deviation is divided by about four around a smooth extremum and
    // stays unchanged around a jump. Comparing the two sides with each other
    // would cancel their common even part and misclassify a smooth even
    // extremum as a jump.
    // The spread is a fraction of the violating interval, large enough that the
    // located extremum is well inside the evaluated points
    Scalar shift = (intervalUpperBound - intervalLowerBound) / 16.0;
    shift = std::min(shift, 0.5 * (extremum - intervalLowerBound));
    shift = std::min(shift, 0.5 * (intervalUpperBound - extremum));
    Scalar centerValue = 0.0;
    try
    {
      centerValue = function_(Point(1, extremum))[0];
    }
    catch (...)
    {
      OSS oss;
      oss << violation << " The function cannot be evaluated around x=" << extremum << ", so its monotonicity cannot be established there.";
      throw InvalidArgumentException(HERE) << oss.str();
    }
    Scalar lowerOuterValue = 0.0;
    Scalar lowerInnerValue = 0.0;
    Scalar upperInnerValue = 0.0;
    Scalar upperOuterValue = 0.0;
    Bool isDiscontinuous = false;
    Bool isProbeResolved = false;
    Scalar probeShift = shift;
    Scalar evaluatedShift = shift;
    // Refine the probes until the smooth or jump behaviour is established, or
    // until the probed interval reaches the configured probability resolution.
    // A hard cap keeps the loop finite when the antecedent CDF underflows.
    const UnsignedInteger maximumProbe = 64;
    for (UnsignedInteger probe = 0; probe < maximumProbe; ++probe)
    {
      evaluatedShift = probeShift;
      try
      {
        lowerOuterValue = function_(Point(1, extremum - evaluatedShift))[0];
        lowerInnerValue = function_(Point(1, extremum - 0.5 * evaluatedShift))[0];
        upperInnerValue = function_(Point(1, extremum + 0.5 * evaluatedShift))[0];
        upperOuterValue = function_(Point(1, extremum + evaluatedShift))[0];
      }
      catch (...)
      {
        OSS oss;
        oss << violation << " The function cannot be evaluated around x=" << extremum << ", so its monotonicity cannot be established there.";
        throw InvalidArgumentException(HERE) << oss.str();
      }
      const Scalar outerDeviation = std::max(std::abs(lowerOuterValue - centerValue), std::abs(upperOuterValue - centerValue));
      const Scalar innerDeviation = std::max(std::abs(lowerInnerValue - centerValue), std::abs(upperInnerValue - centerValue));
      const Scalar roundingTolerance = 4.0 * SpecFunc::Precision * (std::abs(centerValue) + std::max(std::abs(lowerOuterValue), std::abs(upperOuterValue)));
      isDiscontinuous = innerDeviation > 0.75 * outerDeviation + roundingTolerance;
      if (!isDiscontinuous)
      {
        isProbeResolved = true;
        break;
      }
      const Scalar probeProbability = antecedent_.computeCDF(Point(1, extremum + evaluatedShift)) - antecedent_.computeCDF(Point(1, extremum - evaluatedShift));
      if (probeProbability <= delta)
      {
        isProbeResolved = true;
        break;
      }
      const Scalar nextShift = 0.5 * evaluatedShift;
      if (!(extremum - nextShift < extremum) || !(extremum + nextShift > extremum)) break;
      probeShift = nextShift;
    }
    if (isDiscontinuous)
    {
      OSS oss;
      if (isProbeResolved)
        oss << violation << " The discontinuity is located at x=" << extremum << ", where f(" << extremum - evaluatedShift << ")=" << lowerOuterValue << " and f(" << extremum + evaluatedShift << ")=" << upperOuterValue << ": the values do not merge when the abscissa spread shrinks down to CompositeDistribution-ParanoidDelta=" << delta << ", so the function is discontinuous and the image distribution has a gap in its support, which a CompositeDistribution does not represent. Use the four-argument constructor to give the monotonicity intervals explicitly.";
      else
        oss << violation << " The monotonicity check cannot distinguish a smooth extremum from a discontinuity at x=" << extremum << ", where f(" << extremum - evaluatedShift << ")=" << lowerOuterValue << " and f(" << extremum + evaluatedShift << ")=" << upperOuterValue << ": the probes reach the floating-point resolution before the configured probability resolution CompositeDistribution-ParanoidDelta=" << delta << ". Use the four-argument constructor to give the monotonicity intervals explicitly.";
      throw InvalidArgumentException(HERE) << oss.str();
    }
    // The bracket around the extremum makes the finite difference derivative
    // usable at both of its ends, so that the next build locates the zero of the
    // derivative at the extremum itself: the bounds of the partition stay the
    // zeros of the derivative, and no nearly duplicated bound can be created
    splitPoints.add(extremum - shift);
    splitPoints.add(extremum + shift);
    std::sort(splitPoints.begin(), splitPoints.end());
  }
  OSS oss;
  oss << violation << " The paranoid check of the monotonicity of the function did not converge in " << maximumAttempt << " attempts at the resolution CompositeDistribution-ParanoidDelta=" << delta << ": the function has more oscillations, or is less regular, than a CompositeDistribution can represent. Use the four-argument constructor to give the monotonicity intervals explicitly, or set CompositeDistribution-Paranoid to false if the function is known to be nice.";
  throw InvalidArgumentException(HERE) << oss.str();
}

void CompositeDistribution::setFunction(const Function & function)
{
  if (!(function == function_)) setFunctionAndAntecedent(function, antecedent_);
}

Function CompositeDistribution::getFunction() const
{
  return function_;
}

/* Antecedent accessors */
void CompositeDistribution::setAntecedent(const Distribution & antecedent)
{
  if (antecedent != antecedent_) setFunctionAndAntecedent(function_, antecedent);
}

Distribution CompositeDistribution::getAntecedent() const
{
  return antecedent_;
}

/* Solver accessors */
void CompositeDistribution::setSolver(const Solver & solver)
{
  // The partition is made of the zeros of the derivative, located at the
  // resolution CompositeDistribution-SolverEpsilon, and not at the tolerances
  // of the solver: changing the solver does not invalidate it. Rebuilding it
  // would discard a partition given to the four-argument constructor
  solver_ = solver;
}

Solver CompositeDistribution::getSolver() const
{
  return solver_;
}

/* Comparison operator */
Bool CompositeDistribution::operator ==(const CompositeDistribution & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (antecedent_ == other.antecedent_) && (function_ == other.function_);
}

Bool CompositeDistribution::equals(const DistributionImplementation & other) const
{
  const CompositeDistribution* p_other = dynamic_cast<const CompositeDistribution*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String CompositeDistribution::__repr__() const
{
  OSS oss;
  oss << "class=" << CompositeDistribution::GetClassName()
      << " name=" << getName()
      << " function=" << function_
      << " antecedent=" << antecedent_
      << " bounds=" << bounds_
      << " values=" << values_
      << " probabilities=" << probabilities_
      << " increasing=" << increasing_;
  return oss;
}

String CompositeDistribution::__str__(const String & ) const
{
  OSS oss;
  oss << getClassName() << "=f(" << antecedent_.__str__() << ") with f=" << function_.getEvaluation().__str__();
  return oss;
}

/* Virtual constructor */
CompositeDistribution * CompositeDistribution::clone() const
{
  return new CompositeDistribution(*this);
}

/* Get one realization of the distribution */
Point CompositeDistribution::getRealization() const
{
  return function_(antecedent_.getRealization());
}

/* Get the PDF of the distribution */
Scalar CompositeDistribution::computePDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  Scalar pdf = 0.0;
  const Scalar x = point[0];
  Scalar a = bounds_[0];
  Scalar fA = values_[0];
  Scalar b = a;
  Scalar fB = fA;
  const UnsignedInteger size = bounds_.getSize();
  for (UnsignedInteger i = 1; i < size; ++i)
  {
    a = b;
    fA = fB;
    b = bounds_[i];
    fB = values_[i];
    const Bool mustSolve = (increasing_[i - 1] && (fA <= x) && (x <= fB)) || (!increasing_[i - 1] && (fB <= x) && (x <= fA));
    if (mustSolve)
    {
      const Point fInvX(1, solver_.solve(function_, x, a, b, fA, fB));
      const Scalar numerator = antecedent_.computePDF(fInvX);
      if (numerator > 0.0)
      {
        const Matrix gradient(function_.gradient(fInvX));
        if (!(gradient.getNbRows() == 1 && gradient.getNbColumns() == 1)) throw InternalException(HERE) << "Error: the given function has no actual gradient. Consider using finite differences.";
        const Scalar denominator = std::abs(gradient(0, 0));
        if (std::isfinite(denominator) && (denominator != 0.0)) pdf += numerator / denominator;
        LOGDEBUG(OSS() << "i=" << i << ", a=" << a << ", fA=" << fA << ", x=" << x << ", b=" << b << ", fB=" << fB << ", fInvX=" << fInvX << ", numerator=" << numerator << ", denominator=" << denominator << ", pdf=" << pdf);
      }
    }
  } // i
  LOGDEBUG(OSS() << "pdf=" << pdf);
  return pdf;
}


/* Get the CDF of the distribution */
Scalar CompositeDistribution::computeCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  Scalar cdf = 0.0;
  const Scalar x = point[0];
  Scalar a = bounds_[0];
  Scalar fA = values_[0];
  Scalar b = a;
  Scalar fB = fA;
  for (UnsignedInteger i = 1; i < bounds_.getSize(); ++i)
  {
    a = b;
    fA = fB;
    b = bounds_[i];
    fB = values_[i];
    // The contribution of the current segment [a, b] to the probability P(X <= x) where X = f(antecedent) is
    // the probability of X\in f([a,b])\cap X <= x
    // If f is increasing, f([a, b]) = [f(a), f(b)] and the contribution is:
    // 0 if x <= f(a)
    // Fantecedent(b) - Fantecedent(a) if x >= f(b)
    // Fantecedent(t) - Fantecedent(a) if f(a) < x < f(b) where f(t) = x
    if (increasing_[i - 1])
    {
      LOGDEBUG(OSS() << "increasing");
      if (x >= fB)
      {
        cdf += probabilities_[i] - probabilities_[i - 1];
        LOGDEBUG(OSS() << "x >= fB, i=" << i << ", a=" << a << ", fA=" << fA << ", x=" << x << ", b=" << b << ", fB=" << fB << ", cdf=" << cdf);
      }
      else if (x > fA)
      {
        const Point fInvX(1, solver_.solve(function_, x, a, b, fA, fB));
        cdf += antecedent_.computeCDF(fInvX) - probabilities_[i - 1];
        LOGDEBUG(OSS() << "x < fA, i=" << i << ", a=" << a << ", fA=" << fA << ", x=" << x << ", b=" << b << ", fB=" << fB << ", fInvX=" << fInvX << ", cdf=" << cdf);
      }
      LOGDEBUG(OSS() << "x <= fA, no contribution");
    } // increasing
    // If f is decreasing, f([a, b]) = [f(b), f(a)] and the contribution is:
    // 0 if x <= f(b)
    // Fantecedent(b) - Fantecedent(a) if x >= f(a)
    // Fantecedent(b) - Fantecedent(t) if f(b) < x < f(a) where f(t) = x
    else
    {
      LOGDEBUG(OSS() << "decreasing");
      if (x >= fA)
      {
        cdf += probabilities_[i] - probabilities_[i - 1];
        LOGDEBUG(OSS() << "x >= fA, i=" << i << ", a=" << a << ", fA=" << fA << ", x=" << x << ", b=" << b << ", fB=" << fB << ", cdf=" << cdf);
      }
      else if (x > fB)
      {
        const Point fInvX(1, solver_.solve(function_, x, a, b, fA, fB));
        cdf += probabilities_[i] - antecedent_.computeCDF(fInvX);
        LOGDEBUG(OSS() << "x > fB, i=" << i << ", a=" << a << ", fA=" << fA << ", x=" << x << ", b=" << b << ", fB=" << fB << ", fInvX=" << fInvX << ", cdf=" << cdf);
      }
      LOGDEBUG(OSS() << "x <= fB, no contribution");
    } // decreasing
  } // i
  LOGDEBUG(OSS() << "cdf=" << cdf);
  return cdf;
}

/* Get the probability content of an interval */
Scalar CompositeDistribution::computeProbability(const Interval & interval) const
{
  if (interval.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension 1, here dimension=" << interval.getDimension();
  Scalar probability = 0.0;
  const Scalar lo = interval.getLowerBound()[0];
  const Scalar hi = interval.getUpperBound()[0];
  if (hi < lo) return probability;
  Scalar a = bounds_[0];
  Scalar fA = values_[0];
  Scalar b = a;
  Scalar fB = fA;
  const UnsignedInteger size = bounds_.getSize();
  for (UnsignedInteger i = 1; i < size; ++i)
  {
    a = b;
    fA = fB;
    b = bounds_[i];
    fB = values_[i];
    // A constant segment maps all its antecedent mass to the single value fA,
    // which is an atom of the distribution: it is taken into account when the
    // interval contains this value.
    if (fA == fB)
    {
      LOGDEBUG(OSS() << "constant segment, i=" << i << ", a=" << a << ", fA=" << fA << ", x=" << hi << ", b=" << b << ", fB=" << fB);
      if ((lo <= fA) && (fA <= hi)) probability += probabilities_[i] - probabilities_[i - 1];
      continue;
    }
    // The contribution of the current segment [a, b] to the probability
    // P(lo <= f(antecedent) <= hi) where f is monotonic on [a, b].
    // The antecedent mass at an interior partition bound belongs to the
    // segment on its left, so for i > 1 the effective antecedent set is
    // (a, b]: lower bounds use the left-limit CDF CDF(t-) and upper bounds
    // use the right-continuous CDF CDF(t), both clamped to [pA, pB].
    if (increasing_[i - 1])
    {
      // f increasing on [a, b], image = [fA, fB]
      if (hi < fA || lo > fB) continue;
      const Scalar pA = probabilities_[i - 1];
      const Scalar pB = probabilities_[i];
      const Bool discrete = antecedent_.isDiscrete();
      Scalar pLo = pA;
      Scalar pHi = pB;
      if (!(lo <= fA))
      {
        if (lo == fB)
        {
          const Point bPoint(1, b);
          Scalar cdfBLeft = antecedent_.computeCDF(bPoint);
          if (discrete) cdfBLeft -= antecedent_.computePDF(bPoint);
          pLo = std::max(pA, cdfBLeft);
        }
        else
        {
          const Scalar tLo = solver_.solve(function_, lo, a, b, fA, fB);
          const Point tLoPoint(1, tLo);
          Scalar cdfLoLeft = antecedent_.computeCDF(tLoPoint);
          if (discrete) cdfLoLeft -= antecedent_.computePDF(tLoPoint);
          pLo = std::max(pA, cdfLoLeft);
        }
      }
      if (!(hi >= fB))
      {
        const Scalar tHi = solver_.solve(function_, hi, a, b, fA, fB);
        const Point tHiPoint(1, tHi);
        const Scalar cdfHi = antecedent_.computeCDF(tHiPoint);
        pHi = std::max(pA, std::min(pB, cdfHi));
      }
      probability += pHi - pLo;
    } // increasing
    else
    {
      // f decreasing on [a, b], image = [fB, fA]
      if (hi < fB || lo > fA) continue;
      const Scalar pA = probabilities_[i - 1];
      const Scalar pB = probabilities_[i];
      const Bool discrete = antecedent_.isDiscrete();
      Scalar pLo = pB;
      Scalar pHi = pA;
      if (!(lo <= fB))
      {
        const Scalar tLo = solver_.solve(function_, lo, a, b, fA, fB);
        const Point tLoPoint(1, tLo);
        const Scalar cdfLo = antecedent_.computeCDF(tLoPoint);
        pLo = std::max(pA, std::min(pB, cdfLo));
      }
      if (!(hi >= fA))
      {
        if (hi == fB)
        {
          const Point bPoint(1, b);
          Scalar cdfBLeft = antecedent_.computeCDF(bPoint);
          if (discrete) cdfBLeft -= antecedent_.computePDF(bPoint);
          pHi = std::max(pA, cdfBLeft);
        }
        else
        {
          const Scalar tHi = solver_.solve(function_, hi, a, b, fA, fB);
          const Point tHiPoint(1, tHi);
          Scalar cdfHiLeft = antecedent_.computeCDF(tHiPoint);
          if (discrete) cdfHiLeft -= antecedent_.computePDF(tHiPoint);
          pHi = std::max(pA, cdfHiLeft);
        }
      }
      probability += pLo - pHi;
    } // decreasing
  } // i
  return SpecFunc::Clip01(probability);
}

/** Get the product minimum volume interval containing a given probability of the distribution */
Interval CompositeDistribution::computeMinimumVolumeIntervalWithMarginalProbability(const Scalar prob, Scalar & marginalProb) const
{
  return DistributionImplementation::computeUnivariateMinimumVolumeIntervalByOptimization(prob, marginalProb);
}

/** Get the minimum volume level set containing a given probability of the distribution */
LevelSet CompositeDistribution::computeMinimumVolumeLevelSetWithThreshold(const Scalar prob, Scalar & threshold) const
{
  Function minimumVolumeLevelSetFunction(MinimumVolumeLevelSetEvaluation(clone()).clone());
  minimumVolumeLevelSetFunction.setGradient(MinimumVolumeLevelSetGradient(clone()).clone());
  // As we are in 1D and as the function defining the composite distribution can have complex variations,
  // we use an improved sampling method to compute the quantile of the -logPDF(X) distribution
  const UnsignedInteger size = SpecFunc::NextPowerOfTwo(ResourceMap::GetAsUnsignedInteger("Distribution-MinimumVolumeLevelSetSamplingSize"));
  const Point q(SobolSequence(1).generate(size).getImplementation()->getData());
  const Sample sampleAntecedent(antecedent_.computeQuantile(q));
  const Sample minusLogPDFSample(computeLogPDF(function_(sampleAntecedent)) * Point(1, -1.0));
  const Scalar minusLogPDFThreshold = minusLogPDFSample.computeQuantile(prob)[0];
  threshold = std::exp(-minusLogPDFThreshold);

  return LevelSet(minimumVolumeLevelSetFunction, LessOrEqual(), minusLogPDFThreshold);
}

/* Get the PDF singularities inside of the range - 1D only */
Point CompositeDistribution::getSingularities() const
{
  // The singularities are at the images of the points where the monotonicity
  // of g changes, ie at interior values where the increasing flag differs
  // from the previous segment, or where the derivative is zero (stationary
  // points). Points which are not critical (eg refinement points inside a
  // monotonic region of the explicit partition with nonzero derivative) are
  // excluded.
  const UnsignedInteger size = values_.getSize();
  if (size <= 2) return Point(0);
  Point singularities;
  for (UnsignedInteger i = 1; i < size - 1; ++i)
  {
    Bool isDirectionChange = (increasing_[i - 1] != increasing_[i]);
    Bool isStationary = false;
    try
    {
      const Point bound(1, bounds_[i]);
      const Matrix gradient = function_.gradient(bound);
      if (gradient.getNbRows() == 1 && gradient.getNbColumns() == 1)
      {
        const Scalar deriv = gradient(0, 0);
        if (std::abs(deriv) < SpecFunc::ScalarEpsilon) isStationary = true;
      }
    }
    catch (...)
    {
      // If gradient cannot be computed, fall back to direction change only
    }
    if (isDirectionChange || isStationary) singularities.add(values_[i]);
  }
  std::sort(singularities.begin(), singularities.end());
  return Point(singularities.begin(), singularities.end());
}

/* Parameters value and description accessor */
CompositeDistribution::PointWithDescriptionCollection CompositeDistribution::getParametersCollection() const
{
  return antecedent_.getParametersCollection();
}

void CompositeDistribution::setParametersCollection(const PointCollection & parametersCollection)
{
  // The antecedent is modified on a copy, so that a rejected partition leaves
  // the previous distribution usable
  Distribution candidateAntecedent(antecedent_);
  candidateAntecedent.setParametersCollection(parametersCollection);
  setFunctionAndAntecedent(function_, candidateAntecedent);
}

/* Parameters value accessor */
Point CompositeDistribution::getParameter() const
{
  return antecedent_.getParameter();
}

void CompositeDistribution::setParameter(const Point & parameter)
{
  // The antecedent is modified on a copy, so that a rejected partition leaves
  // the previous distribution usable
  Distribution candidateAntecedent(antecedent_);
  candidateAntecedent.setParameter(parameter);
  setFunctionAndAntecedent(function_, candidateAntecedent);
}

/* Parameters description accessor */
Description CompositeDistribution::getParameterDescription() const
{
  return antecedent_.getParameterDescription();
}

/* Tell if the distribution is continuous */
Bool CompositeDistribution::isContinuous() const
{
  return antecedent_.isContinuous();
}

/* Tell if the distribution is integer valued */
Bool CompositeDistribution::isDiscrete() const
{
  return antecedent_.isDiscrete();
}

// Structure used to compute shifted moments
class CompositeDistributionShiftedMomentEvaluation : public EvaluationImplementation
{
public:
  CompositeDistributionShiftedMomentEvaluation(const UnsignedInteger n,
      const Scalar shift,
      const Distribution & antecedent,
      const Function & function)
    : EvaluationImplementation()
    , n_(n)
    , shift_(shift)
    , antecedent_(antecedent)
    , function_(function)
  {}

  CompositeDistributionShiftedMomentEvaluation * clone() const override
  {
    return new CompositeDistributionShiftedMomentEvaluation(*this);
  }

  Point operator()(const Point & point) const override
  {
    const Scalar y = function_(point)[0];
    const Scalar power = std::pow(y - shift_, static_cast<Scalar>(n_));
    const Scalar pdf = antecedent_.computePDF(point);
    const Scalar value = power * pdf;
    return Point(1, value);
  };

  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }
  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }
private:
  UnsignedInteger n_ = 0;
  Scalar shift_ = 0.0;
  Distribution antecedent_;
  Function function_;
};


/* Compute the shifted moments of the distribution */
Point CompositeDistribution::computeShiftedMomentContinuous(const UnsignedInteger n,
    const Point & shift) const
{
  if (shift.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the shift dimension must match the distribution dimension.";
  if (n == 0) return Point(1, 1.0);
  Point moment(1);
  // For each component
  GaussKronrod algo;
  const Function integrand(new CompositeDistributionShiftedMomentEvaluation(n, shift[0], antecedent_, function_));
  const Scalar a = antecedent_.getRange().getLowerBound()[0];
  const Scalar b = antecedent_.getRange().getUpperBound()[0];
  moment[0] = algo.integrate(integrand, Interval(a, b))[0];
  return moment;
}

/* Method save() stores the object through the StorageManager */
void CompositeDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "function_", function_ );
  adv.saveAttribute( "antecedent_", antecedent_ );
  adv.saveAttribute( "bounds_", bounds_ );
  adv.saveAttribute( "values_", values_ );
  adv.saveAttribute( "probabilities_", probabilities_ );
  adv.saveAttribute( "increasing_", increasing_ );
  adv.saveAttribute( "solver_", solver_ );
}

/* Method load() reloads the object from the StorageManager */
void CompositeDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "function_", function_ );
  adv.loadAttribute( "antecedent_", antecedent_ );
  adv.loadAttribute( "bounds_", bounds_ );
  adv.loadAttribute( "values_", values_ );
  adv.loadAttribute( "probabilities_", probabilities_ );
  adv.loadAttribute( "solver_", solver_ );
  // The partition is part of the saved state: rebuilding it would discard a
  // partition given to the four-argument constructor, and would move the bounds
  // of an automatic partition to the numerical range of the antecedent, which
  // is not where they were when the distribution was saved
  if (adv.hasAttribute("increasing_"))
    adv.loadAttribute( "increasing_", increasing_ );
  else
    update();
}


END_NAMESPACE_OPENTURNS
