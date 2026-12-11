//                                               -*- C++ -*-
/**
 *  @brief Maximum likelihood estimation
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
#include <iomanip>
#include <fstream>
#include "openturns/MaximumLikelihoodFactory.hxx"
#include "openturns/Description.hxx"
#include "openturns/Exception.hxx"
#include "openturns/OTconfig.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/TNC.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Matrix.hxx"
#include "openturns/EvaluationImplementation.hxx"
#include "openturns/GradientImplementation.hxx"
#include "openturns/Normal.hxx"
#include "openturns/BootstrapExperiment.hxx"
#include "openturns/KernelSmoothing.hxx"
#include "openturns/Cobyla.hxx"
#include "openturns/ComposedFunction.hxx"
#include "openturns/MultiStart.hxx"
#include "openturns/LowDiscrepancyExperiment.hxx"
#include "openturns/SobolSequence.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/Interval.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MaximumLikelihoodFactory)

static const Factory<MaximumLikelihoodFactory> Factory_MaximumLikelihoodFactory;

/* Default constructor */
MaximumLikelihoodFactory::MaximumLikelihoodFactory()
  : DistributionFactoryImplementation()
{
  configureFallbackFromResourceMap();
}

/* Parameters constructor */
MaximumLikelihoodFactory::MaximumLikelihoodFactory(const Distribution & distribution)
  : DistributionFactoryImplementation()
  , distribution_(distribution)
{
  // Initialize optimization solver parameter using the ResourceMap
  String solverName(ResourceMap::GetAsString("MaximumLikelihoodFactory-DefaultOptimizationAlgorithm"));
  solver_ = OptimizationAlgorithm::GetByName(solverName);
  if (solverName == "TNC")
    solver_.setCheckStatus(false);
  solver_.setMaximumCallsNumber(ResourceMap::GetAsUnsignedInteger("MaximumLikelihoodFactory-MaximumCallsNumber"));
  solver_.setMaximumAbsoluteError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumAbsoluteError"));
  solver_.setMaximumRelativeError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumRelativeError"));
  solver_.setMaximumResidualError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumObjectiveError"));
  solver_.setMaximumConstraintError(ResourceMap::GetAsScalar("MaximumLikelihoodFactory-MaximumConstraintError"));
  configureFallbackFromResourceMap();
}

/* Configure the fallback policy of the optimization from the ResourceMap */
void MaximumLikelihoodFactory::configureFallbackFromResourceMap()
{
  useMultiStart_ = ResourceMap::GetAsBool("MaximumLikelihoodFactory-DefaultUseMultiStart");
  multiStartNbPoints_ = ResourceMap::GetAsUnsignedInteger("MaximumLikelihoodFactory-DefaultMultiStartNbPoints");
  if (! (multiStartNbPoints_ > 1))
    throw InvalidArgumentException(HERE) << "Error: expected a MaximumLikelihoodFactory-DefaultMultiStartNbPoints value strictly greater than 1, got " << multiStartNbPoints_;
}

/* Virtual constructor */
MaximumLikelihoodFactory * MaximumLikelihoodFactory::clone() const
{
  return new MaximumLikelihoodFactory(*this);
}

/* String converter */
String MaximumLikelihoodFactory::__repr__() const
{
  OSS oss(true);
  oss << "class=" << this->getClassName()
      << " distribution=" << distribution_
      << " solver=" << solver_
      << " useMultiStart=" << useMultiStart_
      << " multiStartNbPoints=" << multiStartNbPoints_;
  return oss;
}

/* String converter */
String MaximumLikelihoodFactory::__str__(const String & ) const
{
  return this->getClassName();
}

namespace
{
/* Map a coordinate of the unit cube to the coordinate of the optimization box.
 *
 * The form lower + (upper - lower) * t does not return the upper bound exactly
 * when the two bounds differ by orders of magnitude: for example, with
 * [-1e16, -1] the width rounds to 1e16 and t = 1 gives 0, outside the box. The
 * convex combination below returns both bounds exactly, which the objective,
 * the constraint and the reconstruction share, and cannot overflow for finite
 * bounds. The caller has rejected the boxes whose width is not representable,
 * so the width itself is only used by the gradient, where it is finite. */
Scalar parameterCoordinateFromUnitCube(const Scalar lowerBound,
                                       const Scalar upperBound,
                                       const Scalar coordinate)
{
  return (1.0 - coordinate) * lowerBound + coordinate * upperBound;
}
}

class LogLikelihoodEvaluation : public EvaluationImplementation
{
public:
  LogLikelihoodEvaluation(const Sample & sample,
                          const Distribution & distribution,
                          const Point & knownParameterValues,
                          const Indices & knownParameterIndices,
                          const Point & normalizedWeights = Point(),
                          const Point & affineLowerBound = Point(),
                          const Point & affineUpperBound = Point())
    : EvaluationImplementation()
    , sample_(sample)
    , distribution_(distribution)
    , knownParameterValues_(knownParameterValues)
    , knownParameterIndices_(knownParameterIndices)
    , normalizedWeights_(normalizedWeights)
    , affineLowerBound_(affineLowerBound)
    , affineUpperBound_(affineUpperBound)
  {
    // build the unknown indices
    const UnsignedInteger effectiveParameterSize = distribution.getParameter().getSize();
    for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
    {
      if (!knownParameterIndices_.contains(j))
        unknownParameterIndices_.add(j);
    }
  }

  LogLikelihoodEvaluation * clone() const override
  {
    return new LogLikelihoodEvaluation(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return unknownParameterIndices_.getSize();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Description getInputDescription() const override
  {
    return Description::BuildDefault(getInputDimension(), "theta");
  }

  Description getOutputDescription() const override
  {
    return Description(1, "lh");
  }

  Description getDescription() const override
  {
    Description description(getInputDescription());
    description.add(getOutputDescription());
    return description;
  }

  /* The parameter vector of the family built from an optimization parameter:
   * the unknown entries come from the optimization variable, through the affine
   * map when the optimization is done on the unit cube, and the known entries
   * are restored. */
  Point parameterFromOptimization(const Point & parameter) const
  {
    Distribution distribution(distribution_);
    Point effectiveParameter(distribution.getParameter());
    // set unknown values, through the affine map when the optimization is done
    // on the unit cube: theta_j = lower_j + (upper_j - lower_j) * t_j, so that
    // the solver sees a cube of side one on every coordinate
    const UnsignedInteger unknownParameterSize = unknownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
    {
      const UnsignedInteger index = unknownParameterIndices_[j];
      if (affineLowerBound_.getDimension() == 0)
        effectiveParameter[index] = parameter[j];
      else
        effectiveParameter[index] = parameterCoordinateFromUnitCube(
          affineLowerBound_[index], affineUpperBound_[index], parameter[j]);
    }
    // set known values
    const UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
    {
      effectiveParameter[knownParameterIndices_[j]] = knownParameterValues_[j];
    }
    return effectiveParameter;
  }

  /* True when the optimization parameter is admissible for the family and the
   * log likelihood of the sample is finite there. The value of the objective
   * cannot be used for this test: it is clamped to a finite floor so that the
   * solver can compare inadmissible points, and a finite log likelihood of a
   * valid parameter can be far below that floor. */
  Bool isUsableParameter(const Point & parameter) const
  {
    const Point effectiveParameter(parameterFromOptimization(parameter));
    for (UnsignedInteger j = 0; j < effectiveParameter.getSize(); ++ j)
      if (!std::isfinite(effectiveParameter[j]))
        return false;
    Distribution distribution(distribution_);
    try
    {
      distribution.setParameter(effectiveParameter);
    }
    // A family which rejects a parameter vector raises, and the kind of the
    // exception is not part of its contract: the C++ families raise an
    // InvalidArgumentException, a Python family rethrows the exception of its
    // setParameter method as an InternalException, so the whole hierarchy is
    // treated as "this vector is not admissible". The exceptions of the
    // standard library, such as std::bad_alloc, are not Exception and still
    // propagate.
    catch (const Exception &)
    {
      return false;
    }
    const Sample logPdf(distribution.computeLogPDF(sample_));
    const UnsignedInteger size = sample_.getSize();
    for (UnsignedInteger i = 0; i < size; ++ i)
    {
      // An observation with a zero weight is removed from the objective, so its
      // log PDF has no effect on the admissibility of the parameter.
      if (normalizedWeights_.getSize() != 0 && normalizedWeights_[i] == 0.0)
        continue;
      if (!std::isfinite(logPdf[i][0]))
        return false;
    }
    return true;
  }

  Point operator() (const Point & parameter) const override
  {
    Scalar result = 0.0;
    // Define conditioned distribution
    Distribution distribution(distribution_);
    const Point effectiveParameter(parameterFromOptimization(parameter));
    try
    {
      distribution.setParameter(effectiveParameter);
    }
    // Any exception raised while setting the parameter penalizes the trial
    // point and the optimizer keeps exploring: the C++ families raise an
    // InvalidArgumentException, a Python family rethrows the exception of its
    // setParameter method as an InternalException, and the objective cannot
    // tell a deliberate rejection from another failure of that method. The
    // admissibility of the returned optimum is decided separately by
    // isUsableParameter, on the reconstructed parameter and on the finite log
    // likelihood of the sample, so the penalty only guides the optimization.
    catch (const Exception &)
    {
      return {-SpecFunc::LogMaxScalar};
    }
    // Take into account the mean over sample
    // Parallelization (evaluation over a sample) is handled by distribution_
    const Sample logPdf(distribution.computeLogPDF(sample_));
    if (normalizedWeights_.getSize() == 0)
    {
      result = logPdf.computeMean()[0];
    }
    else
    {
      // Normalized weights sum to 1, so this is the weighted mean of the log
      // PDF and has the same scale as the unweighted objective. A zero weight
      // removes its observation from the objective exactly as it removes it
      // from the gradient: a point outside the support of the current
      // distribution has an infinite log PDF, and the product 0 * (-inf) is
      // nan, which would turn the objective into a constant penalty and leave
      // the optimizer unable to move.
      const UnsignedInteger size = sample_.getSize();
      for (UnsignedInteger i = 0; i < size; ++ i)
      {
        const Scalar weight = normalizedWeights_[i];
        if (weight == 0.0) continue;
        result += weight * logPdf[i][0];
      }
    }
    result = std::max(-SpecFunc::LogMaxScalar, result);
    return {result};
  }

private:
  Sample sample_;
  Distribution distribution_;
  Point knownParameterValues_;
  Indices knownParameterIndices_;
  Indices unknownParameterIndices_;
  Point normalizedWeights_;
  // Empty when the optimization works in the parameter space of the family; a
  // point of the parameter dimension of the family when it works on the unit
  // cube, and then the affine map is applied to the entries of the parameter
  // vector which are not known
  Point affineLowerBound_;
  Point affineUpperBound_;
};

class LogLikelihoodGradient : public GradientImplementation
{
public:
  LogLikelihoodGradient(const Sample & sample,
                        const Distribution & distribution,
                        const Point & knownParameterValues,
                        const Indices & knownParameterIndices,
                        const Point & normalizedWeights = Point(),
                        const Point & affineLowerBound = Point(),
                        const Point & affineUpperBound = Point())
    : GradientImplementation()
    , sample_(sample)
    , distribution_(distribution)
    , knownParameterValues_(knownParameterValues)
    , knownParameterIndices_(knownParameterIndices)
    , normalizedWeights_(normalizedWeights)
    , affineLowerBound_(affineLowerBound)
    , affineUpperBound_(affineUpperBound)
  {
    // build the unknown indices
    const UnsignedInteger effectiveParameterSize = distribution.getParameter().getSize();
    for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
    {
      if (!knownParameterIndices_.contains(j))
        unknownParameterIndices_.add(j);
    }
  }

  LogLikelihoodGradient * clone() const override
  {
    return new LogLikelihoodGradient(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return unknownParameterIndices_.getSize();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Matrix gradient(const Point & parameter) const override
  {
    // Define conditioned distribution
    Distribution distribution(distribution_);
    Point effectiveParameter(distribution.getParameter());
    // set unknown values, through the affine map when the optimization is done
    // on the unit cube
    UnsignedInteger unknownParameterSize = unknownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
    {
      const UnsignedInteger index = unknownParameterIndices_[j];
      if (affineLowerBound_.getDimension() == 0)
        effectiveParameter[index] = parameter[j];
      else
        effectiveParameter[index] = parameterCoordinateFromUnitCube(
          affineLowerBound_[index], affineUpperBound_[index], parameter[j]);
    }
    // set known values
    UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
    for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
    {
      effectiveParameter[knownParameterIndices_[j]] = knownParameterValues_[j];
    }
    // provisional result
    MatrixImplementation result(getInputDimension(), 1);
    try
    {
      distribution.setParameter(effectiveParameter);
    }
    // Same rule as the objective: any exception raised while setting the
    // parameter is a rejection, and the gradient of that point is the zero
    // matrix already prepared.
    catch (const Exception &)
    {
      return result;
    }

    // Evaluate the gradient
    const Sample logPdfGradientSample(distribution.computeLogPDFGradient(sample_).getMarginal(unknownParameterIndices_));
    Point logPdfGradient;
    if (normalizedWeights_.getSize() == 0)
    {
      logPdfGradient = logPdfGradientSample.computeMean();
    }
    else
    {
      logPdfGradient = Point(unknownParameterSize);
      const UnsignedInteger size = sample_.getSize();
      for (UnsignedInteger i = 0; i < size; ++ i)
      {
        const Scalar weight = normalizedWeights_[i];
        if (weight == 0.0) continue;
        for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
          logPdfGradient[j] += weight * logPdfGradientSample[i][j];
      }
    }

    // The gradient of the objective with respect to the unit cube coordinate is
    // the gradient with respect to the parameter multiplied by the width of the
    // box on that coordinate, by the chain rule of theta_j = lower_j + width_j
    // * t_j
    if (affineLowerBound_.getDimension() != 0)
      for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
        logPdfGradient[j] *= affineUpperBound_[unknownParameterIndices_[j]]
          - affineLowerBound_[unknownParameterIndices_[j]];

    // The finite check is done on the gradient the solver receives, that is
    // after the scaling: a finite derivative in the parameter space can still
    // overflow once multiplied by the width of a very wide box, and an infinite
    // gradient is no more usable than an infinite objective, so the zero matrix
    // fallback applies to it too.
    for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
      if (!std::isfinite(logPdfGradient[j]))
        return result;

    result = MatrixImplementation(getInputDimension(), 1, logPdfGradient);
    return result;
  }

private:
  Sample sample_;
  Distribution distribution_;
  Point knownParameterValues_;
  Indices knownParameterIndices_;
  Indices unknownParameterIndices_;
  Point normalizedWeights_;
  Point affineLowerBound_;
  Point affineUpperBound_;
};

namespace
{
/* Normalize the weights of a weighted maximum likelihood estimation, with the
 * same validation as the public weighted path: the negated form rejects nan as
 * well as negative values, and the finiteness test rejects infinity, because an
 * infinite weight gives nan weights after the normalization.
 *
 * The sum is accumulated after dividing every weight by the largest one, so
 * that a finite vector such as [1e308, 1e308], which is proportional to [1, 1],
 * does not overflow: an overflow would reject weights which are perfectly
 * representable, and the normalized result is the same. */
Point normalizeLikelihoodWeights(const Point & weights, const UnsignedInteger size)
{
  if (weights.getSize() != size)
    throw InvalidArgumentException(HERE) << "Error: the weights size " << weights.getSize()
      << " must match the sample size " << size;
  Scalar maximumWeight = 0.0;
  for (UnsignedInteger i = 0; i < weights.getSize(); ++ i)
  {
    const Scalar weight = weights[i];
    if (! (weight >= 0.0) || ! std::isfinite(weight))
      throw InvalidArgumentException(HERE) << "Error: expected a finite nonnegative weight"
        << " at index " << i << ", got " << weight;
    maximumWeight = std::max(maximumWeight, weight);
  }
  // The maximum of a nonnegative vector is zero exactly when every weight is
  // zero, which is also the only case where the normalized weights are
  // undefined.
  if (! (maximumWeight > 0.0))
    throw InvalidArgumentException(HERE) << "Error: expected at least one strictly positive"
      << " weight, all the weights are zero";
  Scalar totalWeight = 0.0;
  for (UnsignedInteger i = 0; i < weights.getSize(); ++ i)
    totalWeight += weights[i] / maximumWeight;
  // Normalize once, so the objective is the weighted mean of the log PDF and has
  // the same scale as the unweighted one.
  Point normalizedWeights(weights.getSize());
  for (UnsignedInteger i = 0; i < weights.getSize(); ++ i)
  {
    const Scalar normalizedWeight = (weights[i] / maximumWeight) / totalWeight;
    // A strictly positive weight can underflow to zero when the weights span
    // more than the exponent range, for example [1e308, 1e-100]. The row filter
    // of the fit reads a zero normalized weight as a zero input weight and
    // removes the row from the objective and from the usability check, where the
    // caller asked for it to be weighed and checked. The smallest positive
    // normal keeps the row with a weight which is negligible in the objective.
    normalizedWeights[i] = (weights[i] > 0.0 && ! (normalizedWeight > 0.0))
      ? std::numeric_limits<Scalar>::min() : normalizedWeight;
  }
  return normalizedWeights;
}

/* Write in the output arguments the observations whose weight is positive,
 * when at least one weight is zero. The distribution is never evaluated on a
 * zero weight row: the row is removed from the objective, the gradient and the
 * usability check, so a distribution whose computeLogPDF rejects a point
 * outside its support cannot make the fit fail on a point the caller excluded.
 * The weights are left unnormalized: removing zeros does not change their sum.
 * The function returns false, leaving the outputs untouched, when no row has to
 * be removed, so that the common path does not copy the sample. */
Bool filterZeroWeightRows(const Sample & sample, const Point & weights,
                          Sample & positiveWeightSampleOut,
                          Point & positiveWeightWeightsOut)
{
  Bool hasZeroWeight = false;
  for (UnsignedInteger i = 0; i < weights.getSize(); ++ i)
    if (weights[i] == 0.0)
    {
      hasZeroWeight = true;
      break;
    }
  if (!hasZeroWeight)
    return false;
  positiveWeightSampleOut = Sample(0, sample.getDimension());
  positiveWeightWeightsOut = Point(0);
  for (UnsignedInteger i = 0; i < weights.getSize(); ++ i)
    if (weights[i] != 0.0)
    {
      positiveWeightSampleOut.add(sample[i]);
      positiveWeightWeightsOut.add(weights[i]);
    }
  return true;
}

/* Check that a box can be normalized to the unit cube: it must be closed and of
 * the parameter dimension of the family, every coordinate must have a finite
 * bound strictly smaller than its upper bound, and the width of the coordinate
 * must be representable. A finite width is what the affine map, its gradient
 * and the inverse map of the warm start divide or multiply by: the interval
 * [-1e308, 1e308] has finite bounds but an infinite width, so no affine map of
 * its unit cube can be evaluated. The finiteness of a bound of an Interval is
 * given by its flags, never by std::isfinite, so the flags are what is checked
 * here. */
void checkUnitCubeBox(const Interval & box, const UnsignedInteger parameterDimension)
{
  if (box.getDimension() != parameterDimension)
    throw InvalidArgumentException(HERE) << "Error: the optimization box has dimension"
      << " " << box.getDimension() << ", the parameter dimension of the distribution"
      << " is " << parameterDimension;
  const Interval::BoolCollection finiteLowerBound(box.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(box.getFiniteUpperBound());
  const Point lowerBound(box.getLowerBound());
  const Point upperBound(box.getUpperBound());
  for (UnsignedInteger j = 0; j < parameterDimension; ++ j)
  {
    if (! finiteLowerBound[j] || ! finiteUpperBound[j] || ! (lowerBound[j] < upperBound[j]))
      throw InvalidArgumentException(HERE) << "Error: the optimization box must be closed"
        << " on the coordinate " << j << ", got lower bound " << lowerBound[j]
        << " (finite " << finiteLowerBound[j] << ") and upper bound " << upperBound[j]
        << " (finite " << finiteUpperBound[j] << ")";
    if (! std::isfinite(upperBound[j] - lowerBound[j]))
      throw InvalidArgumentException(HERE) << "Error: the width of the optimization box"
        << " on the coordinate " << j << " is not representable, got lower bound "
        << lowerBound[j] << " and upper bound " << upperBound[j];
  }
}

/* The unit cube of the given dimension, closed on every coordinate, so that a
 * derivative free solver applies its inequality constraints of the box. */
Interval buildUnitCube(const UnsignedInteger dimension)
{
  return Interval(Point(dimension), Point(dimension, 1.0),
                  Interval::BoolCollection(dimension, 1),
                  Interval::BoolCollection(dimension, 1));
}

/* The parameter space coordinate of the optimization variable at the given
 * position, i.e. the position-th coordinate of the parameter vector which is not
 * known. The caller guarantees that the position is smaller than the number of
 * unknowns, otherwise there is no such coordinate and the loop does not
 * terminate. */
UnsignedInteger unknownCoordinate(const Indices & knownParameterIndices,
                                  const UnsignedInteger position)
{
  UnsignedInteger coordinate = 0;
  UnsignedInteger found = 0;
  for (;;)
  {
    // A known coordinate is not part of the optimization variable, so it is
    // skipped before the position of the next unknown coordinate is counted.
    while (knownParameterIndices.contains(coordinate))
      ++ coordinate;
    if (found == position)
      break;
    ++ found;
    ++ coordinate;
  }
  return coordinate;
}

/* The unknown entries of the current parameter of the distribution, in the
 * order of the optimization variable. */
Point currentUnknownParameter(const Distribution & distribution,
                              const Indices & knownParameterIndices)
{
  const UnsignedInteger effectiveParameterSize = distribution.getParameterDimension();
  const Point effectiveParameter(distribution.getParameter());
  Point currentParameter;
  for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
    if (! knownParameterIndices.contains(j))
      currentParameter.add(effectiveParameter[j]);
  return currentParameter;
}

/* Map the current parameter of the family into the unit cube coordinate space,
 * clamping to the cube the entries which the last fit left outside of the box,
 * with a warning: a parameter outside of the box is a configuration error on
 * the box, not a condition the solver can handle. */
Point warmPointInUnitCube(const Indices & knownParameterIndices,
                          const Interval & affineBounds,
                          const Point & currentParameter)
{
  const Point lowerBound(affineBounds.getLowerBound());
  const Point upperBound(affineBounds.getUpperBound());
  const UnsignedInteger unknownParameterSize = currentParameter.getSize();
  Point warmPoint(unknownParameterSize);
  for (UnsignedInteger j = 0; j < unknownParameterSize; ++ j)
  {
    const UnsignedInteger index = unknownCoordinate(knownParameterIndices, j);
    const Scalar width = upperBound[index] - lowerBound[index];
    Scalar coordinate = (currentParameter[j] - lowerBound[index]) / width;
    if (! (coordinate >= 0.0) || ! (coordinate <= 1.0))
    {
      LOGWARN(OSS() << "The current parameter " << currentParameter[j] << " of coordinate"
        << " " << index << " is outside of the optimization box [" << lowerBound[index]
        << ", " << upperBound[index] << "], starting the optimization at the closest"
        << " end of the unit cube");
      coordinate = (coordinate < 0.0) ? 0.0 : 1.0;
    }
    warmPoint[j] = coordinate;
  }
  return warmPoint;
}

/* Map an optimum found in the unit cube coordinate space back into the parameter
 * space of the family. The entries which are known are left at zero, and are
 * overwritten by the caller. */
Point parameterFromUnitCube(const Indices & knownParameterIndices,
                            const Interval & affineBounds,
                            const Point & cubeParameter)
{
  const Point lowerBound(affineBounds.getLowerBound());
  const Point upperBound(affineBounds.getUpperBound());
  const UnsignedInteger parameterDimension = affineBounds.getDimension();
  Point parameter(parameterDimension);
  UnsignedInteger position = 0;
  for (UnsignedInteger j = 0; j < parameterDimension; ++ j)
  {
    if (knownParameterIndices.contains(j))
      continue;
    parameter[j] = parameterCoordinateFromUnitCube(lowerBound[j], upperBound[j],
                                                   cubeParameter[position]);
    ++ position;
  }
  return parameter;
}

/* The affine map from the unit cube of an explicit optimization box to the
 * compact vector of the unknown parameters of the family. The solver of a box
 * constrained estimation works on the cube, while the inequality constraint of
 * the factory is expressed in the parameter space: the constraint is composed
 * with this map so that the solver evaluates it on the cube coordinates. */
class UnitCubeToUnknownParameter : public EvaluationImplementation
{
public:
  UnitCubeToUnknownParameter(const Indices & knownParameterIndices,
                             const Point & affineLowerBound,
                             const Point & affineUpperBound)
    : EvaluationImplementation()
    , knownParameterIndices_(knownParameterIndices)
    , affineLowerBound_(affineLowerBound)
    , affineUpperBound_(affineUpperBound)
  {
    // Nothing to do
  }

  UnitCubeToUnknownParameter * clone() const override
  {
    return new UnitCubeToUnknownParameter(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return affineLowerBound_.getSize() - knownParameterIndices_.getSize();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return getInputDimension();
  }

  Point operator() (const Point & cubeParameter) const override
  {
    Point parameter(getOutputDimension());
    UnsignedInteger position = 0;
    for (UnsignedInteger j = 0; j < affineLowerBound_.getSize(); ++ j)
    {
      if (knownParameterIndices_.contains(j))
        continue;
      parameter[position] = parameterCoordinateFromUnitCube(affineLowerBound_[j],
        affineUpperBound_[j], cubeParameter[position]);
      ++ position;
    }
    return parameter;
  }

private:
  Indices knownParameterIndices_;
  Point affineLowerBound_;
  Point affineUpperBound_;
};

/* The log likelihood problem of an attempt, with the evaluation it is built
 * from: the evaluation tells whether the optimum is a usable parameter, which
 * the value of the objective cannot do since it is clamped for the solver. */
struct LogLikelihoodProblem
{
  OptimizationProblem problem;
  LogLikelihoodEvaluation evaluation;
};

/* Build the log likelihood maximization problem of a sample, weighted or not.
 * A fresh evaluation and gradient are built for each attempt, so that the
 * evaluation counter of the objective of the fallback starts at zero and its
 * budget is its own. A non empty affine box makes the optimization work on the
 * unit cube of that box, and replaces the configured optimization bounds. */
LogLikelihoodProblem buildLogLikelihoodProblem(const Sample & sample,
                                               const Distribution & distribution,
                                               const Point & knownParameterValues,
                                               const Indices & knownParameterIndices,
                                               const Point & normalizedWeights,
                                               const Interval & optimizationBounds,
                                               const Function & optimizationInequalityConstraint,
                                               const Interval & affineBounds = Interval())
{
  const Bool useUnitCube = (affineBounds.getDimension() != 0);
  const Point affineLowerBound(useUnitCube ? Point(affineBounds.getLowerBound()) : Point());
  const Point affineUpperBound(useUnitCube ? Point(affineBounds.getUpperBound()) : Point());
  const Interval effectiveBounds(useUnitCube
    ? buildUnitCube(distribution.getParameterDimension() - knownParameterIndices.getSize())
    : optimizationBounds);
  LogLikelihoodEvaluation evaluation(sample, distribution, knownParameterValues,
                                     knownParameterIndices, normalizedWeights,
                                     affineLowerBound, affineUpperBound);
  Function logLikelihood(evaluation.clone());
  LogLikelihoodGradient gradientWrapper(sample, distribution, knownParameterValues,
                                        knownParameterIndices, normalizedWeights,
                                        affineLowerBound, affineUpperBound);
  logLikelihood.setGradient(gradientWrapper.clone());
  OptimizationProblem problem(logLikelihood);
  problem.setMinimization(false);
  problem.setBounds(effectiveBounds);
  // The inequality constraint of the factory is expressed in the space of the
  // unknown parameters, as the configured bounds are; in the unit cube mode the
  // solver sees the cube coordinates, so the constraint is composed with the
  // affine map of the box. An empty constraint is forwarded as is.
  if (useUnitCube && optimizationInequalityConstraint.getInputDimension() != 0)
  {
    const Function mapFromCube(UnitCubeToUnknownParameter(knownParameterIndices,
                                                          affineLowerBound,
                                                          affineUpperBound).clone());
    problem.setInequalityConstraint(Function(ComposedFunction(optimizationInequalityConstraint,
                                                              mapFromCube)));
  }
  else
    problem.setInequalityConstraint(optimizationInequalityConstraint);
  return {problem, evaluation};
}

/* Build the starting points of the MultiStart fallback of an optimization, in
 * startingPointsOut. A closed box is needed: a coordinate open on either side
 * has no finite range to sample, and a coordinate whose bounds are equal has no
 * volume to explore. The bound values of an Interval are always finite numbers,
 * the finiteness of the bound itself is given by its flags, never by
 * std::isfinite, so the flags are what is checked here. The function returns
 * false when the box is not usable. */
Bool buildMultiStartStartingPoints(const Interval & bounds,
                                   const UnsignedInteger dimension,
                                   const UnsignedInteger nbPoints,
                                   const Point & warmStartingPoint,
                                   Sample & startingPointsOut)
{
  const Point lowerBound(bounds.getLowerBound());
  const Point upperBound(bounds.getUpperBound());
  const Interval::BoolCollection finiteLowerBound(bounds.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(bounds.getFiniteUpperBound());
  for (UnsignedInteger j = 0; j < dimension; ++ j)
  {
    if (! finiteLowerBound[j] || ! finiteUpperBound[j] || ! (lowerBound[j] < upperBound[j]))
      return false;
  }
  // The box distribution, with independent uniform marginals, so that the low
  // discrepancy points fill the whole box.
  JointDistribution::DistributionCollection marginals;
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    marginals.add(Uniform(lowerBound[j], upperBound[j]));
  const JointDistribution boxDistribution(marginals);
  const Distribution box = boxDistribution;
  // MultiStart requires every starting point to belong to the optimization
  // bounds, so the warm starting point is kept only when it is inside the box,
  // and the low discrepancy sample is one point shorter.
  const Bool warmInsideBox = bounds.contains(warmStartingPoint);
  const UnsignedInteger nbLdpPoints = nbPoints - (warmInsideBox ? 1 : 0);
  // The multi digit scrambling of the Sobol sequence is a deterministic
  // congruential map, driven by the SobolSequence-MultidigitMultiplier
  // ResourceMap key and not by the RandomGenerator class, so the same dimension
  // and the same box always give the same starting points. The randomize flag
  // of the experiment would add a random cyclic shift of the points, and is
  // turned off.
  const LowDiscrepancySequence sequence(SobolSequence(dimension, "MULTIDIGIT"));
  LowDiscrepancyExperiment experiment(sequence, box, nbLdpPoints, true);
  experiment.setRandomize(false);
  Point weightsOut;
  const Sample ldpPoints(experiment.generateWithWeights(weightsOut));
  startingPointsOut = Sample(0, dimension);
  if (warmInsideBox)
    startingPointsOut.add(warmStartingPoint);
  for (UnsignedInteger i = 0; i < ldpPoints.getSize(); ++ i)
    startingPointsOut.add(Point(ldpPoints[i]));
  return true;
}
}

Point MaximumLikelihoodFactory::buildParameterImpl(const Sample & sample,
                                                   const Point & normalizedWeights,
                                                   const Interval & affineBounds) const
{
  if (sample.getSize() == 0) throw InvalidArgumentException(HERE) << "Error: cannot build a distribution from an empty sample";
  if (sample.getDimension() != distribution_.getDimension())
    throw InvalidArgumentException(HERE) << "Sample dimension must match distribution dimension, here sample dimension=" << sample.getDimension() << " while distribution dimension=" << distribution_.getDimension();
  if (normalizedWeights.getSize() != 0 && normalizedWeights.getSize() != sample.getSize())
    throw InvalidArgumentException(HERE) << "Error: the weights size must match the sample size, here weights size=" << normalizedWeights.getSize() << " while sample size=" << sample.getSize();

  UnsignedInteger effectiveParameterSize = distribution_.getParameterDimension();
  if (!knownParameterIndices_.check(effectiveParameterSize))
    throw InvalidArgumentException(HERE) << "Error: known indices cannot exceed parameter size";
  if (knownParameterValues_.getSize() != knownParameterIndices_.getSize())
    throw InvalidArgumentException(HERE) << "Error: known values size must match indices";

  const Bool weighted = (normalizedWeights.getSize() != 0);

  // Quick return if all the parameter values are known, after the explicit box
  // has been validated: the contract of the box holds even when nothing is
  // estimated.
  const Bool useUnitCube = (affineBounds.getDimension() != 0);
  if (useUnitCube)
  {
    checkUnitCubeBox(affineBounds, effectiveParameterSize);
    // The known values are not estimated, but they are part of the returned
    // parameter vector: a known value outside of the box would make the result
    // leave the box the caller asked for, so it is rejected here.
    const Point lowerBound(affineBounds.getLowerBound());
    const Point upperBound(affineBounds.getUpperBound());
    for (UnsignedInteger j = 0; j < knownParameterIndices_.getSize(); ++ j)
    {
      const UnsignedInteger index = knownParameterIndices_[j];
      const Scalar value = knownParameterValues_[j];
      if (! (value >= lowerBound[index]) || ! (value <= upperBound[index]))
        throw InvalidArgumentException(HERE) << "Error: the known parameter at index"
          << " " << index << " has value " << value << ", outside the optimization"
          << " box [" << lowerBound[index] << ", " << upperBound[index]
          << "]; the returned parameter must belong to the box";
    }
  }
  if (knownParameterValues_.getSize() == effectiveParameterSize)
  {
    // Every parameter is known, but the indices need not be sorted: the values
    // are placed at their indexed positions so that the returned vector is in
    // the parameter order. The current parameter fills any position which no
    // index names, the only case a duplicated index can leave uncovered.
    Point result(distribution_.getParameter());
    for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
      result[knownParameterIndices_[j]] = knownParameterValues_[j];
    // A weighted fit promises a usable parameter: the shortcut must not return
    // a fixed vector which assigns a zero density to a positive weight
    // observation, while the optimization would reject the same vector. Only
    // the positive weight rows are checked, so a zero weight row outside the
    // support does not prevent the shortcut.
    if (weighted)
    {
      Sample positiveWeightSample;
      Point positiveWeightWeights;
      const Bool filtered = filterZeroWeightRows(sample, normalizedWeights,
        positiveWeightSample, positiveWeightWeights);
      const LogLikelihoodEvaluation evaluation(
        filtered ? positiveWeightSample : sample, distribution_,
        knownParameterValues_, knownParameterIndices_,
        filtered ? positiveWeightWeights : normalizedWeights);
      if (! evaluation.isUsableParameter(Point()))
        throw NotDefinedException(HERE) << "Error: the known parameters of"
          << " MaximumLikelihoodFactory give an infinite log likelihood to an"
          << " observation with a positive weight";
    }
    return result;
  }

  // The positive weight observations, and their weights: a zero weight row is
  // removed from the objective, the gradient and the usability check, so the
  // distribution is never evaluated on it. The filtered sample is only built
  // when a zero weight is present, and the original one is used otherwise.
  Sample positiveWeightSample;
  Point positiveWeightWeights;
  const Bool filtered = weighted
    && filterZeroWeightRows(sample, normalizedWeights, positiveWeightSample,
                            positiveWeightWeights);
  const Sample & objectiveSample(filtered ? positiveWeightSample : sample);
  const Point & objectiveWeights(filtered ? positiveWeightWeights : normalizedWeights);

  if (weighted)
    LOGDEBUG(OSS() << "Weighted maximum likelihood of MaximumLikelihoodFactory with " << objectiveSample.getSize() << " observations");
  // A fully penalized optimum is rejected, and the optimization is retried with a
  // fallback, in the weighted path, and in the unweighted path only when the
  // MultiStart fallback is enabled, so that an existing run with the default
  // settings is identical to the previous version.
  const Bool fallbackAllowed = (weighted || useMultiStart_);

  // Define optimization problem
  const LogLikelihoodProblem attempt(buildLogLikelihoodProblem(objectiveSample, distribution_,
      knownParameterValues_, knownParameterIndices_, objectiveWeights,
      optimizationBounds_, optimizationInequalityConstraint_, affineBounds));
  const OptimizationProblem & problem(attempt.problem);

  // The unknown entries of the current distribution parameter, used as a
  // starting point when the configured solver carries a starting point of a
  // different dimension, and as the warm starting point of the fallback. In the
  // mixture path this is the previous marginal, so an update starts where the
  // last one left off. In the unit cube mode the starting point of the solver
  // must be a point of the cube, so the current parameter is mapped first.
  const Point effectiveParameter(distribution_.getParameter());
  const Point currentParameter(useUnitCube
    ? warmPointInUnitCube(knownParameterIndices_, affineBounds,
                          currentUnknownParameter(distribution_, knownParameterIndices_))
    : currentUnknownParameter(distribution_, knownParameterIndices_));

  Point parameter;
  Bool usableOptimum = false;

  // The first attempt never swallows an exception: a solver which throws is a
  // configuration or a process failure and must propagate.
  OptimizationAlgorithm solver(solver_);
  // In the unit cube mode the solver works on cube coordinates, so a configured
  // starting point of the right dimension is still expressed in the parameter
  // space and cannot be read as a point of the cube: the warm cube point is
  // always used. Otherwise the configured starting point is kept when it has
  // the dimension of the problem.
  if (useUnitCube || solver.getStartingPoint().getDimension() != problem.getDimension())
  {
    LOGINFO(OSS() << "The given starting point=" << solver.getStartingPoint() << " has a dimension=" << solver.getStartingPoint().getDimension() << " which is different from the expected parameter dimension=" << problem.getDimension() << ". Switching to the default parameter value=" << effectiveParameter);

    solver.setStartingPoint(currentParameter);
  }
  solver.setProblem(problem);
  solver.run();

  const OptimizationResult primaryResult(solver.getResult());
  parameter = primaryResult.getOptimalPoint();
  // A stop request is not an ordinary failure: the solver returns an
  // interruption, and starting another solver after the caller asked to stop
  // would ignore the request. A usable optimum retained on interruption is
  // still used; an unusable one ends the fit with the interrupted status.
  const Bool interrupted = (primaryResult.getStatus() == OptimizationResult::INTERRUPTION);
  Bool rejected = (parameter.getDimension() == 0);
  if (! rejected && fallbackAllowed)
    rejected = ! attempt.evaluation.isUsableParameter(parameter);
  usableOptimum = ! rejected;

  if (rejected && fallbackAllowed && ! interrupted)
  {
    // The gradient is analytic where the parameter vector is admissible, but it
    // is a zero matrix otherwise, so a solver which trusts it can stop on an
    // inadmissible point without noticing. The fallback is a second chance, not
    // a guarantee: the mixture factory configures Cobyla, or MultiStart based
    // on Cobyla, as the solver itself when the objective is hard.

    // A fresh problem for the fallback, so the evaluation counter of its
    // objective starts at zero and its budget is its own.
    const LogLikelihoodProblem fallbackAttempt(buildLogLikelihoodProblem(objectiveSample, distribution_,
      knownParameterValues_, knownParameterIndices_, objectiveWeights,
      optimizationBounds_, optimizationInequalityConstraint_, affineBounds));
    const OptimizationProblem & fallbackProblem(fallbackAttempt.problem);
    const Interval effectiveBounds(useUnitCube
      ? buildUnitCube(effectiveParameterSize - knownParameterIndices_.getSize())
      : optimizationBounds_);
    OptimizationAlgorithm fallback;
    Bool usedMultiStart = false;
    // A MultiStart of the configured solver needs a closed box to sample its
    // starting points in, and the configured solver must not be a MultiStart
    // itself, which forbids nesting. Its setup is a rescue step like the run
    // itself: a box whose low discrepancy sequence is unavailable, such as a
    // dimension above the maximum dimension of the Sobol sequence, must not
    // escape the fallback, the Cobyla retry is used instead.
    if (useMultiStart_ && multiStartNbPoints_ > 1
        && solver_.getImplementation()->getClassName() != "MultiStart"
        && effectiveBounds.getDimension() == fallbackProblem.getDimension())
    {
      try
      {
        Sample startingPoints;
        if (buildMultiStartStartingPoints(effectiveBounds, fallbackProblem.getDimension(), multiStartNbPoints_, currentParameter, startingPoints))
        {
          MultiStart multiStartSolver(solver_, startingPoints);
          // The local results are not used, and keeping one optimization result
          // per local search is costly when the fit is called from the mixture.
          multiStartSolver.setKeepResults(false);
          // The configured duration bounds each attempt, not the whole fit: the
          // primary attempt and the rescue each get the full limit, exactly as a
          // caller who runs the two attempts by hand would. The duration is
          // copied from the configured solver, whose local searches inherit it
          // through MultiStart::run; without it the rescue would be unbounded.
          multiStartSolver.setMaximumTimeDuration(solver_.getMaximumTimeDuration());
          fallback = multiStartSolver;
          usedMultiStart = true;
        }
      }
      catch (const Exception & ex)
      {
        LOGWARN(OSS() << "The MultiStart fallback could not be set up: " << ex
          << ", retrying with Cobyla");
      }
    }
    if (! usedMultiStart)
    {
      Cobyla cobyla;
      cobyla.setStartingPoint(currentParameter);
      // The budget of the fallback comes from the configured solver, so the
      // caller controls the cost of both attempts with a single setting. With
      // the MultiStart, its constructor sets its global budget to the number
      // of starting points times the budget of the local solver, so the
      // configured budget is the budget of one local search in both cases.
      cobyla.setMaximumCallsNumber(solver_.getMaximumCallsNumber());
      cobyla.setMaximumAbsoluteError(solver_.getMaximumAbsoluteError());
      cobyla.setMaximumConstraintError(solver_.getMaximumConstraintError());
      // The duration is a per-attempt limit: the rescue is a new attempt and
      // gets the full configured duration, not the remainder of a shared wall
      // clock. Copying it keeps the configured time bound on both attempts.
      cobyla.setMaximumTimeDuration(solver_.getMaximumTimeDuration());
      // The stop callback of the configured solver is forwarded: the rescue is
      // a second attempt of the same fit, and a caller which asked to stop must
      // be able to stop it as well, instead of waiting for its duration bound.
      const std::pair< OptimizationAlgorithmImplementation::StopCallback, void *> stopCallback(solver_.getImplementation()->getStopCallback());
      if (stopCallback.first)
        cobyla.setStopCallback(stopCallback.first, stopCallback.second);
      fallback = cobyla;
    }
    LOGWARN(OSS() << "The optimization of the log likelihood by " << solver.getImplementation()->getClassName() << " yielded an empty optimum or an inadmissible parameter, retrying with " << fallback.getImplementation()->getClassName() << " from " << (usedMultiStart ? "low discrepancy starting points in the optimization bounds" : "the current parameter as starting point"));
    try
    {
      fallback.setProblem(fallbackProblem);
      fallback.run();
      parameter = fallback.getResult().getOptimalPoint();
      usableOptimum = (parameter.getDimension() != 0
                       && fallbackAttempt.evaluation.isUsableParameter(parameter));
    }
    catch (const Exception & ex)
    {
      // The rescue itself failing is not a process failure: this is the last
      // attempt, and the reason of the failure is reported by the throw below.
      LOGWARN(OSS() << "The fallback optimization by " << fallback.getImplementation()->getClassName() << " failed with " << ex);
    }
  }

  if (! usableOptimum)
  {
    if (weighted)
      throw NotDefinedException(HERE) << "Error: the weighted optimization of MaximumLikelihoodFactory did not yield a usable optimum, even with the fallback";
    throw InvalidArgumentException(HERE) << "optimization in MaximumLikelihoodFactory did not yield feasible points";
  }

  Point result(effectiveParameterSize);
  if (useUnitCube)
  {
    // parameterFromUnitCube maps the cube coordinates of the unknown entries
    // back into the full parameter vector, in the parameter order, so it cannot
    // be read as the compact vector of the unknowns.
    result = parameterFromUnitCube(knownParameterIndices_, affineBounds, parameter);
  }
  else
  {
    // The optimum is a point of the compact space of the unknown parameters
    UnsignedInteger index = 0;
    for (UnsignedInteger j = 0; j < effectiveParameterSize; ++ j)
    {
      if (!knownParameterIndices_.contains(j))
      {
        result[j] = parameter[index];
        ++ index;
      }
    }
  }
  // set known values
  const UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
  for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
  {
    result[knownParameterIndices_[j]] = knownParameterValues_[j];
  }
  return result;
}

Point MaximumLikelihoodFactory::buildParameter(const Sample & sample) const
{
  // An empty weight vector selects the unweighted path, so the behavior of
  // this method is exactly the one of the previous version.
  return buildParameterImpl(sample, Point());
}

Point MaximumLikelihoodFactory::buildParameter(const Sample & sample, const Point & weights) const
{
  return buildParameterImpl(sample, normalizeLikelihoodWeights(weights, sample.getSize()));
}

Point MaximumLikelihoodFactory::buildParameter(const Sample & sample,
                                               const Point & weights,
                                               const Interval & bounds) const
{
  // The explicit box is the contract of this overload: an empty box is not the
  // "configured bounds" sentinel used internally, it is a caller error, and it
  // is rejected even when every parameter is known and nothing is estimated.
  checkUnitCubeBox(bounds, distribution_.getParameterDimension());
  return buildParameterOnUnitCube(sample, weights, bounds);
}

/* Build the maximum likelihood parameter vector of a weighted sample, on the
 * unit cube of the given box: the validation of the weights is the one of the
 * public weighted path, and the box is validated by the optimization core. */
Point MaximumLikelihoodFactory::buildParameterOnUnitCube(const Sample & sample,
                                                         const Point & weights,
                                                         const Interval & affineBounds) const
{
  return buildParameterImpl(sample, normalizeLikelihoodWeights(weights, sample.getSize()),
                            affineBounds);
}


Distribution MaximumLikelihoodFactory::build(const Point & parameter) const
{
  if (parameter.getDimension() != distribution_.getParameterDimension())
    throw InvalidArgumentException(HERE) << "Error: expected parameter of size " << distribution_.getParameterDimension() << ", got size " << parameter.getSize();
  Distribution result(distribution_);
  // set known values
  Point parameter2(parameter);
  UnsignedInteger knownParametersSize = knownParameterIndices_.getSize();
  for (UnsignedInteger j = 0; j < knownParametersSize; ++ j)
  {
    parameter2[knownParameterIndices_[j]] = knownParameterValues_[j];
  }
  result.setParameter(parameter2);
  return result;
}


Distribution MaximumLikelihoodFactory::build() const
{
  return build(distribution_.getParameter());
}

Distribution MaximumLikelihoodFactory::build(const Sample & sample) const
{
  Distribution result(distribution_);
  result.setParameter(buildParameter(sample));
  result.setDescription(sample.getDescription());
  return result;
}

Distribution MaximumLikelihoodFactory::build(const Sample & sample, const Point & weights) const
{
  Distribution result(distribution_);
  result.setParameter(buildParameter(sample, weights));
  result.setDescription(sample.getDescription());
  return result;
}


/* Accessor to optimization bounds */
void MaximumLikelihoodFactory::setOptimizationBounds(const Interval & optimizationBounds)
{
  optimizationBounds_ = optimizationBounds;
}

Interval MaximumLikelihoodFactory::getOptimizationBounds() const
{
  return optimizationBounds_;
}

void MaximumLikelihoodFactory::setOptimizationInequalityConstraint(const Function & optimizationInequalityConstraint)
{
  optimizationInequalityConstraint_ = optimizationInequalityConstraint;
}

/* MultiStart fallback accessor */
void MaximumLikelihoodFactory::setUseMultiStart(const Bool useMultiStart)
{
  useMultiStart_ = useMultiStart;
}

Bool MaximumLikelihoodFactory::getUseMultiStart() const
{
  return useMultiStart_;
}

/* Number of starting points of the MultiStart fallback accessor */
void MaximumLikelihoodFactory::setMultiStartNbPoints(const UnsignedInteger multiStartNbPoints)
{
  // One starting point is the warm starting point alone, which is the first
  // attempt, so it is not a fallback. A user who wants no fallback disables it
  // with setUseMultiStart(false).
  if (! (multiStartNbPoints > 1))
    throw InvalidArgumentException(HERE) << "Error: expected a number of starting points strictly greater than 1 for the MultiStart fallback, got " << multiStartNbPoints;
  multiStartNbPoints_ = multiStartNbPoints;
}

UnsignedInteger MaximumLikelihoodFactory::getMultiStartNbPoints() const
{
  return multiStartNbPoints_;
}

void MaximumLikelihoodFactory::setOptimizationAlgorithm(const OptimizationAlgorithm& solver)
{
  solver_ = solver;
}

OptimizationAlgorithm MaximumLikelihoodFactory::getOptimizationAlgorithm() const
{
  return solver_;
}

/* Method save() stores the object through the StorageManager */
void MaximumLikelihoodFactory::save(Advocate & adv) const
{
  DistributionFactoryImplementation::save(adv);
  adv.saveAttribute("distribution_", distribution_);
  adv.saveAttribute("solver_", solver_);
  adv.saveAttribute("optimizationBounds_", optimizationBounds_);
  adv.saveAttribute("optimizationInequalityConstraint_", optimizationInequalityConstraint_);
  adv.saveAttribute("useMultiStart_", useMultiStart_);
  adv.saveAttribute("multiStartNbPoints_", multiStartNbPoints_);
}

/* Method load() reloads the object from the StorageManager */
void MaximumLikelihoodFactory::load(Advocate & adv)
{
  DistributionFactoryImplementation::load(adv);
  if (adv.hasAttribute("distribution_"))
    adv.loadAttribute("distribution_", distribution_);
  if (adv.hasAttribute("solver_"))
    adv.loadAttribute("solver_", solver_);
  adv.loadAttribute("optimizationBounds_", optimizationBounds_);
  adv.loadAttribute("optimizationInequalityConstraint_", optimizationInequalityConstraint_);
  // The fallback policy was not persisted in the previous versions, so its
  // attributes are optional, and the value read from the ResourceMap by the
  // constructor is kept when they are absent.
  if (adv.hasAttribute("useMultiStart_"))
    adv.loadAttribute("useMultiStart_", useMultiStart_);
  if (adv.hasAttribute("multiStartNbPoints_"))
    adv.loadAttribute("multiStartNbPoints_", multiStartNbPoints_);
}


Distribution MaximumLikelihoodFactory::BuildGaussianEstimator (
  const Distribution & distribution,
  const Sample & sample)
{
  const UnsignedInteger size = sample.getSize();
  const UnsignedInteger parameterDimension = distribution.getParameterDimension();
  Matrix theta(parameterDimension, parameterDimension);
  const Point dpdf(distribution.computeLogPDFGradient(sample).getImplementation()->getData());
  UnsignedInteger offset = 0;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    const Matrix dpdfi(parameterDimension, 1, dpdf.begin() + offset, dpdf.begin() + offset + parameterDimension);
    offset += parameterDimension;
    theta = theta + dpdfi.computeGram(false);
  }
  const CovarianceMatrix covariance(SymmetricMatrix(theta.getImplementation()).inverse().getImplementation());
  return Normal(distribution.getParameter(), covariance);
}


DistributionFactoryResult MaximumLikelihoodFactory::BuildEstimator (
  const DistributionFactoryImplementation & factory,
  const Sample & sample,
  const Bool isRegular)
{
  const Distribution distribution(factory.build(sample));
  Distribution parameterDistribution;
  if (isRegular)
    parameterDistribution = BuildGaussianEstimator(distribution, sample);
  else
  {
    const UnsignedInteger bootstrapSize = factory.getBootstrapSize();
    BootstrapExperiment experiment(sample);
    Sample parameterSample(0, distribution.getParameterDimension());
    for (UnsignedInteger i = 0; i < bootstrapSize; ++ i)
    {
      Sample bootstrapSample(experiment.generate());
      Distribution estimatedDistribution(factory.build(bootstrapSample));
      parameterSample.add(estimatedDistribution.getParameter());
    }
    KernelSmoothing ks;
    parameterDistribution = ks.build(parameterSample);
  }
  DistributionFactoryResult result(distribution, parameterDistribution);
  return result;
}

END_NAMESPACE_OPENTURNS
