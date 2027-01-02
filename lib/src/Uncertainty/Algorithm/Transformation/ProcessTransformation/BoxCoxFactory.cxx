//                                               -*- C++ -*-
/**
 *  @brief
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
#include "openturns/BoxCoxFactory.hxx"
#include "openturns/MethodBoundEvaluation.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Field.hxx"
#include "openturns/BoxCoxEvaluation.hxx"
#include "openturns/Log.hxx"
#include "openturns/BoxCoxTransform.hxx"
#include "openturns/InverseBoxCoxTransform.hxx"
#include "openturns/Curve.hxx"
#include "openturns/Cloud.hxx"
#include "openturns/OptimizationAlgorithm.hxx"
#include "openturns/Cobyla.hxx"
#include "openturns/MethodBoundEvaluation.hxx"
#include "openturns/GeneralLinearModelAlgorithm.hxx"
#include "openturns/GaussianProcessFitter.hxx"
#include "openturns/MemoizeFunction.hxx"
#include "openturns/LinearModelAlgorithm.hxx"
#include "openturns/DesignProxy.hxx"
#include "openturns/LeastSquaresMethod.hxx"
#include "openturns/ChiSquare.hxx"
#include "openturns/LinearBasisFactory.hxx"
#include "openturns/LinearCombinationFunction.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class BoxCoxFactory
 */

CLASSNAMEINIT(BoxCoxFactory)

static const Factory<BoxCoxFactory> Factory_BoxCoxFactory;

class BoxCoxSampleOptimization : public EvaluationImplementation
{

public:

  BoxCoxSampleOptimization(const Sample & sample,
                           const Scalar sumLog)
    : sample_(sample)
    , sumLog_(sumLog)
  {
    // Nothing to do
  }

  explicit BoxCoxSampleOptimization(const Sample & sample)
    : sample_(sample)
    , sumLog_(0.0)
  {
    computeSumLog();
  }

  BoxCoxSampleOptimization *clone() const override
  {
    return new BoxCoxSampleOptimization(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  /** Likelihood function */
  Point operator()(const Point & lambda) const override
  {
    const UnsignedInteger size = sample_.getSize();
    // Define BoxCox transformation for sample
    // lambda has the right dimension as BoxCoxSampleOptimization is
    // an EvaluationImplementation
    BoxCoxEvaluation myBoxFunction(lambda);
    // compute the mean of the transformed sample using the Box-Cox function
    const Sample outSample(myBoxFunction(sample_));
    const Scalar ratio = 1.0 - 1.0 / size;
    const Scalar sigma2 = outSample.computeVariance()[0];
    Scalar result = -0.5 * size * log(sigma2 * ratio);

    // result is translated
    result += (lambda[0] - 1.0) * sumLog_;
    return Point(1, result);
  }

  void computeSumLog()
  {
    // Compute the sum of the log-data
    const UnsignedInteger size = sample_.getSize();
    sumLog_ = 0.0;
    for (UnsignedInteger k = 0; k < size; ++k) sumLog_ += std::log(sample_(k, 0));
  }

  Scalar getSumLog() const
  {
    return sumLog_;
  }

private:
  /** only used to pass data to be used in computeLogLikeliHood */
  Sample sample_;

  /** only used to pass data to be used in computeLogLikeliHood */
  Scalar sumLog_;
};

class BoxCoxGLMOptimization : public EvaluationImplementation
{

public:
  BoxCoxGLMOptimization(const Sample &inputSample,
                        const Sample &shiftedOutputSample,
                        const CovarianceModel &covarianceModel,
                        const Basis &basis)
    : inputSample_(inputSample)
    , shiftedOutputSample_(shiftedOutputSample)
    , covarianceModel_(covarianceModel)
    , basis_(basis)
    , sumLog_(0.0)
  {
    computeSumLog();
  }

  BoxCoxGLMOptimization(const Sample &inputSample,
                        const Sample &shiftedOutputSample,
                        const CovarianceModel &covarianceModel,
                        const Basis &basis,
                        const Scalar sumLog)
    : inputSample_(inputSample)
    , shiftedOutputSample_(shiftedOutputSample)
    , covarianceModel_(covarianceModel)
    , basis_(basis)
    , sumLog_(sumLog)
  {
    // Nothing to do
  }

  BoxCoxGLMOptimization *clone() const override
  {
    return new BoxCoxGLMOptimization(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  // It is a simple call to the likelihood function
  Point operator()(const Point &lambda) const override
  {
    // Define BoxCox transformation for output sample
    BoxCoxEvaluation myBoxFunction(lambda);
    // compute the mean of the transformed sample using the Box-Cox function
    const Sample transformedOutputSample(myBoxFunction(shiftedOutputSample_));
    // Use of GLM to estimate the best generalized linear model
    GeneralLinearModelAlgorithm algo(inputSample_, transformedOutputSample, covarianceModel_, basis_);
    algo.run();
    // Return the optimal log-likelihood
    // Global likelihood do include (lambda - 1) * sumLog_
    const Scalar result = algo.getResult().getOptimalLogLikelihood() + (lambda[0] - 1) * getSumLog();
    return Point(1, result);
  }

  void computeSumLog()
  {
    // Compute the sum of the log-data
    const UnsignedInteger size = shiftedOutputSample_.getSize();
    const UnsignedInteger dimension = shiftedOutputSample_.getDimension();
    sumLog_ = 0.0;
    for (UnsignedInteger k = 0; k < size; ++k)
      for (UnsignedInteger d = 0; d < dimension; ++d)
        sumLog_ += std::log(shiftedOutputSample_(k, d));
  }

  Scalar getSumLog() const
  {
    return sumLog_;
  }

private:
  /** only used to pass data to be used in computeLogLikeliHood */
  Sample inputSample_;
  Sample shiftedOutputSample_;
  CovarianceModel covarianceModel_;
  Basis basis_;
  Scalar sumLog_;
};

class BoxCoxGPFOptimization : public EvaluationImplementation
{

public:
  BoxCoxGPFOptimization(const Sample &inputSample,
                        const Sample &shiftedOutputSample,
                        const CovarianceModel &covarianceModel,
                        const Basis &basis)
    : inputSample_(inputSample)
    , shiftedOutputSample_(shiftedOutputSample)
    , covarianceModel_(covarianceModel)
    , basis_(basis)
    , sumLog_(0.0)
  {
    computeSumLog();
  }

  BoxCoxGPFOptimization(const Sample &inputSample,
                        const Sample &shiftedOutputSample,
                        const CovarianceModel &covarianceModel,
                        const Basis &basis,
                        const Scalar sumLog)
    : inputSample_(inputSample)
    , shiftedOutputSample_(shiftedOutputSample)
    , covarianceModel_(covarianceModel)
    , basis_(basis)
    , sumLog_(sumLog)
  {
    // Nothing to do
  }

  BoxCoxGPFOptimization *clone() const override
  {
    return new BoxCoxGPFOptimization(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Point operator()(const Point &lambda) const override
  {
    BoxCoxEvaluation myBoxFunction(lambda);
    const Sample transformedOutputSample(myBoxFunction(shiftedOutputSample_));
    GaussianProcessFitter algo(inputSample_, transformedOutputSample, covarianceModel_, basis_);
    // The user has no access to the optimization bounds here
    algo.moveStartingPointInsideBounds();
    algo.run();
    const Scalar result = algo.getResult().getOptimalLogLikelihood() + (lambda[0] - 1) * getSumLog();
    return Point(1, result);
  }

  void computeSumLog()
  {
    const UnsignedInteger size = shiftedOutputSample_.getSize();
    const UnsignedInteger dimension = shiftedOutputSample_.getDimension();
    sumLog_ = 0.0;
    for (UnsignedInteger k = 0; k < size; ++k)
      for (UnsignedInteger d = 0; d < dimension; ++d)
        sumLog_ += std::log(shiftedOutputSample_(k, d));
  }

  Scalar getSumLog() const
  {
    return sumLog_;
  }

private:
  Sample inputSample_;
  Sample shiftedOutputSample_;
  CovarianceModel covarianceModel_;
  Basis basis_;
  Scalar sumLog_;
};

class BoxCoxLMOptimizationEvaluation : public EvaluationImplementation
{

public:
  BoxCoxLMOptimizationEvaluation(const Sample & inputSample,
                                 const Sample & shiftedOutputSample,
                                 const Basis & basis)
    : inputSample_(inputSample)
    , shiftedOutputSample_(shiftedOutputSample)
    , basis_(basis)
    , sumLog_(0.0)
    , algo_()
  {
    initialize();
    computeSumLog();
  }

  void initialize()
  {
    const UnsignedInteger size = inputSample_.getSize();
    if (shiftedOutputSample_.getDimension() != 1)
      throw InvalidArgumentException(HERE) << "We can only handle and 1-d output sample.";

    const UnsignedInteger basisSize = basis_.getSize();
    // basisSize should be < size (not <=)
    // In case of =, residual sample is always 0 and not possible to perform an optimization
    // to set the optimal lambda value
    if (!(basisSize < size))
      throw InvalidArgumentException(HERE) << "Number of basis elements is greater than sample size. Data size = " << shiftedOutputSample_.getSize()
                                           << ", basis size = " << basisSize;

    // No particular strategy : using the full basis
    Indices indices(basis_.getSize());
    indices.fill();

    // Define the design proxy
    const DesignProxy proxy(inputSample_, basis_);

    // Compute using a least squares method
    algo_ = LeastSquaresMethod::Build(ResourceMap::GetAsString("LinearModelAlgorithm-DecompositionMethod"), proxy, indices);
  }
  BoxCoxLMOptimizationEvaluation *clone() const override
  {
    return new BoxCoxLMOptimizationEvaluation(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  // It is a simple call to the likelihood function
  Point operator()(const Point &lambda) const override
  {
    // Define BoxCox transformation for output sample
    const BoxCoxEvaluation myBoxFunction(lambda);
    // compute the mean of the transformed sample using the Box-Cox function
    const Sample transformedOutputSample(myBoxFunction(shiftedOutputSample_));

    // Solve linear system
    const Point coefficients(algo_.solve(transformedOutputSample.asPoint()));

    // Define the linear model
    const LinearCombinationFunction metaModel(basis_, coefficients);

    // Residual sample
    const Sample residualSample(transformedOutputSample - metaModel(inputSample_));

    // noise variance
    const UnsignedInteger size = shiftedOutputSample_.getSize();
    const Scalar sigma2 = residualSample.computeRawMoment(2)[0];
    const Scalar result = -0.5 * size * std::log(sigma2) + (lambda[0] - 1.0) * sumLog_;
    return Point(1, result);
  }

  void computeSumLog()
  {
    // Compute the sum of the log-data
    const UnsignedInteger size = shiftedOutputSample_.getSize();
    const UnsignedInteger dimension = shiftedOutputSample_.getDimension();
    sumLog_ = 0.0;
    for (UnsignedInteger k = 0; k < size; ++k)
      for (UnsignedInteger d = 0; d < dimension; ++d)
        sumLog_ += std::log(shiftedOutputSample_(k, d));
  }

  Scalar getSumLog() const
  {
    return sumLog_;
  }

private:
  /** only used to pass data to be used in computeLogLikeliHood */
  Sample inputSample_;
  Sample shiftedOutputSample_;
  Basis basis_;
  Scalar sumLog_;
  mutable LeastSquaresMethod algo_;
};

/* Constructor with parameters */
BoxCoxFactory::BoxCoxFactory()
  : PersistentObject()
  , solver_(new Cobyla())
  , optimizationStartingPoint_(1, 1.0)
{
  const Scalar rhoBeg = ResourceMap::GetAsScalar("BoxCoxFactory-DefaultRhoBeg");
  dynamic_cast<Cobyla*>(solver_.getImplementation().get())->setRhoBeg(rhoBeg);
  solver_.setMaximumAbsoluteError(ResourceMap::GetAsScalar("BoxCoxFactory-DefaultRhoEnd"));
  solver_.setMaximumCallsNumber(ResourceMap::GetAsUnsignedInteger("BoxCoxFactory-DefaultMaximumCallsNumber"));
}

/* Virtual constructor */
BoxCoxFactory * BoxCoxFactory::clone() const
{
  return new BoxCoxFactory(*this);
}

OptimizationAlgorithm BoxCoxFactory::getOptimizationAlgorithm() const
{
  return solver_;
}

void BoxCoxFactory::setOptimizationAlgorithm(const OptimizationAlgorithm & solver)
{
  solver_ = solver;
}

Point BoxCoxFactory::getOptimizationStartingPoint() const
{
  return optimizationStartingPoint_;
}

void BoxCoxFactory::setOptimizationStartingPoint(const Point & startingPoint)
{
  if (startingPoint.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: the optimization starting point must be of dimension 1, got dimension=" << startingPoint.getDimension();
  optimizationStartingPoint_ = startingPoint;
}


/* Build the factory from data */
BoxCoxTransform BoxCoxFactory::build(const Field & timeSeries) const
{
  return build(timeSeries.getValues());
}

BoxCoxTransform BoxCoxFactory::build(const Field & timeSeries,
                                     const Point & shift) const
{
  return build(timeSeries.getValues(), shift);
}

BoxCoxTransform BoxCoxFactory::buildWithGraph(const Field & timeSeries,
    const Point & shift,
    Graph & graph) const
{
  return buildWithGraph(timeSeries.getValues(), shift, graph);
}

BoxCoxTransform BoxCoxFactory::build(const Sample & sample) const
{
  return build(sample, Point(sample.getDimension()));
}

BoxCoxTransform BoxCoxFactory::build(const Sample & sample,
                                     const Point & shift) const
{
  Graph tmp;
  return buildWithGraph(sample, shift, tmp);
}

BoxCoxTransform BoxCoxFactory::buildWithGraph(const Sample & sample,
    const Point & shift,
    Graph & graph) const
{
  // Check the input size
  const UnsignedInteger size = sample.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "Error: cannot build a Box-Cox factory from an empty time series";

  // Check the input dimensions
  const UnsignedInteger dimension = sample.getDimension();
  if (shift.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the shift has a dimension=" << shift.getDimension() << " different from the sample dimension=" << dimension;

  // Shape parameters of the transformation
  Point lambda(dimension);
  // Sum of the log-data
  Point sumLog(dimension);

  // Keep the shifted marginal samples
  Collection< Sample > marginalSamples(dimension);
  for (UnsignedInteger d = 0; d < dimension; ++d)
  {
    // Extract the marginal sample and apply the shift
    marginalSamples[d] = sample.getMarginal(d);
    marginalSamples[d] += Point(1, shift[d]);
    for (UnsignedInteger i = 0; i < size; ++i)
      if (!(marginalSamples[d](i, 0) > 0.0))
        throw InvalidArgumentException(HERE) << "Error: shifted sample must be strictly positive, got " << marginalSamples[d](i, 0) << " at index " << i << " marginal " << d;

    BoxCoxSampleOptimization boxCoxOptimization(marginalSamples[d]);
    const Function objectiveFunction(boxCoxOptimization);
    // Define optimization problem
    OptimizationProblem problem((objectiveFunction));
    problem.setMinimization(false);
    OptimizationAlgorithm solver(solver_);
    solver.setProblem(problem);
    solver.setStartingPoint(optimizationStartingPoint_);
    // run Optimization problem
    solver.run();
    // Return optimization point
    const Point optpoint(solver.getResult().getOptimalPoint());
    // get the sum of the log-data
    sumLog[d] = boxCoxOptimization.getSumLog();
    // Store the result
    lambda[d] = optpoint[0];
  }
  // Graphical inspection
  graph = Graph("Box-Cox likelihood", "lambda", "log-likelihood");
  graph.setLegendPosition("topright");
  const Scalar lambdaMax = *std::max_element(lambda.begin(), lambda.end());
  const Scalar lambdaMin = *std::min_element(lambda.begin(), lambda.end());
  const Scalar xMin = std::min(0.0, 0.002 * round(1000.0 * lambdaMin));
  const Scalar xMax = std::max(0.0, 0.002 * round(1000.0 * lambdaMax));
  const UnsignedInteger npts = ResourceMap::GetAsUnsignedInteger("BoxCoxFactory-DefaultPointNumber");
  Sample lambdaValues(npts, 1);
  for (UnsignedInteger i = 0; i < npts; ++i) lambdaValues(i, 0) = xMin + i * (xMax - xMin) / (npts - 1.0);
  Point lambdaMarginal(1, 0.0);
  Sample logLikelihoodValues(npts, 1);
  for (UnsignedInteger d = 0; d < dimension; ++d)
  {
    BoxCoxSampleOptimization boxCoxOptimization(marginalSamples[d], sumLog[d]);
    for (UnsignedInteger i = 0; i < npts; ++i)
    {
      lambdaMarginal[0] = lambdaValues(i, 0);
      logLikelihoodValues(i, 0) = boxCoxOptimization(lambdaMarginal)[0];
    }
    Curve curve(lambdaValues, logLikelihoodValues);
    curve.setColor(Curve::ConvertFromHSV((360.0 * d) / dimension, 1.0, 1.0));
    graph.add(curve);
    Point optimum(2);
    optimum[0] = lambda[d];
    optimum[1] = boxCoxOptimization(Point(1, optimum[0]))[0];
    Cloud cloud(Sample(1, optimum));
    cloud.setColor(curve.getColor());
    cloud.setPointStyle("circle");
    cloud.setLegend(String(OSS() << "lambda=" << lambda[d]));
    graph.add(cloud);
  }
  // return result ==> Box Cox transform
  return BoxCoxTransform(lambda, shift);
}

/* Solve ell(x) = target on [a, b] with opposite signs at the ends */
static Scalar SolveProfileLevel(const BoxCoxSampleOptimization & likelihood,
                                const Scalar target,
                                Scalar a,
                                Scalar b)
{
  Scalar ga = likelihood(Point(1, a))[0] - target;
  for (UnsignedInteger i = 0; i < 200; ++i)
  {
    const Scalar mid = 0.5 * (a + b);
    if (!(b - a > 1.0e-12 * (1.0 + std::abs(mid)))) break;
    const Scalar gm = likelihood(Point(1, mid))[0] - target;
    if ((ga < 0.0) == (gm < 0.0))
    {
      a = mid;
      ga = gm;
    }
    else b = mid;
  }
  return 0.5 * (a + b);
}

Interval BoxCoxFactory::computeLambdaConfidenceInterval(const Sample & sample,
    const Scalar level) const
{
  return computeLambdaConfidenceInterval(sample, Point(sample.getDimension()), level);
}

Interval BoxCoxFactory::computeLambdaConfidenceInterval(const Sample & sample,
    const Point & shift,
    const Scalar level) const
{
  const UnsignedInteger size = sample.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "Error: cannot build a Box-Cox factory from empty data";
  const UnsignedInteger dimension = sample.getDimension();
  if (shift.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the shift has a dimension=" << shift.getDimension() << " different from the sample dimension=" << dimension;
  if (!(level > 0.0) || !(level < 1.0))
    throw InvalidArgumentException(HERE) << "Error: the confidence level must be in ]0, 1[, got " << level;
  // Wilks threshold on the profile log-likelihood, see issue #2849
  const Scalar halfWidth = 0.5 * ChiSquare(1).computeQuantile(level)[0];
  const Point lambdaHat(build(sample, shift).getLambda());
  Point lowerBounds(dimension);
  Point upperBounds(dimension);
  for (UnsignedInteger d = 0; d < dimension; ++d)
  {
    Sample marginalSample(sample.getMarginal(d));
    marginalSample += Point(1, shift[d]);
    for (UnsignedInteger i = 0; i < size; ++i)
      if (!(marginalSample(i, 0) > 0.0))
        throw InvalidArgumentException(HERE) << "Error: shifted sample must be strictly positive, got " << marginalSample(i, 0) << " at index " << i << " marginal " << d;
    const BoxCoxSampleOptimization likelihood(marginalSample);
    const Scalar hat = lambdaHat[d];
    const Scalar target = likelihood(Point(1, hat))[0] - halfWidth;
    // Left crossing: start from the conventional range end and expand
    // geometrically until the profile likelihood drops below the threshold.
    // When no finite crossing exists, the bound is infinite.
    Scalar left = std::min(-2.0, hat);
    Scalar step = std::max(1.0, hat - left);
    Bool bracketed = false;
    for (UnsignedInteger i = 0; i < 100; ++i)
    {
      if (likelihood(Point(1, left))[0] - target < 0.0)
      {
        bracketed = true;
        break;
      }
      left -= step;
      step *= 2.0;
    }
    lowerBounds[d] = bracketed ? SolveProfileLevel(likelihood, target, left, hat) : SpecFunc::LowestScalar;
    // Right crossing, symmetric to the left one
    Scalar right = std::max(2.0, hat);
    step = std::max(1.0, right - hat);
    bracketed = false;
    for (UnsignedInteger i = 0; i < 100; ++i)
    {
      if (likelihood(Point(1, right))[0] - target < 0.0)
      {
        bracketed = true;
        break;
      }
      right += step;
      step *= 2.0;
    }
    upperBounds[d] = bracketed ? SolveProfileLevel(likelihood, target, hat, right) : SpecFunc::Infinity;
  }
  return Interval(lowerBounds, upperBounds);
}

/** Build the factory from data by estimating the best generalized linear model */
BoxCoxTransform BoxCoxFactory::buildWithGLM(const Sample & inputSample,
    const Sample & outputSample,
    const CovarianceModel & covarianceModel,
    const Basis & basis,
    const Point & shift,
    GeneralLinearModelResult & generalLinearModelResult)
{
  LOGWARN("BoxCoxFactory::buildWithGLM is deprecated");

  // Check the input size
  const UnsignedInteger size = inputSample.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "Error: cannot build a Box-Cox factory from empty data";

  if (size != outputSample.getSize())
    throw InvalidArgumentException(HERE) << "Error: input and output sample have different size. Could not perform GLM & Box Cox algorithms";

  // Check the dimensions
  const UnsignedInteger dimension = outputSample.getDimension();
  const UnsignedInteger inputDimension = inputSample.getDimension();

  if (dimension != 1)
    throw InvalidArgumentException(HERE) << "Error: output sample dimension must be 1 for Box-Cox GLM/GPF, got dimension=" << dimension;

  if (covarianceModel.getInputDimension() != inputDimension)
    throw InvalidArgumentException(HERE) << "Error: the covariance model has an input dimension=" << covarianceModel.getInputDimension() << " different from the input sample dimension=" << inputDimension;

  if (covarianceModel.getOutputDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the covariance model should be of dimension " << dimension << ". Here, covariance model dimension=" << covarianceModel.getOutputDimension();

  if (shift.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the shift has a dimension=" << shift.getDimension() << " different from the output sample dimension=" << dimension;

  // Keep the shifted marginal samples
  Sample shiftedSample(outputSample);
  shiftedSample += shift;
  for (UnsignedInteger i = 0; i < size; ++i)
    if (!(shiftedSample(i, 0) > 0.0))
      throw InvalidArgumentException(HERE) << "Error: shifted output sample must be strictly positive, got " << shiftedSample(i, 0) << " at index " << i;

  // optimization process
  const BoxCoxGLMOptimization boxCoxOptimization(inputSample, shiftedSample, covarianceModel, basis);
  const Function objectiveFunction(boxCoxOptimization);
  MemoizeFunction objectiveMemoizeFunction(objectiveFunction, Full());
  objectiveMemoizeFunction.enableCache();
  OptimizationProblem problem(objectiveMemoizeFunction);
  problem.setMinimization(false);
  OptimizationAlgorithm solver(solver_);
  solver.setProblem(problem);
  solver.setStartingPoint(optimizationStartingPoint_);
  // run Optimization problem
  solver.run();
  // Return optimization point
  const Point optpoint(solver.getResult().getOptimalPoint());

  // Define BoxCox transformation for output sample
  BoxCoxEvaluation myBoxFunction(optpoint, shift);
  // compute the transformed output sample using the Box-Cox function
  const Sample transformedOutputSample = myBoxFunction(outputSample);
  // Build the GeneralLinearModelResult
  // Use of GLM to estimate the best generalized linear model
  GeneralLinearModelAlgorithm algo(inputSample, transformedOutputSample, covarianceModel, basis);
  algo.run();
  // Get result
  generalLinearModelResult = algo.getResult();
  return BoxCoxTransform(optpoint, shift);
}

BoxCoxTransform BoxCoxFactory::buildWithGLM(const Sample &inputSample,
    const Sample &outputSample,
    const CovarianceModel &covarianceModel,
    const Point &shift,
    GeneralLinearModelResult &generalLinearModelResult)
{
  return buildWithGLM(inputSample, outputSample, covarianceModel, Basis(), shift, generalLinearModelResult);
}

/** Build the factory from data by estimating the best gaussian process fitter */
BoxCoxTransform BoxCoxFactory::buildWithGPF(const Sample & inputSample,
    const Sample & outputSample,
    const CovarianceModel & covarianceModel,
    const Basis & basis,
    const Point & shift,
    GaussianProcessFitterResult & gaussianProcessFitterResult)
{
  // Check the input size
  const UnsignedInteger size = inputSample.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "Error: cannot build a Box-Cox factory from empty data";

  if (size != outputSample.getSize())
    throw InvalidArgumentException(HERE) << "Error: input and output sample have different size. Could not perform GPF & Box Cox algorithms";

  // Check the dimensions
  const UnsignedInteger dimension = outputSample.getDimension();
  const UnsignedInteger inputDimension = inputSample.getDimension();

  if (dimension != 1)
    throw InvalidArgumentException(HERE) << "Error: output sample dimension must be 1 for Box-Cox GLM/GPF, got dimension=" << dimension;

  if (covarianceModel.getInputDimension() != inputDimension)
    throw InvalidArgumentException(HERE) << "Error: the covariance model has an input dimension=" << covarianceModel.getInputDimension() << " different from the input sample dimension=" << inputDimension;

  if (covarianceModel.getOutputDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the covariance model should be of dimension " << dimension << ". Here, covariance model dimension=" << covarianceModel.getOutputDimension();

  if (shift.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the shift has a dimension=" << shift.getDimension() << " different from the output sample dimension=" << dimension;

  // Keep the shifted marginal samples
  Sample shiftedSample(outputSample);
  shiftedSample += shift;
  for (UnsignedInteger i = 0; i < size; ++i)
    if (!(shiftedSample(i, 0) > 0.0))
      throw InvalidArgumentException(HERE) << "Error: shifted output sample must be strictly positive, got " << shiftedSample(i, 0) << " at index " << i;

  // optimization process
  const BoxCoxGPFOptimization boxCoxOptimization(inputSample, shiftedSample, covarianceModel, basis);
  const Function objectiveFunction(boxCoxOptimization);
  MemoizeFunction objectiveMemoizeFunction(objectiveFunction, Full());
  objectiveMemoizeFunction.enableCache();
  OptimizationProblem problem(objectiveMemoizeFunction);
  problem.setMinimization(false);
  OptimizationAlgorithm solver(solver_);
  solver.setProblem(problem);
  solver.setStartingPoint(optimizationStartingPoint_);
  // run Optimization problem
  solver.run();
  // Return optimization point
  const Point optpoint(solver.getResult().getOptimalPoint());

  // Define BoxCox transformation for output sample
  BoxCoxEvaluation myBoxFunction(optpoint, shift);
  // compute the transformed output sample using the Box-Cox function
  const Sample transformedOutputSample = myBoxFunction(outputSample);
  // Build the GaussianProcessFitterResult
  // Use of GPF to estimate the best gaussian process fitter
  GaussianProcessFitter algo(inputSample, transformedOutputSample, covarianceModel, basis);
  algo.moveStartingPointInsideBounds();
  algo.run();
  // Get result
  gaussianProcessFitterResult = algo.getResult();
  return BoxCoxTransform(optpoint, shift);
}

BoxCoxTransform BoxCoxFactory::buildWithGPF(const Sample &inputSample,
    const Sample &outputSample,
    const CovarianceModel &covarianceModel,
    const Point &shift,
    GaussianProcessFitterResult &gaussianProcessFitterResult)
{
  return buildWithGPF(inputSample, outputSample, covarianceModel, Basis(), shift, gaussianProcessFitterResult);
}

/** Build the factory from data by estimating the best generalized linear model */
BoxCoxTransform BoxCoxFactory::buildWithLM(const Sample &inputSample,
    const Sample &outputSample,
    const Basis &basis,
    const Point &shift,
    LinearModelResult &linearModelResult)
{
  // Check the input size
  const UnsignedInteger size = inputSample.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "Error: cannot build a Box-Cox factory from empty data";

  if (size != outputSample.getSize())
    throw InvalidArgumentException(HERE) << "Error: input and output sample have different size. Could not perform linear model & Box-Cox algorithms";

  // Check the dimensions
  const UnsignedInteger dimension = outputSample.getDimension();

  if (dimension != 1)
    throw InvalidArgumentException(HERE) << "Error: output sample dimension must be 1 for Box-Cox LM, got dimension=" << dimension;

  if (shift.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the shift has a dimension=" << shift.getDimension() << " different from the output sample dimension=" << dimension;

  // Keep the shifted marginal samples
  Sample shiftedSample(outputSample);
  shiftedSample += shift;
  for (UnsignedInteger i = 0; i < size; ++i)
    if (!(shiftedSample(i, 0) > 0.0))
      throw InvalidArgumentException(HERE) << "Error: shifted output sample must be strictly positive, got " << shiftedSample(i, 0) << " at index " << i;

  // optimization process
  const BoxCoxLMOptimizationEvaluation boxCoxOptimization(inputSample, shiftedSample, basis);
  const Function objectiveFunction(boxCoxOptimization);
  MemoizeFunction objectiveMemoizeFunction(objectiveFunction, Full());
  objectiveMemoizeFunction.enableCache();
  OptimizationProblem problem(objectiveMemoizeFunction);
  problem.setMinimization(false);
  OptimizationAlgorithm solver(solver_);
  solver.setProblem(problem);
  solver.setStartingPoint(optimizationStartingPoint_);
  // run Optimization problem
  solver.run();
  // Return optimization point
  const Point optpoint(solver.getResult().getOptimalPoint());

  // Define BoxCox transformation for output sample
  const BoxCoxEvaluation myBoxFunction(optpoint, shift);
  // compute the transformed output sample using the Box-Cox function
  const Sample transformedOutputSample(myBoxFunction(outputSample));
  // Build the LinearModelResult
  LinearModelAlgorithm algo(inputSample, transformedOutputSample, basis);
  algo.run();
  // Get result
  linearModelResult = algo.getResult();
  return BoxCoxTransform(optpoint, shift);
}

BoxCoxTransform BoxCoxFactory::buildWithLM(const Sample &inputSample,
    const Sample &outputSample,
    const Point &shift,
    LinearModelResult &linearModelResult)
{
  const Basis basis(LinearBasisFactory(inputSample.getDimension()).build());
  return buildWithLM(inputSample, outputSample, basis, shift, linearModelResult);
}

/* String converter */
String BoxCoxFactory::__repr__() const
{
  OSS oss;
  oss << "class=" << BoxCoxFactory::GetClassName();
  return oss;
}

/* String converter */
String BoxCoxFactory::__str__(const String & ) const
{
  OSS oss;
  oss << "class=" << BoxCoxFactory::GetClassName();
  return oss;
}

END_NAMESPACE_OPENTURNS
