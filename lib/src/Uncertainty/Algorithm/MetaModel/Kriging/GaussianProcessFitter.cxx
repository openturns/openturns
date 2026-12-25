//                                               -*- C++ -*-
/**
 *  @brief The class fits gaussian process models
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

#include "openturns/GaussianProcessFitter.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/HMatrixFactory.hxx"
#include "openturns/HODLRMatrixFactory.hxx"
#include "openturns/HODLRMatrixParameters.hxx"
#include "openturns/PlatformInfo.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/ConstantFunction.hxx"
#include "openturns/ComposedFunction.hxx"
#include "openturns/LinearCombinationFunction.hxx"
#include "openturns/AggregatedFunction.hxx"
#include "openturns/MemoizeFunction.hxx"
#include "openturns/LinearFunction.hxx"
#include "openturns/CholAdjoint.hxx"
#include <limits>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GaussianProcessFitter)

static const Factory<GaussianProcessFitter> Factory_GaussianProcessFitter;



/* Default constructor */
GaussianProcessFitter::GaussianProcessFitter()
  : MetaModelAlgorithm()
{
  // Nothing to do
}

GaussianProcessFitter::GaussianProcessFitter(const Sample & inputSample,
    const Sample & outputSample,
    const CovarianceModel & covarianceModel,
    const Basis & basis)
  : MetaModelAlgorithm(inputSample, outputSample)
{
  // Set covariance model
  setCovarianceModel(covarianceModel);

  if (basis.getSize() > 0)
    setBasis(basis);

  initializeMethod();
  initializeDefaultOptimizationAlgorithm();
}

/* Covariance model accessors */
void GaussianProcessFitter::setCovarianceModel(const CovarianceModel & covarianceModel)
{
  // Here we can store any modified version of the given covariance model wrt its parameters as it is mainly a parametric template
  const UnsignedInteger inputDimension = inputSample_.getDimension();
  const UnsignedInteger outputDimension = outputSample_.getDimension();

  if (covarianceModel.getInputDimension() != inputDimension)
    throw InvalidArgumentException(HERE) << "Covariance model input dimension is " << covarianceModel.getInputDimension() << ", expected " << inputDimension;
  if (covarianceModel.getOutputDimension() != outputDimension)
    throw InvalidArgumentException(HERE) << "Covariance model output dimension is " << covarianceModel.getOutputDimension() << ", expected " << outputDimension;
  covarianceModel_ = covarianceModel;
  // All the computation will be done on the reduced covariance model. We keep the initial covariance model (ie the one we just built) in order to reinitialize the reduced covariance model if some flags are changed after the creation of the algorithm.
  reducedCovarianceModel_ = covarianceModel_;
  // Now, adapt the model parameters.
  // First, check if the parameters have to be optimized. If not, remove all the active parameters.
  analyticalAmplitude_ = false;
  Description activeParametersDescription(reducedCovarianceModel_.getParameterDescription());
  if (!optimizeParameters_) reducedCovarianceModel_.setActiveParameter(Indices());
  // Second, check if the amplitude parameter is unique and active
  else if (ResourceMap::GetAsBool("GaussianProcessFitter-UseAnalyticalAmplitudeEstimate") && !noise_.getSize())
  {
    // The model has to be of dimension 1
    if (reducedCovarianceModel_.getOutputDimension() == 1)
    {
      // And one of the active parameters must be called amplitude_0
      for (UnsignedInteger i = 0; i < activeParametersDescription.getSize(); ++i)
        if (activeParametersDescription[i] == "amplitude_0")
        {
          analyticalAmplitude_ = true;
          Indices newActiveParameters(reducedCovarianceModel_.getActiveParameter());
          newActiveParameters.erase(newActiveParameters.begin() + i);
          reducedCovarianceModel_.setActiveParameter(newActiveParameters);
          // Here we have to change the current value of the amplitude as it has
          // to be equal to 1 during the potential optimization step in order for
          // the analytical formula to be correct.
          // Now, the amplitude has disappear form the active parameters so it must
          // be updated using the amplitude accessor.
          reducedCovarianceModel_.setAmplitude(Point(1, 1.0));
          break;
        }
    } // reducedCovarianceModel_.getDimension() == 1
    // Refresh description after amplitude_0 removal so indices stay consistent
    activeParametersDescription = reducedCovarianceModel_.getParameterDescription();
  } // optimizeParameters_
  LOGDEBUG(OSS() << "final active parameters=" << reducedCovarianceModel_.getActiveParameter());
  // Define the bounds of the optimization problem
  const UnsignedInteger optimizationDimension = reducedCovarianceModel_.getParameter().getSize();
  if (optimizationDimension > 0)
  {
    const Scalar lowerBoundScaleFactor = ResourceMap::GetAsScalar("GaussianProcessFitter-OptimizationLowerBoundScaleFactor");
    if (!(lowerBoundScaleFactor > 0.0))
      throw InvalidArgumentException(HERE) << "GPR lower bound scale factor set in ResourceMap should be positive, got " << lowerBoundScaleFactor;
    const Scalar upperBoundScaleFactor = ResourceMap::GetAsScalar("GaussianProcessFitter-OptimizationUpperBoundScaleFactor");
    if (!(upperBoundScaleFactor > 0.0))
      throw InvalidArgumentException(HERE) << "GPR upper bound scale factor set in ResourceMap should be positive, got " << upperBoundScaleFactor;
    Point lowerBound(optimizationDimension, ResourceMap::GetAsScalar("GaussianProcessFitter-DefaultOptimizationLowerBound"));
    Point upperBound(optimizationDimension, ResourceMap::GetAsScalar("GaussianProcessFitter-DefaultOptimizationUpperBound"));
    // We could set scale parameter if these parameters are enabled.
    // check if some scales are active
    // check if nugget factor is active
    Indices activeScalesPositions(0);
    Indices activeScalesIndices(0);
    Indices activeNugget(0);
    for (UnsignedInteger k = 0; k < optimizationDimension; ++k)
    {
      const String parameterName(activeParametersDescription[k]);
      if (parameterName.find("scale_") != String::npos)
      {
        activeScalesPositions.add(k);
        // Extract the scale index from its description
        activeScalesIndices.add(std::stoi(parameterName.substr(parameterName.find("_") + 1, parameterName.size())));
      }
      if (activeParametersDescription[k].find("nuggetFactor") != String::npos) activeNugget.add(k);
    }

    if (activeScalesPositions.getSize() > 0)
    {
      const Point inputSampleRange(inputSample_.computeRange());
      for (UnsignedInteger k = 0; k < activeScalesPositions.getSize(); ++k)
      {
        const Scalar rangeK = inputSampleRange[activeScalesIndices[k]];
        lowerBound[activeScalesPositions[k]] = rangeK * lowerBoundScaleFactor;
        upperBound[activeScalesPositions[k]] = rangeK * upperBoundScaleFactor;
      } // k (upper bounds setting)
    } // if active scale
    if (activeNugget.getSize() > 0)
      // Set the lower bound to 0 for nuggetFactor
      lowerBound[activeNugget[0]] = ResourceMap::GetAsScalar("GaussianProcessFitter-DefaultOptimizationNuggetLowerBound");
    LOGINFO(OSS() <<  "For coherency we set scale upper bounds = " << upperBound.__str__());

    optimizationBounds_ = Interval(lowerBound, upperBound);
  }
  else optimizationBounds_ = Interval();
}

CovarianceModel GaussianProcessFitter::getCovarianceModel() const
{
  return covarianceModel_;
}

CovarianceModel GaussianProcessFitter::getReducedCovarianceModel() const
{
  return reducedCovarianceModel_;
}

/* Set basis method */
void GaussianProcessFitter::setBasis(const Basis & basis)
{
  // Basis does not provide any getOutputDimension
  // getDimension checks also only the dimension of the first element in case of FiniteBasis
  // If basis given, then its size should be the same as the output dimension (each item of the basis is a function with the same input/output dimensions).
  if (!basis.isFinite())
    throw InvalidArgumentException(HERE) << "In GaussianProcessFitter::GaussianProcessFitter, basis should be finite!" ;
  const UnsignedInteger size = basis.getSize();
  for (UnsignedInteger index = 0; index < size; ++index)
  {
    if (basis[index].getOutputDimension() != outputSample_.getDimension())
      throw InvalidArgumentException(HERE) << "In GaussianProcessFitter::GaussianProcessFitter, output sample dimension=" << outputSample_.getDimension() << " does not match basis[=" << index  << "] dimension=" << basis[index].getOutputDimension();
    if (basis[index].getInputDimension() != inputSample_.getDimension())
      throw InvalidArgumentException(HERE) << "In GaussianProcessFitter::GaussianProcessFitter, input sample dimension=" << inputSample_.getDimension() << " does not match basis[=" << index << "] dimension=" << basis[index].getInputDimension();
  }
  // Everything is ok, we set the basis
  basis_ = basis;
}

void GaussianProcessFitter::initializeDefaultOptimizationAlgorithm()
{
  const String solverName(ResourceMap::GetAsString("GaussianProcessFitter-DefaultOptimizationAlgorithm"));
  solver_ = OptimizationAlgorithm::GetByName(solverName);
  if ((solverName == "Cobyla") || (solverName == "TNC"))
    solver_.setCheckStatus(false);
}

/* Virtual constructor */
GaussianProcessFitter * GaussianProcessFitter::clone() const
{
  return new GaussianProcessFitter(*this);
}

/* Compute the design matrix */
void GaussianProcessFitter::computeF()
{
  // Nothing to do if the design matrix has already been computed
  if (F_.getNbRows() != 0) return;
  LOGDEBUG("Compute the design matrix");
  // No early exit based on the sample/basis size as F_ must be initialized with the correct dimensions
  // With a multivariate basis of size similar to output dimension, each ith-basis should be applied to elements
  // of corresponding marginal
  const UnsignedInteger outputDimension = outputSample_.getDimension();
  const UnsignedInteger sampleSize = inputSample_.getSize();
  const UnsignedInteger basisSize = basis_.getSize();
  // Basis \Phi is a function from R^{inputDimension} to R^{outputDimension}
  // As we get B functions, total number of values is B * outputDimension
  const UnsignedInteger totalSize = outputDimension * basisSize;

  F_ = Matrix(sampleSize * outputDimension, totalSize);
  if (totalSize == 0) return;

  // Compute F
  for (UnsignedInteger j = 0; j < basisSize; ++j)
  {
    // Compute phi_j (X)
    // Here we use potential parallelism in the evaluation of the basis functions
    // It generates a sample of shape (sampleSize, outputDimension)
    const Sample basisSample(basis_[j](inputSample_));
    for (UnsignedInteger i = 0; i < sampleSize; ++i)
      for (UnsignedInteger outputMarginal = 0; outputMarginal < outputDimension; ++outputMarginal)
        F_(outputMarginal + i * outputDimension, j * outputDimension + outputMarginal) = basisSample(i, outputMarginal);
  }
}

/* Perform regression
1) Compute the design matrix
2) Call the parameters optimization
  a) Compute the log-likelihood with the initial parameters. It is mandatory
     even if no parameter has to be optimized as this computation has many side
     effects such as:
     * computing the trend coefficients beta
     * computing the discretized covariance matrix Cholesky factor
  b) If the amplitude can be computed analytically from the other parameters:
     * set its value to 1
     * remove it from the list of parameters
  c) If some parameters remain, perform the optimization
  d) Deduce the associated value of the amplitude by the analytical formula if possible
3) Build the result:
  a) Extract the different parts of the trend
  b) Update the covariance model if needed
 */

Bool GaussianProcessFitter::getKeepCholeskyFactor() const
{
  return keepCholeskyFactor_;
}

void GaussianProcessFitter::setKeepCholeskyFactor(const Bool keepCholeskyFactor)
{
  keepCholeskyFactor_ = keepCholeskyFactor;
  reset();
}

void GaussianProcessFitter::run()
{
  // Do not run again if already computed
  if (hasRun_) return;
  computeF();
  const UnsignedInteger outputDimension = outputSample_.getDimension();
  // optimization of likelihood function if provided
  // Here we call the optimizeReducedLogLikelihood() method even if the covariance
  // model has no active parameter, because:
  // + it can be due to the fact that the amplitude is obtained through an
  //   analytical formula and this situation is taken into account in
  //   maximizeReducedLogLikelihood()
  // + even if there is actually no parameter to optimize,
  //   maximizeReducedLogLikelihood() is the entry point to
  //   computeReducedLogLikelihood() which has side effects on covariance
  //   discretization and factorization, and it computes beta_
  Scalar optimalLogLikelihood = maximizeReducedLogLikelihood();

  LOGDEBUG("Store the estimates");
  LOGDEBUG("Build the output meta-model");
  Collection<Function> marginalCollections(basis_.getSize());
  Collection<Function> marginalFunctions(outputDimension);
  Point beta_k(basis_.getSize());
  Function metaModel;

  if (basis_.getSize() > 0)
  {
    for (UnsignedInteger outputMarginal = 0; outputMarginal < outputDimension; ++outputMarginal)
    {
      for (UnsignedInteger k = 0; k < basis_.getSize(); ++k)
      {
        marginalCollections[k] = basis_[k].getMarginal(outputMarginal);
        beta_k[k] = beta_[k * outputDimension + outputMarginal];
      }
      LinearCombinationFunction marginalFunction(marginalCollections, beta_k);
      marginalFunctions[outputMarginal] = marginalFunction;
    }

    // Care ! collection should be non empty
    metaModel = AggregatedFunction(marginalFunctions);
  }
  else
  {
    // If no basis ==> zero function
    metaModel = ConstantFunction(covarianceModel_.getInputDimension(), Point(covarianceModel_.getOutputDimension(), 0.0));
  }
  metaModel.setInputDescription(inputSample_.getDescription());
  metaModel.setOutputDescription(outputSample_.getDescription());

  // return optimized covmodel with the original active parameters (see analyticalAmplitude_)
  CovarianceModel reducedCovarianceModelCopy(reducedCovarianceModel_);
  reducedCovarianceModelCopy.setActiveParameter(covarianceModel_.getActiveParameter());

  result_ = GaussianProcessFitterResult(inputSample_, outputSample_, metaModel, F_, basis_, beta_, reducedCovarianceModelCopy, optimalLogLikelihood, method_);
  result_.setNoise(noise_);
  result_.setStandardizedOutput(rho_);

  // The scaling is done there because it has to be done as soon as some optimization has been done, either numerically or through an analytical formula
  if (keepCholeskyFactor_)
  {
    if (analyticalAmplitude_)
    {
      const Scalar sigma = reducedCovarianceModel_.getAmplitude()[0];
      // Case of LAPACK backend
      if (method_ == GaussianProcessFitterResult::LAPACK) covarianceCholeskyFactor_ = covarianceCholeskyFactor_ * sigma;
      else if (method_ == GaussianProcessFitterResult::HMAT) covarianceCholeskyFactorHMatrix_.scale(sigma);
      // HODLR: the scaling is handled through rho_ (divided by sigma^2 in
      // computeReducedLogLikelihood) instead of the factor, so no scaling needed here
    }
    result_.setCholeskyFactor(covarianceCholeskyFactor_, covarianceCholeskyFactorHMatrix_, covarianceCholeskyFactorHODLR_);
  }
  hasRun_ = true;
}

// Maximize the log-likelihood of the Gaussian process model wrt the observations
// If the covariance model has no active parameter, no numerical optimization
// is done. There are two cases:
// + no parameter has to be optimized, in which case a single call to
//   computeReducedLogLikelihood() is made in order to compute beta_ and to
//   factor the covariance matrix
// + the amplitude is the only covariance parameter to be estimated and it is
//   done thanks to an analytical formula
// The method returns the optimal log-likelihood (which is equal to the optimal
// reduced log-likelihood), the corresponding parameters being directly stored
// into the covariance model
Scalar GaussianProcessFitter::maximizeReducedLogLikelihood()
{
  // initial guess
  Point initialParameters(reducedCovarianceModel_.getParameter());
  // We use the functional form of the log-likelihood computation to benefit from the cache mechanism
  Function reducedLogLikelihoodFunction(getReducedLogLikelihoodFunction());
  const Bool noNumericalOptimization = initialParameters.getSize() == 0 || !getOptimizeParameters();
  // Early exit if the parameters are known
  if (noNumericalOptimization)
  {
    // Call computeReducedLogLikelihood() directly on *this (not through the
    // function wrapper, whose evaluation owns a clone of the algorithm) in
    // order to get the Cholesky factor and the trend coefficients beta_:
    // the function wrapper is bypassed because the cache provides no benefit
    // for a single evaluation, and the direct call makes the side-effect
    // intent explicit (defense in depth, see SparseGaussianProcessFitter).
    const Scalar initialReducedLogLikelihood = computeReducedLogLikelihood(initialParameters)[0];
    LOGDEBUG("No covariance parameter to optimize");
    LOGDEBUG(OSS() << "initial parameters=" << initialParameters << ", log-likelihood=" << initialReducedLogLikelihood);
    return initialReducedLogLikelihood;
  }
  // Thus here we perform an optimization. First let us check the initial point is inside the
  // optimization bounds search, otherwise define one arbitrary inside these bounds
  if (!optimizationBounds_.contains(initialParameters))
  {
    // Define starting point for the optimization as the center of the bounds
    // We should ensure somehow that the upper/lower bounds scale are nearly the same
    initialParameters = (optimizationBounds_.getUpperBound() + optimizationBounds_.getLowerBound()) / 2;
  }

  // internal normalization into (0,1)^n
  Interval bounds(optimizationBounds_);
  const Bool normalization = ResourceMap::GetAsBool("GaussianProcessFitter-OptimizationNormalization");
  const UnsignedInteger parameterDimension = initialParameters.getDimension();
  Function uToX;
  if (normalization)
  {
    Matrix linear(parameterDimension, parameterDimension);
    for (UnsignedInteger i = 0; i < parameterDimension; ++ i)
    {
      linear(i, i) = (optimizationBounds_.getUpperBound()[i] - optimizationBounds_.getLowerBound()[i]);
      initialParameters[i] = (initialParameters[i] - optimizationBounds_.getLowerBound()[i]) / linear(i, i);
    }
    uToX = LinearFunction(Point(parameterDimension), optimizationBounds_.getLowerBound(), linear);
    reducedLogLikelihoodFunction = ComposedFunction(reducedLogLikelihoodFunction, uToX);
    bounds = Interval(parameterDimension);
  }

  // At this point we have an optimization problem to solve
  // Define the optimization problem
  OptimizationProblem problem(reducedLogLikelihoodFunction);
  problem.setMinimization(false);
  problem.setBounds(bounds);
  solver_.setProblem(problem);
  try
  {
    // If the solver is single start, we can use its setStartingPoint method
    solver_.setStartingPoint(initialParameters);
  }
  catch (const NotDefinedException &) // setStartingPoint is not defined for the solver
  {
    // Define starting point for the optimization as the center of the bounds if necessary
    Sample initialPoints(solver_.getStartingSample());
    const Point center(0.5 * (optimizationBounds_.getUpperBound() + optimizationBounds_.getLowerBound()));
    for (UnsignedInteger i = 0; i < initialPoints.getSize(); ++ i)
    {
      if (!optimizationBounds_.contains(initialPoints[i]))
        initialPoints[i] = center;
    }
    solver_.setStartingSample(initialPoints);

    if (normalization)
    {
      Point linear(parameterDimension);
      for (UnsignedInteger j = 0; j < parameterDimension; ++ j)
        linear[j] = (optimizationBounds_.getUpperBound()[j] - optimizationBounds_.getLowerBound()[j]);
      for (UnsignedInteger i = 0; i < initialPoints.getSize(); ++ i)
        for (UnsignedInteger j = 0; j < parameterDimension; ++ j)
          initialPoints(i, j) = (initialPoints(i, j) - optimizationBounds_.getLowerBound()[j]) / linear[j];
      solver_.setStartingSample(initialPoints);
    }
  }
  LOGDEBUG(OSS(false) << "Solve problem=" << problem << " using solver=" << solver_);
  solver_.run();
  const OptimizationAlgorithm::Result result(solver_.getResult());
  const Point optimalLogLikelihoodPoint = result.getOptimalValue();
  if (!optimalLogLikelihoodPoint.getSize())
    throw InvalidArgumentException(HERE) << "optimization in GaussianProcessFitter did not yield feasible points";
  const Scalar optimalLogLikelihood = optimalLogLikelihoodPoint[0];
  Point optimalParameters(result.getOptimalPoint());
  if (normalization)
    optimalParameters = uToX(optimalParameters);

  const UnsignedInteger evaluationNumber = result.getCallsNumber();
  // Check if the optimal value corresponds to the last computed value, in order to
  // see if the by-products (Cholesky factor etc) are correct. With an analytical
  // amplitude, always re-evaluate at the optimum: a failed evaluation caught by
  // the solver resets the amplitude to 1 without updating it (see #3231), and
  // the value comparison cannot detect it as the last likelihood is unchanged
  if (analyticalAmplitude_ || (lastReducedLogLikelihood_ != optimalLogLikelihood))
  {
    LOGDEBUG(OSS(false) << "Need to evaluate the objective function one more time because the last computed reduced log-likelihood value=" << lastReducedLogLikelihood_ << " is different from the optimal one=" << optimalLogLikelihood);
    (void) computeReducedLogLikelihood(optimalParameters);
  }
  // Final call to reducedLogLikelihoodFunction() in order to update the amplitude
  // No additional cost since the cache mechanism is activated
  LOGDEBUG(OSS() << evaluationNumber << " evaluations, optimized parameters=" << optimalParameters << ", log-likelihood=" << optimalLogLikelihood);

  return optimalLogLikelihood;
}

Point GaussianProcessFitter::computeReducedLogLikelihood(const Point & parameters)
{
  // Check that the parameters have a size compatible with the covariance model
  if (parameters.getSize() != reducedCovarianceModel_.getParameter().getSize())
    throw InvalidArgumentException(HERE) << "In GaussianProcessFitter::computeReducedLogLikelihood, could not compute likelihood,"
                                         << " covariance model requires an argument of size " << reducedCovarianceModel_.getParameter().getSize()
                                         << " but here we got " << parameters.getSize();
  LOGDEBUG(OSS(false) << "Compute reduced log-likelihood for parameters=" << parameters);
  // Invalidate the cached likelihood before mutating the model below: a
  // factorization failure must not leave the previous likelihood marked as
  // valid, or the by-products (factor, trend) kept for the optimum would
  // describe stale parameters instead of the selected optimum
  lastReducedLogLikelihood_ = std::numeric_limits<Scalar>::quiet_NaN();
  const Scalar constant = - SpecFunc::LOGSQRT2PI * static_cast<Scalar>(inputSample_.getSize()) * static_cast<Scalar>(outputSample_.getDimension());
  Scalar logDeterminant = 0.0;
  // If the amplitude is deduced from the other parameters, work with
  // the correlation function
  if (analyticalAmplitude_) reducedCovarianceModel_.setAmplitude(Point(1, 1.0));
  reducedCovarianceModel_.setParameter(parameters);
  // First, compute the log-determinant of the Cholesky factor of the covariance
  // matrix. As a by-product, also compute rho.
  // Only HODLR factorization failures for extreme parameter values explored
  // during optimization are mapped to a worst log-likelihood. LAPACK/HMAT
  // errors (missing HMat support, noise not handled, ...) must propagate
  // so that misconfigurations are reported instead of crashing later.
  switch (method_)
  {
    case GaussianProcessFitterResult::LAPACK:
      logDeterminant = computeLapackLogDeterminantCholesky();
      break;
    case GaussianProcessFitterResult::HMAT:
      logDeterminant = computeHMatLogDeterminantCholesky();
      break;
    case GaussianProcessFitterResult::HODLR:
    {
      try
      {
        logDeterminant = computeHODLRLogDeterminantCholesky();
      }
      catch (const InternalException & exc)
      {
        // The HODLR factorization may fail for extreme parameter values explored
        // during optimization. Return a finite but very bad log-likelihood so the
        // optimizer can continue searching from other starting points instead of
        // aborting. Must be finite because COBYLA cannot handle inf/-inf values.
        LOGDEBUG(OSS(false) << "HODLR factorization failed: " << exc.what() << ", returning worst-case log-likelihood");
        static const Scalar worstLogLikelihood = -SpecFunc::MaxScalar;
        lastReducedLogLikelihood_ = worstLogLikelihood;
        return Point(1, lastReducedLogLikelihood_);
      }
      break;
    }
    default:
      throw InvalidArgumentException(HERE) << "Unknown linear algebra method=" << method_;
  }
  // Compute the amplitude using an analytical formula if needed
  // and update the reduced log-likelihood.
  if (analyticalAmplitude_)
  {
    LOGDEBUG("Analytical amplitude");
    // J(\sigma)=-\log(\sqrt{\sigma^{2N}\det{R}})-(Y-M)^tR^{-1}(Y-M)/(2\sigma^2)
    //          =-N\log(\sigma)-\log(\det{R})/2-(Y-M)^tR^{-1}(Y-M)/(2\sigma^2)
    // dJ/d\sigma=-N/\sigma+(Y-M)^tR^{-1}(Y-M)/\sigma^3=0
    // \sigma=\sqrt{(Y-M)^tR^{-1}(Y-M)/N}
    // For HODLR rho_ is the raw residual, not L^{-1}(residual), so use the
    // precomputed quadratic form instead of rho_.normSquare().
    const UnsignedInteger size = inputSample_.getSize();
    // For the LAPACK and HMAT methods, rho_ = L^{-1}(y - F.beta) so the
    // quadratic form is rho_.normSquare(). For the HODLR method, rho_ is the
    // raw residual and the quadratic form is stored in lastQuadraticForm_.
    const Scalar quadraticForm = (method_ == GaussianProcessFitterResult::HODLR) ? lastQuadraticForm_ : rho_.normSquare();
    const Scalar sigma = std::sqrt(quadraticForm / (ResourceMap::GetAsBool("GaussianProcessFitter-UnbiasedVariance") ? size - beta_.getSize() : size));
    LOGDEBUG(OSS(false) << "sigma=" << sigma);
    reducedCovarianceModel_.setAmplitude(Point(1, sigma));
    logDeterminant += 2.0 * size * std::log(sigma);
    if (method_ == GaussianProcessFitterResult::HODLR)
    {
      // Scale the quadratic form and the residual so that the epsilon and the
      // standardized output are consistent with the full covariance sigma^2 R.
      lastQuadraticForm_ /= sigma * sigma;
      rho_ /= sigma * sigma;
    }
    else
      rho_ /= sigma;
    LOGDEBUG(OSS(false) << "rho_=" << rho_);
    // For HODLR, lastQuadraticForm_ holds y^T R^{-1} y (computed with amplitude=1).
    // Divide by sigma^2 so that it matches the scaled quadratic form needed by
    // the log-likelihood formula (epsilon = y^T R^{-1} y / sigma^2).
    if (method_ == GaussianProcessFitterResult::HODLR)
      lastQuadraticForm_ = quadraticForm / (sigma * sigma);
  } // analyticalAmplitude

  LOGDEBUG(OSS(false) << "log-determinant=" << logDeterminant << ", rho=" << rho_);
  const Scalar epsilon = (method_ == GaussianProcessFitterResult::HODLR) ? lastQuadraticForm_ : rho_.normSquare();
  LOGDEBUG(OSS(false) << "epsilon=||rho||^2=" << epsilon);
  if (epsilon <= 0 || !std::isfinite(epsilon) || !std::isfinite(logDeterminant))
  {
    // Return a finite but very bad log-likelihood. Must be finite because
    // COBYLA cannot handle inf/-inf values as the objective.
    LOGDEBUG(OSS(false) << "Bad epsilon=" << epsilon << " logDet=" << logDeterminant << ", returning worst-case log-likelihood");
    lastReducedLogLikelihood_ = -SpecFunc::MaxScalar;
  }
  // For the general multidimensional case, we have to compute the general log-likelihood (ie including marginal variances)
  else lastReducedLogLikelihood_ = constant - 0.5 * (logDeterminant + epsilon);
  LOGDEBUG(OSS(false) << "Point " << parameters << " -> reduced log-likelihood=" << lastReducedLogLikelihood_);
  return Point(1, lastReducedLogLikelihood_);
}


/* Compute the gradient of the reduced log-likelihood wrt the optimization parameters */
Point GaussianProcessFitter::computeReducedLogLikelihoodGradient(const Point & parameters)
{
  // Check that the parameters have a size compatible with the covariance model
  if (parameters.getSize() != reducedCovarianceModel_.getParameter().getSize())
    throw InvalidArgumentException(HERE) << "In GaussianProcessFitter::computeReducedLogLikelihoodGradient, could not compute the reduced log-likelihood gradient,"
                                         << " covariance model requires an argument of size " << reducedCovarianceModel_.getParameter().getSize()
                                         << " but here we got " << parameters.getSize();
  if (method_ != GaussianProcessFitterResult::LAPACK)
    throw NotYetImplementedException(HERE) << "In GaussianProcessFitter::computeReducedLogLikelihoodGradient, the HMAT method is not supported";

  const UnsignedInteger size = inputSample_.getSize();
  const UnsignedInteger outputDimension = reducedCovarianceModel_.getOutputDimension();
  const UnsignedInteger totalSize = size * outputDimension;
  const UnsignedInteger covarianceParameterSize = reducedCovarianceModel_.getParameter().getSize();
  // If the amplitude is deduced from the other parameters, work with
  // the correlation function. Save model state to restore after the sweep.
  const Point savedParameter(reducedCovarianceModel_.getParameter());
  const Point savedAmplitude(reducedCovarianceModel_.getAmplitude());
  if (analyticalAmplitude_) reducedCovarianceModel_.setAmplitude(Point(1, 1.0));
  reducedCovarianceModel_.setParameter(parameters);

  // Forward sweep, as in computeLapackLogDeterminantCholesky()
  CovarianceMatrix C(reducedCovarianceModel_.discretize(inputSample_));
  if (noise_.getSize() > 0)
  {
    UnsignedInteger shift = 0;
    for (UnsignedInteger k = 0; k < size; ++k)
    {
      for (UnsignedInteger j = 0; j < outputDimension; ++j)
        for (UnsignedInteger i = j; i < outputDimension; ++i)
          C(shift + i, shift + j) += noise_[k](i, j);
      shift += outputDimension;
    }
  }
  const TriangularMatrix L(C.computeRegularizedCholesky());
  const Point y(outputSample_.getImplementation()->getData());
  Point rho0(L.solveLinearSystem(y));
  // If trend to estimate: use a local variable, do not mutate beta_
  Matrix Phi;
  Point rho(rho0);
  Point beta;
  if (basis_.getSize() > 0)
  {
    Phi = L.solveLinearSystem(F_);
    beta = Phi.solveLinearSystem(rho0);
    rho = rho0 - Phi * beta;
  }
  // Squared norm of the residual. In the analytical amplitude case, this is
  // s = ||rho||^2 (before the scaling by sigma) and the weight of the
  // quadratic term is w = N/s, see the reverse sweep below.
  const Scalar s = rho.normSquare();
  if (analyticalAmplitude_ && s == 0.0)
  {
    // The trend perfectly fits the data: the gradient is zero for all parameters.
    reducedCovarianceModel_.setParameter(savedParameter);
    reducedCovarianceModel_.setAmplitude(savedAmplitude);
    return Point(covarianceParameterSize, 0.0);
  }
  const Scalar w = analyticalAmplitude_ ? static_cast<Scalar>(size) / s : 1.0;

  // Reverse sweep
  // LBar from the log-determinant term: diag += 2/L_ii
  Matrix LBar(totalSize, totalSize);
  for (UnsignedInteger i = 0; i < totalSize; ++i)
    LBar(i, i) = 2.0 / L(i, i);
  // LBar from the quadratic term rho^T rho, weighted by w
  const Point rhoBar(rho * (2.0 * w));
  if (basis_.getSize() > 0)
  {
    const UnsignedInteger basisSize = beta.getSize();
    // PhiBar = -rhoBar beta^T
    Matrix PhiBar(totalSize, basisSize);
    for (UnsignedInteger i = 0; i < totalSize; ++i)
      for (UnsignedInteger j = 0; j < basisSize; ++j)
        PhiBar(i, j) = -rhoBar[i] * beta[j];
    // betaBar = -Phi^T rhoBar, then z = S^{-1} betaBar with S = Phi^T Phi
    const Point betaBar(-1.0 * (Phi.transpose() * rhoBar));
    const Matrix S(Phi.transpose() * Phi);
    const Point z(S.solveLinearSystem(betaBar));
    // SBar = -z beta^T
    Matrix SBar(basisSize, basisSize);
    for (UnsignedInteger i = 0; i < basisSize; ++i)
      for (UnsignedInteger j = 0; j < basisSize; ++j)
        SBar(i, j) = -z[i] * beta[j];
    // PhiBar += rho0 z^T
    for (UnsignedInteger i = 0; i < totalSize; ++i)
      for (UnsignedInteger j = 0; j < basisSize; ++j)
        PhiBar(i, j) += rho0[i] * z[j];
    // rho0Bar = rhoBar + Phi z
    Point rho0Bar(rhoBar + Phi * z);
    // PhiBar += Phi (SBar + SBar^T)
    PhiBar = PhiBar + Phi * (SBar + SBar.transpose());
    // Phi = L^{-1} F: LBar += -L^{-T} PhiBar Phi^T
    const Matrix PhiBarTmp(L.transpose().solveLinearSystem(PhiBar));
    LBar = LBar - PhiBarTmp * Phi.transpose();
    // rho0 = L^{-1} y: LBar += -L^{-T} rho0Bar rho0^T
    const Point rho0BarTmp(L.transpose().solveLinearSystem(rho0Bar));
    for (UnsignedInteger i = 0; i < totalSize; ++i)
      for (UnsignedInteger j = 0; j < totalSize; ++j)
        LBar(i, j) -= rho0BarTmp[i] * rho0[j];
  }
  else
  {
    // rho0 = L^{-1} y: LBar += -L^{-T} rhoBar rho^T
    const Point rho0BarTmp(L.transpose().solveLinearSystem(rhoBar));
    for (UnsignedInteger i = 0; i < totalSize; ++i)
      for (UnsignedInteger j = 0; j < totalSize; ++j)
        LBar(i, j) -= rho0BarTmp[i] * rho0[j];
  }
  // CB = cholAdjoint(L, LBar), then the gradient is
  // -0.5 * tr(CB dC/dtheta) summed over the lower triangle of C
  const Matrix CB(cholAdjoint(L, LBar));

  // Gradient wrt the active covariance parameters
  Point gradient(covarianceParameterSize, 0.0);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    for (UnsignedInteger j = 0; j <= i; ++j)
    {
      const Matrix dk(reducedCovarianceModel_.parameterGradient(inputSample_[i], inputSample_[j]));
      for (UnsignedInteger a = 0; a < outputDimension; ++a)
      {
        const UnsignedInteger maxB = (i == j) ? a : outputDimension - 1;
        for (UnsignedInteger b = 0; b <= maxB; ++b)
        {
          const Scalar coef = -0.5 * CB(i * outputDimension + a, j * outputDimension + b);
          if (coef != 0.0)
          {
            const UnsignedInteger column = b * outputDimension + a;
            for (UnsignedInteger k = 0; k < covarianceParameterSize; ++k)
              gradient[k] += coef * dk(k, column);
          }
        }
      }
    }
  }
  // Restore model state that was temporarily changed for the sweep
  reducedCovarianceModel_.setParameter(savedParameter);
  reducedCovarianceModel_.setAmplitude(savedAmplitude);
  return gradient;
}

Scalar GaussianProcessFitter::computeLapackLogDeterminantCholesky()
{
  // Using the hypothesis that parameters = scale & model writes : C(s,t) = diag(sigma) * R(s,t) * diag(sigma) with R a correlation function
  LOGDEBUG(OSS(false) << "Compute the LAPACK log-determinant of the Cholesky factor for covariance=" << reducedCovarianceModel_);

  LOGDEBUG("Discretize the covariance model");
  CovarianceMatrix C(reducedCovarianceModel_.discretize(inputSample_));

  if (noise_.getSize() > 0)
  {
    LOGDEBUG("Add noise to the covariance matrix");
    UnsignedInteger shift = 0;
    const UnsignedInteger size = inputSample_.getSize();
    const UnsignedInteger outputDimension = reducedCovarianceModel_.getOutputDimension();
    for (UnsignedInteger k = 0; k < size; ++ k)
    {
      for (UnsignedInteger j = 0; j < outputDimension; ++ j)
        for (UnsignedInteger i = j; i < outputDimension; ++ i)
          C(shift + i, shift + j) += noise_[k](i, j);
      shift += outputDimension;
    }
  }

  if (C.getDimension() < 20)
    LOGDEBUG(OSS(false) << "C=\n" << C);
  LOGDEBUG("Compute the Cholesky factor of the covariance matrix");
  covarianceCholeskyFactor_ = C.computeRegularizedCholesky();

  // y corresponds to output data
  const Point y(outputSample_.getImplementation()->getData());
  LOGDEBUG(OSS(false) << "y=" << y);
  // rho = L^{-1}y
  LOGDEBUG("Solve L.rho = y");
  rho_ = covarianceCholeskyFactor_.solveLinearSystem(y);
  LOGDEBUG(OSS(false) << "rho_=L^{-1}y=" << rho_);
  // If trend to estimate
  if (basis_.getSize() > 0)
  {
    // Phi = L^{-1}F
    LOGDEBUG("Solve L.Phi = F");
    LOGDEBUG(OSS(false) << "F_=\n" << F_);
    Matrix Phi(covarianceCholeskyFactor_.solveLinearSystem(F_));
    LOGDEBUG(OSS(false) << "Phi=\n" << Phi);
    LOGDEBUG("Solve min_beta||Phi.beta - rho||^2");
    beta_ = Phi.solveLinearSystem(rho_);
    LOGDEBUG(OSS(false) << "beta_=" << beta_);
    LOGDEBUG("Update rho");
    rho_ -= Phi * beta_;
    LOGDEBUG(OSS(false) << "rho_=L^{-1}y-L^{-1}F.beta=" << rho_);
  }
  LOGDEBUG("Compute log(|det(L)|)=log(sqrt(|det(C)|))");
  Scalar logDetL = 0.0;
  for (UnsignedInteger i = 0; i < covarianceCholeskyFactor_.getDimension(); ++i )
  {
    const Scalar lii = covarianceCholeskyFactor_(i, i);
    if (lii <= 0.0) return SpecFunc::LowestScalar;
    logDetL += log(lii);
  }
  LOGDEBUG(OSS(false) << "logDetL=" << logDetL);
  return 2.0 * logDetL;
}

Scalar GaussianProcessFitter::computeHMatLogDeterminantCholesky()
{
  // Using the hypothesis that parameters = scale & model writes : C(s,t) = \sigma^2 * R(s,t) with R a correlation function
  LOGDEBUG(OSS(false) << "Compute the HMAT log-determinant of the Cholesky factor for covariance=" << reducedCovarianceModel_);

  if (noise_.getSize() > 0)
    throw NotYetImplementedException(HERE) << "Noise is not be handled with HMAT method";

  const UnsignedInteger covarianceDimension = reducedCovarianceModel_.getOutputDimension();

  HMatrixFactory hmatrixFactory;
  HMatrixParameters hmatrixParameters;

  covarianceCholeskyFactorHMatrix_ = hmatrixFactory.build(inputSample_, covarianceDimension, true, hmatrixParameters);
  if (covarianceDimension == 1)
  {
    CovarianceAssemblyFunction simple(reducedCovarianceModel_, inputSample_);
    covarianceCholeskyFactorHMatrix_.assemble(simple, 'L');
  }
  else
  {
    CovarianceBlockAssemblyFunction block(reducedCovarianceModel_, inputSample_);
    covarianceCholeskyFactorHMatrix_.assemble(block, 'L');
  }
  // Factorize
  covarianceCholeskyFactorHMatrix_.factorize(hmatrixParameters.getFactorizationMethod());
  // y corresponds to output data
  // The PersistentCollection is returned as Point with the right memory map
  const Point y(outputSample_.getImplementation()->getData());
  // rho = L^{-1}y
  LOGDEBUG("Solve L.rho = y");
  rho_ = covarianceCholeskyFactorHMatrix_.solveLower(y);
  // If trend to estimate
  if (basis_.getSize() > 0)
  {
    // Phi = L^{-1}F
    LOGDEBUG("Solve L.Phi = F");
    const Matrix Phi(covarianceCholeskyFactorHMatrix_.solveLower(F_));
    LOGDEBUG("Solve min_beta||Phi.beta - rho||^2");
    beta_ = Phi.solveLinearSystem(rho_);
    rho_ -= Phi * beta_;
  }
  LOGDEBUG("Compute log(sqrt(|det(C)|)) = log(|det(L)|)");
  Scalar logDetL = 0.0;
  try
  {
    logDetL = covarianceCholeskyFactorHMatrix_.computeLogDeterminant();
    return 2.0 * logDetL;
  }
  catch (const InternalException & exception)
  {
    LOGDEBUG(OSS(false) << "Undefined log-determinant: " << exception.what());
    return SpecFunc::LowestScalar;
  }
}

Scalar GaussianProcessFitter::computeHODLRLogDeterminantCholesky()
{
  LOGDEBUG(OSS(false) << "Compute the HODLR log-determinant of the Cholesky factor for covariance=" << reducedCovarianceModel_);

  if (noise_.getSize() > 0)
    throw NotYetImplementedException(HERE) << "Noise is not handled with HODLR method";

  const UnsignedInteger covarianceDimension = reducedCovarianceModel_.getOutputDimension();

  HODLRMatrixParameters parameters;
  HODLRMatrixFactory factory;
  covarianceCholeskyFactorHODLR_ = factory.build(inputSample_, covarianceDimension, true, parameters);

  HODLRCovarianceAssemblyFunction evaluator(reducedCovarianceModel_, inputSample_);
  covarianceCholeskyFactorHODLR_.assemble(evaluator, 'L');
  covarianceCholeskyFactorHODLR_.applyNugget();
  covarianceCholeskyFactorHODLR_.factorize();

  // y corresponds to output data
  const Point y(outputSample_.getImplementation()->getData());
  // Compute C^{-1} y via full solve
  LOGDEBUG("Solve C^{-1} y via HODLR");
  Point Cinv_y(covarianceCholeskyFactorHODLR_.solve(y));

  if (basis_.getSize() > 0)
  {
    // Compute C^{-1} F
    LOGDEBUG("Solve C^{-1} F via HODLR");
    Matrix Cinv_F(covarianceCholeskyFactorHODLR_.solve(F_));
    // Normal equations: (F^T C^{-1} F) beta = F^T C^{-1} y
    LOGDEBUG("Solve normal equations for beta");
    const Matrix FtCinvF(F_.transpose() * Cinv_F);
    Point FtCinv_y(F_.transpose() * Cinv_y);
    beta_ = FtCinvF.solveLinearSystem(FtCinv_y);
    // Residual
    Point residual(y - F_ * beta_);
    // Quadratic form: residual^T C^{-1} residual
    Point Cinv_residual(covarianceCholeskyFactorHODLR_.solve(residual));
    lastQuadraticForm_ = residual.dot(Cinv_residual);
    rho_ = residual;
  }
  else
  {
    lastQuadraticForm_ = y.dot(Cinv_y);
    rho_ = y;
  }

  return covarianceCholeskyFactorHODLR_.logDeterminant();
}

/* Optimization solver accessor */
OptimizationAlgorithm GaussianProcessFitter::getOptimizationAlgorithm() const
{
  return solver_;
}

void GaussianProcessFitter::setOptimizationAlgorithm(const OptimizationAlgorithm & solver)
{
  solver_ = solver;
  reset();
}

/* Optimize parameters flag accessor */
Bool GaussianProcessFitter::getOptimizeParameters() const
{
  return optimizeParameters_;
}

void GaussianProcessFitter::setOptimizeParameters(const Bool optimizeParameters)
{
  if (optimizeParameters != optimizeParameters_)
  {
    optimizeParameters_ = optimizeParameters;
    // Here we have to call setCovarianceModel() as it computes reducedCovarianceModel from covarianceModel_ in a way influenced by optimizeParameters_ flag.
    setCovarianceModel(covarianceModel_);
  }
}

/* Accessor to optimization bounds */
void GaussianProcessFitter::setOptimizationBounds(const Interval & optimizationBounds)
{
  if (!(optimizationBounds.getDimension() == optimizationBounds_.getDimension())) throw InvalidArgumentException(HERE) << "Error: expected bounds of dimension=" << optimizationBounds_.getDimension() << ", got dimension=" << optimizationBounds.getDimension();
  optimizationBounds_ = optimizationBounds;
  reset();
}

Interval GaussianProcessFitter::getOptimizationBounds() const
{
  return optimizationBounds_;
}

/* String converter */
String GaussianProcessFitter::__repr__() const
{
  OSS oss;
  oss << "class=" << getClassName()
      << ", inputSample=" << inputSample_
      << ", outputSample=" << outputSample_
      << ", basis=" << basis_
      << ", covarianceModel=" << covarianceModel_
      << ", reducedCovarianceModel=" << reducedCovarianceModel_
      << ", solver=" << solver_
      << ", optimizeParameters=" << optimizeParameters_;
  return oss;
}


GaussianProcessFitterResult GaussianProcessFitter::getResult()
{
  if (!hasRun_) run();
  return result_;
}


Function GaussianProcessFitter::getReducedLogLikelihoodFunction()
{
  computeF();
  MemoizeFunction logLikelihood(ReducedLogLikelihoodEvaluation(*this));
  // The analytic gradient is only implemented for the LAPACK backend.
  // With HMAT, rely on the default finite-difference gradient.
  if (method_ == GaussianProcessFitterResult::LAPACK)
    logLikelihood.setGradient(ReducedLogLikelihoodGradient(*this).clone());
  logLikelihood.enableCache();
  return logLikelihood;
}

void GaussianProcessFitter::initializeMethod()
{
  const String method(ResourceMap::GetAsString("GaussianProcessFitter-LinearAlgebra"));
  if (method == "HMAT")
    setMethod(GaussianProcessFitterResult::HMAT);
  else if (method == "HODLR")
    setMethod(GaussianProcessFitterResult::HODLR);
}

GaussianProcessFitter::LinearAlgebra GaussianProcessFitter::getMethod() const
{
  return method_;
}

void GaussianProcessFitter::reset()
{
  // Reset elements for new computation
  // No need to update F_ as computeF /setBasis are private
  // Same remark for setCovarianceModel & setData
  covarianceCholeskyFactor_ = TriangularMatrix();
  covarianceCholeskyFactorHMatrix_ = HMatrix();
  covarianceCholeskyFactorHODLR_ = HODLRMatrix();
  hasRun_ = false;
  lastReducedLogLikelihood_ = SpecFunc::LowestScalar;
  lastQuadraticForm_ = 0.0;
  beta_ = Point();
  rho_ = Point();
  // The current output Gram matrix
  F_ = Matrix();
}

/* Method accessor (lapack/hmat) - Protected but friend with GaussianProcessFitter class */
void GaussianProcessFitter::setMethod(const LinearAlgebra method)
{
  // First update only if method has changed. It avoids useless reset
  if (method != method_)
  {
    if (method > 2)
      throw InvalidArgumentException(HERE) << "Expecting 0 (LAPACK), 1 (HMAT) or 2 (HODLR)";
    if ((method == GaussianProcessFitterResult::HMAT) && !PlatformInfo::HasFeature("hmat"))
      throw NotYetImplementedException(HERE) << "OpenTURNS has been built without HMat support";
    // Set new method
    method_ = method;
    // reset for new computation
    reset();
  }
}

/* Noise accessor */
void GaussianProcessFitter::setNoise(const CovarianceMatrixCollection & noise)
{
  const UnsignedInteger size = inputSample_.getSize();
  if (noise.getSize() != size) throw InvalidArgumentException(HERE) << "Noise size=" << noise.getSize()  << " does not match sample size=" << size;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    if (noise[i].getDimension() != outputSample_.getDimension())
      throw InvalidArgumentException(HERE) << "The noise must match the output dimension at index " << i;
    if (!noise[i].isPositiveDefinite())
      throw InvalidArgumentException(HERE) << "The noise must be positive semi-definite at index " << i;
  }
  noise_ = noise;

  // If we update noise, we need to reset
  reset();
}

void GaussianProcessFitter::setNoise(const Point & noise)
{
  const UnsignedInteger size = inputSample_.getSize();
  const UnsignedInteger outputDimension = outputSample_.getDimension();
  if (noise.getSize() != size) throw InvalidArgumentException(HERE) << "Noise size=" << noise.getSize()  << " does not match sample size=" << size;
  for (UnsignedInteger i = 0; i < size; ++ i)
    if (!(noise[i] >= 0.0))
      throw InvalidArgumentException(HERE) << "The noise must be nonnegative, got " << noise[i] << " at index " << i;
  noise_.resize(size);
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    CovarianceMatrix noiseMatrix(outputDimension);
    for (UnsignedInteger j = 0; j < outputDimension; ++ j)
      noiseMatrix(j, j) = noise[i];
    noise_[i] = noiseMatrix;
  }

  // If we update noise, we need to reset
  reset();
}

GaussianProcessFitter::CovarianceMatrixCollection GaussianProcessFitter::getNoise() const
{
  return noise_;
}

/* Method save() stores the object through the StorageManager */
void GaussianProcessFitter::save(Advocate & adv) const
{
  MetaModelAlgorithm::save(adv);
  adv.saveAttribute( "covarianceModel_", covarianceModel_ );
  adv.saveAttribute( "reducedCovarianceModel_", reducedCovarianceModel_ );
  adv.saveAttribute( "solver_", solver_ );
  adv.saveAttribute( "optimizationBounds_", optimizationBounds_ );
  adv.saveAttribute( "beta_", beta_ );
  adv.saveAttribute( "rho_", rho_ );
  adv.saveAttribute( "F_", F_ );
  adv.saveAttribute( "result_", result_ );
  adv.saveAttribute( "basis_", basis_ );
  adv.saveAttribute( "covarianceCholeskyFactor_", covarianceCholeskyFactor_ );
  adv.saveAttribute( "keepCholeskyFactor_", keepCholeskyFactor_ );
  UnsignedInteger method  = static_cast<LinearAlgebra>(method_);
  adv.saveAttribute( "method_", method );
  adv.saveAttribute( "hasRun_", hasRun_ );
  adv.saveAttribute( "optimizeParameters_", optimizeParameters_ );
  adv.saveAttribute( "analyticalAmplitude_", analyticalAmplitude_ );
  adv.saveAttribute( "lastReducedLogLikelihood_", lastReducedLogLikelihood_ );
  adv.saveAttribute( "noise_", noise_ );
}


/* Method load() reloads the object from the StorageManager */
void GaussianProcessFitter::load(Advocate & adv)
{
  MetaModelAlgorithm::load(adv);
  adv.loadAttribute( "covarianceModel_", covarianceModel_ );
  adv.loadAttribute( "reducedCovarianceModel_", reducedCovarianceModel_ );
  adv.loadAttribute( "solver_", solver_ );
  adv.loadAttribute( "optimizationBounds_", optimizationBounds_ );
  adv.loadAttribute( "beta_", beta_ );
  adv.loadAttribute( "rho_", rho_ );
  adv.loadAttribute( "F_", F_ );
  adv.loadAttribute( "result_", result_ );
  adv.loadAttribute( "basis_", basis_ );
  adv.loadAttribute( "covarianceCholeskyFactor_", covarianceCholeskyFactor_ );
  adv.loadAttribute( "keepCholeskyFactor_", keepCholeskyFactor_ );
  UnsignedInteger method = 0;
  adv.loadAttribute( "method_", method );
  method_ = static_cast<LinearAlgebra>(method);
  adv.loadAttribute( "hasRun_", hasRun_ );
  adv.loadAttribute( "optimizeParameters_", optimizeParameters_ );
  adv.loadAttribute( "analyticalAmplitude_", analyticalAmplitude_ );
  adv.loadAttribute( "lastReducedLogLikelihood_", lastReducedLogLikelihood_ );
  if (adv.hasAttribute("noise_"))
    adv.loadAttribute( "noise_", noise_ );
}

END_NAMESPACE_OPENTURNS
