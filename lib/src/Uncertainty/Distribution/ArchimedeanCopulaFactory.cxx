//                                               -*- C++ -*-
/**
 *  @brief Base class of the Archimedean copula factories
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
#include "openturns/ArchimedeanCopulaFactory.hxx"
#include "openturns/Brent.hxx"
#include "openturns/Cobyla.hxx"
#include "openturns/Exception.hxx"
#include "openturns/MethodBoundEvaluation.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/TNC.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(ArchimedeanCopulaFactory)
CLASSNAMEINIT(ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation)
CLASSNAMEINIT(ArchimedeanCopulaFactory::MeanLogLikelihoodGradient)

/* Default constructor */
ArchimedeanCopulaFactory::ArchimedeanCopulaFactory() : DistributionFactoryImplementation()
{
  // Nothing to do
}

/* Validate the known parameter and return true with theta set when it is provided */
Bool ArchimedeanCopulaFactory::getKnownTheta(Scalar & theta) const
{
  const Indices known = getKnownParameterIndices();
  const Point knownValues = getKnownParameterValues();
  if (!known.check(1))
    throw InvalidArgumentException(HERE)
        << "Error: the known parameter indices must be in the range [0, 0] and must be different";
  if (knownValues.getSize() != known.getSize())
    throw InvalidArgumentException(HERE) << "Error: known parameters values and indices must have the same size";
  for (UnsignedInteger i = 0; i < known.getSize(); ++i)
    if (known[i] == 0)
    {
      theta = knownValues[i];
      if (!std::isfinite(theta))
        throw InvalidArgumentException(HERE) << "Error: the known theta must be finite, here theta=" << theta;
      return true;
    }
  return false;
}

/* Here is the interface that all derived class must implement */

Distribution ArchimedeanCopulaFactory::build(const Sample &sample) const
{
  if (sample.getSize() == 0)
    throw InvalidArgumentException(HERE)
        << "Error: cannot build an Archimedean copula distribution from an empty sample";
  if (sample.getDimension() != 2)
    throw InvalidArgumentException(HERE)
        << "Error: cannot build an Archimedean copula distribution from a sample of dimension not equal to 2";
  if (SpecFunc::HasNaN(sample))
    throw InvalidArgumentException(HERE)
        << "Error: cannot build an Archimedean copula distribution from a sample containing NaN";
  // A fixed theta supplied through setKnownParameter overrides the fitting
  Scalar knownTheta = 0.0;
  if (getKnownTheta(knownTheta))
  {
    Distribution result(build(Point(1, knownTheta)));
    result.setDescription(sample.getDescription());
    return result;
  }
  const Scalar tau = sample.computeKendallTau().operator()(0, 1);
  const Scalar rhoS = sample.computeSpearmanCorrelation().operator()(0, 1);
  // First stage: invert the relation between Kendall's tau and the parameter.
  // The inversion is closed-form where the family provides one, else Brent
  // searches the root of theta -> KendallTauFromParameter(theta) - tau.
  try
  {
    const Scalar theta = thetaFromKendallTau(tau);
    if (std::isfinite(theta))
    {
      Distribution result(build(Point(1, theta)));
      result.setDescription(sample.getDescription());
      return result;
    }
  }
  catch (const Exception &)
  {
  }
  // Second stage: same with Spearman's rho, which covers the tau-degenerate
  // samples (tau=0 for families whose tau vanishes on a whole interval)
  try
  {
    const Scalar theta = thetaFromSpearman(rhoS);
    if (std::isfinite(theta))
    {
      Distribution result(build(Point(1, theta)));
      result.setDescription(sample.getDescription());
      return result;
    }
  }
  catch (const Exception &)
  {
  }
  // Third stage: maximum log-likelihood
  try
  {
    const Scalar theta = thetaFromMaximumLikelihood(sample);
    if (std::isfinite(theta))
    {
      Distribution result(build(Point(1, theta)));
      result.setDescription(sample.getDescription());
      return result;
    }
  }
  catch (const Exception &exc)
  {
    throw InvalidArgumentException(HERE)
        << "Error: cannot build an Archimedean copula distribution from this sample: the three fitting stages "
           "(Kendall's tau, Spearman's rho, maximum log-likelihood) all failed; last stage: "
        << exc.what();
  }
  throw InvalidArgumentException(HERE) << "Error: the fitting stages returned a non-finite parameter";
}

/* Invert the relation between Kendall's tau and the parameter.
 *
 * The default implementation searches the root of
 * theta -> KendallTauFromParameter(theta) - tau by Brent's method on the box
 * returned by getThetaBounds(); the target must lie in the image of that box.
 * Families whose tau(theta) is analytically invertible, or whose valid
 * parameter range exceeds the optimization box, override this method.
 */
Scalar ArchimedeanCopulaFactory::thetaFromKendallTau(const Scalar tau) const
{
  if (!std::isfinite(tau))
    throw InvalidArgumentException(HERE) << "Error: Kendall's tau must be finite, here tau=" << tau;
  const Function f(bindMethod<ArchimedeanCopulaFactory, Point, Point>(
      *this, &ArchimedeanCopulaFactory::KendallTauFromParameter, 1, 1));
  return solveMonotone(f, tau);
}

/* Invert the relation between Spearman's rho and the parameter */
Scalar ArchimedeanCopulaFactory::thetaFromSpearman(const Scalar rho) const
{
  if (!std::isfinite(rho))
    throw InvalidArgumentException(HERE) << "Error: Spearman's rho must be finite, here rho=" << rho;
  const Function f(bindMethod<ArchimedeanCopulaFactory, Point, Point>(
      *this, &ArchimedeanCopulaFactory::SpearmanCorrelationFromParameter, 1, 1));
  return solveMonotone(f, rho);
}

/* Maximum log-likelihood: TNC when the score is analytical, else Cobyla.
 *
 * The objective is the mean log-likelihood in log space, maximized over the
 * box returned by getThetaBounds().
 */
Scalar ArchimedeanCopulaFactory::thetaFromMaximumLikelihood(const Sample &sample) const
{
  const Point bounds(getThetaBounds());
  const Scalar lower = bounds[0];
  const Scalar upper = bounds[1];
  if (!(lower < upper))
    throw InvalidArgumentException(HERE) << "Error: the parameter bounds must satisfy lower < upper, here [" << lower
                                         << ", " << upper << "]";
  if (!std::isfinite(lower) || !std::isfinite(upper))
    throw InvalidArgumentException(HERE) << "Error: the parameter bounds must be finite, here [" << lower << ", "
                                         << upper << "]";
  // The likelihood stage must not depend on the marginal scales: fit on
  // rank-based pseudo-observations strictly inside (0, 1)
  const Sample pseudoSample((sample.rank() + 0.5) / (1.0 * sample.getSize()));
  MeanLogLikelihoodEvaluation evaluation(*this, pseudoSample);
  // The mean log-likelihood can be -inf (clamped to -1e300) on part of the box:
  // scan a grid so that the solver starts from a point with a finite value
  const UnsignedInteger grid = 129;
  Scalar gridMax = -SpecFunc::Infinity;
  Scalar gridArgMax = lower;
  for (UnsignedInteger i = 0; i < grid; ++i)
  {
    const Scalar theta = lower + (upper - lower) * 1.0 * i / (grid - 1);
    if (theta == 0.0)
      continue; // the parameter space may exclude 0
    const Scalar value = evaluation(Point(1, theta))[0];
    if (value > gridMax)
    {
      gridMax = value;
      gridArgMax = theta;
    }
  }
  // Cobyla needs an interior starting point: nudge a boundary grid maximum
  // inside the box
  Scalar startTheta = gridArgMax;
  if (startTheta >= upper)
    startTheta = upper - (upper - lower) / 1.0 * (1.0 / grid);
  else if (startTheta <= lower)
    startTheta = lower + (upper - lower) / 1.0 * (1.0 / grid);
  const Point start(1, startTheta);
  // Probe the analytical score: its presence selects the TNC solver
  Bool hasAnalyticalScore = true;
  try
  {
    MeanLogLikelihoodGradientFromParameter(start, pseudoSample);
  }
  catch (const Exception &)
  {
    hasAnalyticalScore = false;
  }
  Function objective(evaluation);
  if (hasAnalyticalScore)
  {
    MeanLogLikelihoodGradient gradient(*this, pseudoSample);
    objective.setGradient(Gradient(gradient));
  }
  OptimizationProblem problem(objective);
  problem.setMinimization(false);
  problem.setBounds(Interval(lower, upper));
  Point theta;
  if (hasAnalyticalScore)
  {
    TNC solver(problem);
    solver.setStartingPoint(start);
    solver.run();
    theta = solver.getResult().getOptimalPoint();
  }
  else
  {
    Cobyla solver(problem);
    solver.setStartingPoint(start);
    solver.run();
    theta = solver.getResult().getOptimalPoint();
  }
  if (!std::isfinite(theta[0]))
    throw InvalidArgumentException(HERE) << "Error: the maximum log-likelihood stage returned a non-finite parameter";
  // the solver may return a boundary value one ulp outside of the box
  const Scalar fitted = std::min(std::max(theta[0], lower), upper);
  // a penalty-only optimum (the true mean log-likelihood is -inf at the fitted
  // parameter) is not a successful fit
  const Point value(MeanLogLikelihoodFromParameter(Point(1, fitted), pseudoSample));
  if (!std::isfinite(value[0]) || value[0] <= -1.0e299)
    throw InvalidArgumentException(HERE)
        << "Error: the maximum log-likelihood stage found no parameter with a finite mean log-likelihood";
  return fitted;
}

/* Default mean log-likelihood gradient: not provided, so the derived factory
 * overrides it when the score is analytical
 */
Point ArchimedeanCopulaFactory::MeanLogLikelihoodGradientFromParameter(const Point &, const Sample &) const
{
  throw InvalidArgumentException(HERE) << "Error: this factory provides no analytical score";
}

/* Solve f(theta)=target for a monotone f on the box getThetaBounds(), by Brent */
Scalar ArchimedeanCopulaFactory::solveMonotone(const Function &f, const Scalar target) const
{
  // The relation between the parameter and the fitting criterion is monotone on
  // the box returned by getThetaBounds(): when the target lies inside the image
  // of the box, its endpoints bracket the root and Brent interpolates
  const Point bounds(getThetaBounds());
  const Scalar lower = bounds[0];
  const Scalar upper = bounds[1];
  if (!(lower < upper))
    throw InvalidArgumentException(HERE) << "Error: the parameter bounds must satisfy lower < upper, here [" << lower
                                         << ", " << upper << "]";
  const Scalar fLower = f(Point(1, lower))[0];
  const Scalar fUpper = f(Point(1, upper))[0];
  if (fLower <= fUpper)
  {
    if (!(fLower <= target && target <= fUpper))
      throw InvalidArgumentException(HERE)
          << "Error: the target value " << target
          << " is outside the range of the relation between the parameter and the fitting criterion";
    Brent solver(ResourceMap::GetAsScalar("ArchimedeanCopulaFactory-AbsolutePrecision"),
                 ResourceMap::GetAsScalar("ArchimedeanCopulaFactory-RelativePrecision"),
                 ResourceMap::GetAsScalar("ArchimedeanCopulaFactory-ResidualPrecision"),
                 ResourceMap::GetAsUnsignedInteger("ArchimedeanCopulaFactory-MaximumIteration"));
    return solver.solve(f, target, lower, upper, fLower, fUpper);
  }
  if (!(fUpper <= target && target <= fLower))
    throw InvalidArgumentException(HERE)
        << "Error: the target value " << target
        << " is outside the range of the relation between the parameter and the fitting criterion";
  Brent solver(ResourceMap::GetAsScalar("ArchimedeanCopulaFactory-AbsolutePrecision"),
               ResourceMap::GetAsScalar("ArchimedeanCopulaFactory-RelativePrecision"),
               ResourceMap::GetAsScalar("ArchimedeanCopulaFactory-ResidualPrecision"),
               ResourceMap::GetAsUnsignedInteger("ArchimedeanCopulaFactory-MaximumIteration"));
  return solver.solve(f, target, upper, lower, fUpper, fLower);
}

/* Wrapper of the mean log-likelihood as an OptimizationProblem objective */
ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation::MeanLogLikelihoodEvaluation(
    const ArchimedeanCopulaFactory &factory, const Sample &sample)
    : factory_(factory), sample_(sample)
{
}

Point ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation::operator()(const Point &input) const
{
  // the solver may evaluate the objective outside of the box
  const Point bounds(factory_.getThetaBounds());
  const Point clamped(1, std::min(std::max(input[0], bounds[0]), bounds[1]));
  const Point value(factory_.MeanLogLikelihoodFromParameter(clamped, sample_));
  // A parameter value giving a null density yields -inf: clamp it to a finite
  // penalty so that the solver sees a finite objective everywhere
  if (!std::isfinite(value[0]))
    return Point(1, value[0] > 0.0 ? 1.0e300 : -1.0e300);
  return value;
}

EvaluationImplementation *ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation::clone() const
{
  return new MeanLogLikelihoodEvaluation(*this);
}

UnsignedInteger ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation::getInputDimension() const { return 1; }

UnsignedInteger ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation::getOutputDimension() const { return 1; }

String ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation::__repr__() const
{
  return OSS(true) << "class=" << GetClassName();
}

/* Wrapper of the analytical score as the gradient of the objective */
ArchimedeanCopulaFactory::MeanLogLikelihoodGradient::MeanLogLikelihoodGradient(const ArchimedeanCopulaFactory &factory,
                                                                               const Sample &sample)
    : factory_(factory), sample_(sample)
{
}

Matrix ArchimedeanCopulaFactory::MeanLogLikelihoodGradient::gradient(const Point &input) const
{
  // the solver may evaluate the gradient outside of the box
  const Point bounds(factory_.getThetaBounds());
  const Point clamped(1, std::min(std::max(input[0], bounds[0]), bounds[1]));
  return Matrix(1, 1, Point(1, factory_.MeanLogLikelihoodGradientFromParameter(clamped, sample_)[0]));
}

GradientImplementation *ArchimedeanCopulaFactory::MeanLogLikelihoodGradient::clone() const
{
  return new MeanLogLikelihoodGradient(*this);
}

UnsignedInteger ArchimedeanCopulaFactory::MeanLogLikelihoodGradient::getInputDimension() const { return 1; }

String ArchimedeanCopulaFactory::MeanLogLikelihoodGradient::__repr__() const
{
  return OSS(true) << "class=" << GetClassName();
}

END_NAMESPACE_OPENTURNS