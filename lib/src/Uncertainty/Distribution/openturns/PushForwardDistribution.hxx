//                                               -*- C++ -*-
/**
 *  @brief The PushForwardDistribution distribution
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
#ifndef OPENTURNS_PUSHFORWARDDISTRIBUTION_HXX
#define OPENTURNS_PUSHFORWARDDISTRIBUTION_HXX

#include <memory>
#include "openturns/DistributionImplementation.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/Function.hxx"
#include "openturns/Interval.hxx"
#include "openturns/Solver.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class PushForwardDistribution
 *
 * The push-forward distribution distribution is the distribution of
 * Y = f(X) where X is an absolutely continuous random vector and f is
 * a deterministic function.
 */
class OT_API PushForwardDistribution
  : public DistributionImplementation
{
  CLASSNAME
public:

  /** Range computation mode */
  enum RangeMode
  {
    SAMPLING = 0,
    OPTIMIZATION = 1,
    USER = 2
  };

  /** Default constructor */
  PushForwardDistribution();

  /** Parameters constructor */
  PushForwardDistribution(const Function & function,
                          const Distribution & antecedent);

  /** Comparison operator */
  using DistributionImplementation::operator ==;
  Bool operator ==(const PushForwardDistribution & other) const;
protected:
  Bool equals(const DistributionImplementation & other) const override;
public:

  /** String converter */
  String __repr__() const override;
  String __str__(const String & offset = "") const override;

  /* Interface inherited from Distribution */

  /** Virtual constructor */
  PushForwardDistribution * clone() const override;

  /** Get one realization of the distribution */
  Point getRealization() const override;

  /** Get the PDF of the distribution */
  using DistributionImplementation::computePDF;
  Scalar computePDF(const Point & point) const override;

  /** Get the marginal distributions */
  Distribution getMarginal(const UnsignedInteger i) const override;
  Distribution getMarginal(const Indices & indices) const override;

  /** Get the CDF of the distribution */
  using DistributionImplementation::computeCDF;
  Scalar computeCDF(const Point & point) const override;

  /** Get the probability content of an interval */
  using DistributionImplementation::computeProbability;
  Scalar computeProbability(const Interval & interval) const override;

  /** Quantile computation for dimension=1 */
  Scalar computeScalarQuantile(const Scalar prob,
                               const Bool tail = false) const override;

  /** Parameters value and description accessor */
  PointWithDescriptionCollection getParametersCollection() const override;
  using DistributionImplementation::setParametersCollection;
  void setParametersCollection(const PointCollection & parametersCollection) override;

  /** Parameters value accessors */
  void setParameter(const Point & parameter) override;
  Point getParameter() const override;

  /** Parameters description accessor */
  Description getParameterDescription() const override;

  /* Interface specific to PushForwardDistribution */

  /** Function accessor */
  void setFunction(const Function & function);
  Function getFunction() const;

  /** Antecedent accessor */
  void setAntecedent(const Distribution & antecedent);
  Distribution getAntecedent() const;

  /** Tell if the distribution is continuous */
  Bool isContinuous() const override;

  /** Tell if the distribution is discrete */
  Bool isDiscrete() const override;

  /** Set the solver used to invert the function */
  void setSolver(const Solver & solver);
  Solver getSolver() const;

  /** Range computation mode accessor */
  void setRangeMode(const RangeMode rangeMode);
  RangeMode getRangeMode() const;

  /** User supplied range accessor, switches to USER mode */
  void setRange(const Interval & range) override;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

protected:

  /** Compute the mean of the distribution */
  void computeMean() const override;

  /** Compute the covariance of the distribution */
  void computeCovariance() const override;

  /** Compute the numerical range of the distribution given the parameters values */
  void computeRange() override;

  /** Compute the range in SAMPLING mode */
  void computeRangeBySampling();

  /** Compute the range in OPTIMIZATION mode */
  void computeRangeByOptimization();

private:

  /** Set the function and antecedent with check */
  void setFunctionAndAntecedent(const Function & function,
                                const Distribution & antecedent);

  /** Build the finite search box in the support of the antecedent used to
      detect the preimages: the range when its bounds are finite, else
      quantile-clipped bounds */
  Interval buildSearchInterval() const;

  /** Return the cached search box, building it lazily when needed */
  const Interval & getSearchInterval() const;

  /** Lazily build the univariate CompositeDistribution used to evaluate the
      CDF and the interval probabilities when the function maps R to R */
  Distribution getUnivariateCDFDistribution() const;

  /** Find all the preimages of the given point, i.e. all the roots of the
      residual function r(u) = f(u) - point, by a damped Newton solver with
      step control started from a decomposition of the search box: sign
      changes and local minima of the residual in dimension one,
      low-discrepancy multi-start in higher dimensions */
  PointCollection findPreimages(const Function & residualFunction) const;

  /** Compute the PDF in the co-area case, i.e. when the output dimension of
      the function is smaller than its input dimension: the density at a point
      is the integral of the antecedent density along the fibre f(u) = point,
      divided by the p-dimensional Jacobian, i.e. the product of the singular
      values of the p x n Jacobian matrix. Only an affine function is
      supported; the fibre may have any dimension n - p >= 1 */
  Scalar computePDFByCoArea(const Point & point) const;

  /** Compute the PDF for an affine function when the output dimension is
      greater than or equal to the input dimension: the constant Jacobian
      matrix is decomposed once by a full SVD to solve the preimage system
      directly, check membership of the image and handle rank deficient maps
      through the affine fibre. The density is the change-of-variables ratio
      for the unique preimage when the Jacobian has full column rank */
  Scalar computePDFByLinearPreimage(const Point & point) const;

  /** Compute the PDF in the scalar nonlinear co-area case
      f: R^2 -> R, by triangulating the search box, locating the level set
      f(x) = point through its crossings of the mesh edges, and integrating
      the antecedent density along the resulting segments. The affine co-area
      path above remains the dedicated exact implementation. */
  Scalar computePDFByNonlinearCoArea(const Point & point) const;

  /** Compute the PDF in the scalar nonlinear co-area case f: R^3 -> R, by
      tetrahedralising the search box, locating the level surface through its
      crossings of the tetrahedron edges, triangulating the resulting
      polygons and integrating the antecedent density divided by the gradient
      norm over the surface with SimplicialCubature. */
  Scalar computePDFByNonlinearCoAreaSurface(const Point & point) const;

  /** Compute the PDF in the nonlinear co-area case f: R^n -> R^(n-1),
      n >= 3, by simplicialising the search box and locating the curve where
      the n - 1 level hypersurfaces intersect. The co-area factor is the
      (n - 1)-dimensional Jacobian of f, i.e. the norm of the generalized
      cross product of its n - 1 gradient vectors, and the antecedent density
      is integrated along the resulting segments. The same implementation
      covers R^3 -> R^2 and R^4 -> R^3. */
  Scalar computePDFByNonlinearCoAreaCurve(const Point & point) const;

  /** Solve r(u) = 0 by damped Newton with step control from the given
      starting point; returns the root if converged within tolerance, an
      empty point otherwise */
  Point dampedNewton(const Function & residualFunction,
                     const Point & startingPoint) const;

  /** The function through which the antecedent is pushed */
  Function function_;

  /** The antecedent distribution */
  Distribution antecedent_;

  /** Cached search box in the support of the antecedent, where the preimages
      of a point are sought. It only depends on the antecedent, hence it is
      computed once by setFunctionAndAntecedent() instead of at each PDF
      evaluation */
  mutable Interval searchInterval_;

  /** Whether searchInterval_ has been built from the current antecedent */
  mutable Bool searchIntervalComputed_;

  /** Solver used to invert the function */
  Solver solver_;

  /** Cached univariate CompositeDistribution for the CDF and interval
      probabilities; reset when the function or the antecedent changes */
  mutable std::shared_ptr<Distribution> univariateCDFDistribution_;

  /** Antecedent probability mass of the clipped support of the cached
      univariate CompositeDistribution; equal to one for a finite support */
  mutable Scalar univariateCDFAntecedentMass_;

  /** Way the range of the distribution is computed */
  RangeMode rangeMode_;

  /** Range supplied by the user in USER mode */
  Interval userRange_;

  /** Whether a range has been supplied by the user */
  Bool hasUserRange_;
}; /* class PushForwardDistribution */


END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_PUSHFORWARDDISTRIBUTION_HXX */
