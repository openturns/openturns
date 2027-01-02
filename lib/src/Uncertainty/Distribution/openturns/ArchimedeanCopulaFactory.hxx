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
#ifndef OPENTURNS_ARCHIMEDEANCOPULAFACORY_HXX
#define OPENTURNS_ARCHIMEDEANCOPULAFACORY_HXX

#include "openturns/DistributionFactoryImplementation.hxx"
#include "openturns/EvaluationImplementation.hxx"
#include "openturns/GradientImplementation.hxx"
#include "openturns/Point.hxx"
#include "openturns/Sample.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class ArchimedeanCopulaFactory
 *
 * Base class of the one-parameter Archimedean copula factories. It
 * implements the three-stage fitting cascade shared by the families:
 * Kendall's tau, then Spearman's rho, then the maximum log-likelihood.
 * The derived factory supplies the family-specific relations
 * theta -> tau(theta), theta -> rho_S(theta) and the mean log-likelihood
 * (and, when the score is analytical, its gradient) through the hooks
 * below; the trial copulas are built by the derived factory's
 * buildAsXCopula(const Point&) methods.
 */
class OT_API ArchimedeanCopulaFactory : public DistributionFactoryImplementation
{
  CLASSNAME
public:
  /** Default constructor */
  ArchimedeanCopulaFactory();

  /** Virtual constructor */
  ArchimedeanCopulaFactory *clone() const override = 0;

  /* Here is the interface that all derived class must implement */
  using DistributionFactoryImplementation::build;

  /** Build a distribution from a sample using the fitting cascade */
  Distribution build(const Sample &sample) const override;

  /** Build a distribution from the parameter values */
  Distribution build(const Point &parameters) const override = 0;

  /** Build a distribution with the default parameter */
  Distribution build() const override = 0;

  /** Bounds of the parameter, used by the maximum likelihood stage */
  virtual Point getThetaBounds() const = 0;

  /** Kendall's tau of the copula whose parameter is theta */
  virtual Point KendallTauFromParameter(const Point &theta) const = 0;

  /** Spearman's rho of the copula whose parameter is theta */
  virtual Point SpearmanCorrelationFromParameter(const Point &theta) const = 0;

  /** Mean log-likelihood of the sample under the copula of parameter theta,
   * evaluated in log space: computeLogPDF(sample).computeMean()
   */
  virtual Point MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const = 0;

  /** Gradient of MeanLogLikelihoodFromParameter with respect to theta.
   * The default implementation throws: the derived factory overrides it when
   * the score is analytical, in which case the maximum likelihood stage uses
   * the TNC solver instead of Cobyla.
   */
  virtual Point MeanLogLikelihoodGradientFromParameter(const Point &theta, const Sample &sample) const;

  /** Invert the relation between Kendall's tau and the parameter.
   * Closed-form or family-specific where overridden, else Brent on the hook
   * above over the box returned by getThetaBounds().
   */
  virtual Scalar thetaFromKendallTau(const Scalar tau) const;

  /** Invert the relation between Spearman's rho and the parameter */
  virtual Scalar thetaFromSpearman(const Scalar rho) const;

  /** Maximum log-likelihood: TNC when the score is analytical, else Cobyla */
  virtual Scalar thetaFromMaximumLikelihood(const Sample &sample) const;

protected:
  /** Return true and set theta when a valid known parameter is set */
  Bool getKnownTheta(Scalar & theta) const;

  /** Wrapper of the mean log-likelihood as an OptimizationProblem objective */
  class MeanLogLikelihoodEvaluation : public EvaluationImplementation
  {
    CLASSNAME
  public:
    MeanLogLikelihoodEvaluation(const ArchimedeanCopulaFactory &factory, const Sample &sample);

    Point operator()(const Point &input) const override;

    EvaluationImplementation *clone() const override;

    UnsignedInteger getInputDimension() const override;

    UnsignedInteger getOutputDimension() const override;

    String __repr__() const override;

  private:
    const ArchimedeanCopulaFactory &factory_;

    const Sample &sample_;

  }; /* class ArchimedeanCopulaFactory::MeanLogLikelihoodEvaluation */

  /** Wrapper of the analytical score as the gradient of the objective */
  class MeanLogLikelihoodGradient : public GradientImplementation
  {
    CLASSNAME
  public:
    MeanLogLikelihoodGradient(const ArchimedeanCopulaFactory &factory, const Sample &sample);

    Matrix gradient(const Point &input) const override;

    GradientImplementation *clone() const override;

    UnsignedInteger getInputDimension() const override;

    String __repr__() const override;

  private:
    const ArchimedeanCopulaFactory &factory_;

    const Sample &sample_;

  }; /* class ArchimedeanCopulaFactory::MeanLogLikelihoodGradient */

  /** Solve f(theta)=target for a monotone f on the box getThetaBounds(), by Brent */
  Scalar solveMonotone(const Function &f, const Scalar target) const;

}; /* class ArchimedeanCopulaFactory */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_ARCHIMEDEANCOPULAFACORY_HXX */