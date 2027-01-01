//                                               -*- C++ -*-
/**
 *  @brief Factory for GenestGhoudiCopula distribution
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
#include "openturns/GenestGhoudiCopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/GenestGhoudiCopula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GenestGhoudiCopulaFactory)

static const Factory<GenestGhoudiCopulaFactory> Factory_GenestGhoudiCopulaFactory;

/* Default constructor */
GenestGhoudiCopulaFactory::GenestGhoudiCopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
GenestGhoudiCopulaFactory *GenestGhoudiCopulaFactory::clone() const { return new GenestGhoudiCopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution GenestGhoudiCopulaFactory::build(const Sample &sample) const
{
  return buildAsGenestGhoudiCopula(sample).clone();
}

Distribution GenestGhoudiCopulaFactory::build(const Point &parameters) const
{
  return buildAsGenestGhoudiCopula(parameters);
}

Distribution GenestGhoudiCopulaFactory::build() const { return buildAsGenestGhoudiCopula(); }

GenestGhoudiCopula GenestGhoudiCopulaFactory::buildAsGenestGhoudiCopula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const GenestGhoudiCopula *p = dynamic_cast<const GenestGhoudiCopula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a GenestGhoudiCopula";
  return *p;
}

GenestGhoudiCopula GenestGhoudiCopulaFactory::buildAsGenestGhoudiCopula(const Point &parameters) const
{
  try
  {
    GenestGhoudiCopula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a GenestGhoudiCopula from the given parameters";
  }
}

GenestGhoudiCopula GenestGhoudiCopulaFactory::buildAsGenestGhoudiCopula() const { return GenestGhoudiCopula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta in [1, +inf[, searched over [1, 100]
 */
Point GenestGhoudiCopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the GenestGhoudiCopula whose parameter is theta:
 * tau=1-2/theta, an increasing bijection from [1, +inf[ to [-1, 1[
 */
Point GenestGhoudiCopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, (2.0 * theta[0] - 3.0) / (2.0 * theta[0] - 1.0));
}

/* Invert Kendall's tau in closed form: tau=(2theta-3)/(2theta-1) gives
 * theta=(3-tau)/(2(1-tau)) on tau in [-1, 1[
 */
Scalar GenestGhoudiCopulaFactory::thetaFromKendallTau(const Scalar tau) const
{
  if (tau >= 1.0)
    throw InvalidArgumentException(HERE)
        << "Error: Kendall's tau must be in [-1, 1[ for the GenestGhoudiCopula, here tau=" << tau;
  const Scalar theta = (3.0 - tau) / (2.0 * (1.0 - tau));
  if (theta < 1.0)
    throw InvalidArgumentException(HERE)
        << "Error: the inverted Kendall's tau gives a parameter outside of [1, +inf[, here theta=" << theta;
  return theta;
}

/* Spearman's rho of the GenestGhoudiCopula whose parameter is theta */
Point GenestGhoudiCopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsGenestGhoudiCopula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the GenestGhoudiCopula of parameter
 * theta, evaluated in log space
 */
Point GenestGhoudiCopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsGenestGhoudiCopula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS