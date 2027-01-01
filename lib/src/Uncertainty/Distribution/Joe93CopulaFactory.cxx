//                                               -*- C++ -*-
/**
 *  @brief Factory for Joe93Copula distribution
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
#include "openturns/Joe93CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Joe93Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Joe93CopulaFactory)

static const Factory<Joe93CopulaFactory> Factory_Joe93CopulaFactory;

/* Default constructor */
Joe93CopulaFactory::Joe93CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Joe93CopulaFactory *Joe93CopulaFactory::clone() const { return new Joe93CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Joe93CopulaFactory::build(const Sample &sample) const { return buildAsJoe93Copula(sample).clone(); }

Distribution Joe93CopulaFactory::build(const Point &parameters) const { return buildAsJoe93Copula(parameters); }

Distribution Joe93CopulaFactory::build() const { return buildAsJoe93Copula(); }

Joe93Copula Joe93CopulaFactory::buildAsJoe93Copula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const Joe93Copula *p = dynamic_cast<const Joe93Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Joe93Copula";
  return *p;
}

Joe93Copula Joe93CopulaFactory::buildAsJoe93Copula(const Point &parameters) const
{
  try
  {
    Joe93Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Joe93Copula from the given parameters";
  }
}

Joe93Copula Joe93CopulaFactory::buildAsJoe93Copula() const { return Joe93Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta in [1, +inf[, searched over [1, 100]
 */
Point Joe93CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Joe93Copula whose parameter is theta */
Point Joe93CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsJoe93Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Joe93Copula whose parameter is theta */
Point Joe93CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsJoe93Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Joe93Copula of parameter
 * theta, evaluated in log space
 */
Point Joe93CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsJoe93Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS