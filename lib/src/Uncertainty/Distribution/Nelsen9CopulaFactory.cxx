//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen9Copula distribution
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
#include "openturns/Nelsen9CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen9Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen9CopulaFactory)

static const Factory<Nelsen9CopulaFactory> Factory_Nelsen9CopulaFactory;

/* Default constructor */
Nelsen9CopulaFactory::Nelsen9CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen9CopulaFactory *Nelsen9CopulaFactory::clone() const { return new Nelsen9CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen9CopulaFactory::build(const Sample &sample) const
{
  return buildAsNelsen9Copula(sample).clone();
}

Distribution Nelsen9CopulaFactory::build(const Point &parameters) const
{
  return buildAsNelsen9Copula(parameters);
}

Distribution Nelsen9CopulaFactory::build() const { return buildAsNelsen9Copula(); }

Nelsen9Copula Nelsen9CopulaFactory::buildAsNelsen9Copula(const Sample &sample) const
{
  const Distribution fitted(ArchimedeanCopulaFactory::build(sample));
  const Nelsen9Copula *p = dynamic_cast<const Nelsen9Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen9Copula";
  return *p;
}

Nelsen9Copula Nelsen9CopulaFactory::buildAsNelsen9Copula(const Point &parameters) const
{
  try
  {
    Nelsen9Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen9Copula from the given parameters";
  }
}

Nelsen9Copula Nelsen9CopulaFactory::buildAsNelsen9Copula() const { return Nelsen9Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [0.0, 100.0]
 */
Point Nelsen9CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 0.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen9Copula whose parameter is theta */
Point Nelsen9CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen9Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen9Copula whose parameter is theta */
Point Nelsen9CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen9Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen9Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen9CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen9Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS