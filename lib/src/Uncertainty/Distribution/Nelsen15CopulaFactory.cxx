//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen15Copula distribution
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
#include "openturns/Nelsen15CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen15Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen15CopulaFactory)

static const Factory<Nelsen15CopulaFactory> Factory_Nelsen15CopulaFactory;

/* Default constructor */
Nelsen15CopulaFactory::Nelsen15CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen15CopulaFactory *Nelsen15CopulaFactory::clone() const { return new Nelsen15CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen15CopulaFactory::build(const Sample &sample) const
{
  return buildAsNelsen15Copula(sample).clone();
}

Distribution Nelsen15CopulaFactory::build(const Point &parameters) const
{
  return buildAsNelsen15Copula(parameters);
}

Distribution Nelsen15CopulaFactory::build() const { return buildAsNelsen15Copula(); }

Nelsen15Copula Nelsen15CopulaFactory::buildAsNelsen15Copula(const Sample &sample) const
{
  const Distribution fitted(ArchimedeanCopulaFactory::build(sample));
  const Nelsen15Copula *p = dynamic_cast<const Nelsen15Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen15Copula";
  return *p;
}

Nelsen15Copula Nelsen15CopulaFactory::buildAsNelsen15Copula(const Point &parameters) const
{
  try
  {
    Nelsen15Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen15Copula from the given parameters";
  }
}

Nelsen15Copula Nelsen15CopulaFactory::buildAsNelsen15Copula() const { return Nelsen15Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [1e-08, 1.0]
 */
Point Nelsen15CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1e-08;
  bounds[1] = 1.0;
  return bounds;
}

/* Kendall's tau of the Nelsen15Copula whose parameter is theta */
Point Nelsen15CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen15Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen15Copula whose parameter is theta */
Point Nelsen15CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen15Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen15Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen15CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen15Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS