//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen8Copula distribution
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
#include "openturns/Nelsen8CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen8Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen8CopulaFactory)

static const Factory<Nelsen8CopulaFactory> Factory_Nelsen8CopulaFactory;

/* Default constructor */
Nelsen8CopulaFactory::Nelsen8CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen8CopulaFactory *Nelsen8CopulaFactory::clone() const { return new Nelsen8CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen8CopulaFactory::build(const Sample &sample) const
{
  return buildAsNelsen8Copula(sample).clone();
}

Distribution Nelsen8CopulaFactory::build(const Point &parameters) const
{
  return buildAsNelsen8Copula(parameters);
}

Distribution Nelsen8CopulaFactory::build() const { return buildAsNelsen8Copula(); }

Nelsen8Copula Nelsen8CopulaFactory::buildAsNelsen8Copula(const Sample &sample) const
{
  const Distribution fitted(ArchimedeanCopulaFactory::build(sample));
  const Nelsen8Copula *p = dynamic_cast<const Nelsen8Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen8Copula";
  return *p;
}

Nelsen8Copula Nelsen8CopulaFactory::buildAsNelsen8Copula(const Point &parameters) const
{
  try
  {
    Nelsen8Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen8Copula from the given parameters";
  }
}

Nelsen8Copula Nelsen8CopulaFactory::buildAsNelsen8Copula() const { return Nelsen8Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [1.0, 100.0]
 */
Point Nelsen8CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen8Copula whose parameter is theta */
Point Nelsen8CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen8Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen8Copula whose parameter is theta */
Point Nelsen8CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen8Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen8Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen8CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen8Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS