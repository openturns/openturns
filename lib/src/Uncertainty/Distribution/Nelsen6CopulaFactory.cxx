//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen6Copula distribution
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
#include "openturns/Nelsen6CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen6Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen6CopulaFactory)

static const Factory<Nelsen6CopulaFactory> Factory_Nelsen6CopulaFactory;

/* Default constructor */
Nelsen6CopulaFactory::Nelsen6CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen6CopulaFactory *Nelsen6CopulaFactory::clone() const { return new Nelsen6CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen6CopulaFactory::build(const Sample &sample) const { return buildAsNelsen6Copula(sample).clone(); }

Distribution Nelsen6CopulaFactory::build(const Point &parameters) const { return buildAsNelsen6Copula(parameters); }

Distribution Nelsen6CopulaFactory::build() const { return buildAsNelsen6Copula(); }

Nelsen6Copula Nelsen6CopulaFactory::buildAsNelsen6Copula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const Nelsen6Copula *p = dynamic_cast<const Nelsen6Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen6Copula";
  return *p;
}

Nelsen6Copula Nelsen6CopulaFactory::buildAsNelsen6Copula(const Point &parameters) const
{
  try
  {
    Nelsen6Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen6Copula from the given parameters";
  }
}

Nelsen6Copula Nelsen6CopulaFactory::buildAsNelsen6Copula() const { return Nelsen6Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [1.0, 100.0]
 */
Point Nelsen6CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen6Copula whose parameter is theta */
Point Nelsen6CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen6Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen6Copula whose parameter is theta */
Point Nelsen6CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen6Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen6Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen6CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen6Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS