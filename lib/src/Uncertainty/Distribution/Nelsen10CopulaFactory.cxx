//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen10Copula distribution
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
#include "openturns/Nelsen10CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen10Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen10CopulaFactory)

static const Factory<Nelsen10CopulaFactory> Factory_Nelsen10CopulaFactory;

/* Default constructor */
Nelsen10CopulaFactory::Nelsen10CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen10CopulaFactory *Nelsen10CopulaFactory::clone() const { return new Nelsen10CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen10CopulaFactory::build(const Sample &sample) const
{
  return buildAsNelsen10Copula(sample).clone();
}

Distribution Nelsen10CopulaFactory::build(const Point &parameters) const
{
  return buildAsNelsen10Copula(parameters);
}

Distribution Nelsen10CopulaFactory::build() const { return buildAsNelsen10Copula(); }

Nelsen10Copula Nelsen10CopulaFactory::buildAsNelsen10Copula(const Sample &sample) const
{
  const Distribution fitted(ArchimedeanCopulaFactory::build(sample));
  const Nelsen10Copula *p = dynamic_cast<const Nelsen10Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen10Copula";
  return *p;
}

Nelsen10Copula Nelsen10CopulaFactory::buildAsNelsen10Copula(const Point &parameters) const
{
  try
  {
    Nelsen10Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen10Copula from the given parameters";
  }
}

Nelsen10Copula Nelsen10CopulaFactory::buildAsNelsen10Copula() const { return Nelsen10Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [-100.0, 100.0]
 */
Point Nelsen10CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = -100.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen10Copula whose parameter is theta */
Point Nelsen10CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen10Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen10Copula whose parameter is theta */
Point Nelsen10CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen10Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen10Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen10CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen10Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS