//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen7Copula distribution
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
#include "openturns/Nelsen7CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen7Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen7CopulaFactory)

static const Factory<Nelsen7CopulaFactory> Factory_Nelsen7CopulaFactory;

/* Default constructor */
Nelsen7CopulaFactory::Nelsen7CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen7CopulaFactory *Nelsen7CopulaFactory::clone() const { return new Nelsen7CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen7CopulaFactory::build(const Sample &sample) const { return buildAsNelsen7Copula(sample).clone(); }

Distribution Nelsen7CopulaFactory::build(const Point &parameters) const { return buildAsNelsen7Copula(parameters); }

Distribution Nelsen7CopulaFactory::build() const { return buildAsNelsen7Copula(); }

Nelsen7Copula Nelsen7CopulaFactory::buildAsNelsen7Copula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const Nelsen7Copula *p = dynamic_cast<const Nelsen7Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen7Copula";
  return *p;
}

Nelsen7Copula Nelsen7CopulaFactory::buildAsNelsen7Copula(const Point &parameters) const
{
  try
  {
    Nelsen7Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen7Copula from the given parameters";
  }
}

Nelsen7Copula Nelsen7CopulaFactory::buildAsNelsen7Copula() const { return Nelsen7Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [1e-08, 100.0]
 */
Point Nelsen7CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1e-08;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen7Copula whose parameter is theta */
Point Nelsen7CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen7Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen7Copula whose parameter is theta */
Point Nelsen7CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen7Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen7Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen7CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen7Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS