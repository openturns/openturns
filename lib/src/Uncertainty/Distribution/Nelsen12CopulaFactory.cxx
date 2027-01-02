//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen12Copula distribution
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
#include "openturns/Nelsen12CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen12Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen12CopulaFactory)

static const Factory<Nelsen12CopulaFactory> Factory_Nelsen12CopulaFactory;

/* Default constructor */
Nelsen12CopulaFactory::Nelsen12CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen12CopulaFactory *Nelsen12CopulaFactory::clone() const { return new Nelsen12CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen12CopulaFactory::build(const Sample &sample) const
{
  return buildAsNelsen12Copula(sample).clone();
}

Distribution Nelsen12CopulaFactory::build(const Point &parameters) const
{
  return buildAsNelsen12Copula(parameters);
}

Distribution Nelsen12CopulaFactory::build() const { return buildAsNelsen12Copula(); }

Nelsen12Copula Nelsen12CopulaFactory::buildAsNelsen12Copula(const Sample &sample) const
{
  const Distribution fitted(ArchimedeanCopulaFactory::build(sample));
  const Nelsen12Copula *p = dynamic_cast<const Nelsen12Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen12Copula";
  return *p;
}

Nelsen12Copula Nelsen12CopulaFactory::buildAsNelsen12Copula(const Point &parameters) const
{
  try
  {
    Nelsen12Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen12Copula from the given parameters";
  }
}

Nelsen12Copula Nelsen12CopulaFactory::buildAsNelsen12Copula() const { return Nelsen12Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [1e-08, 100.0]
 */
Point Nelsen12CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1e-08;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen12Copula whose parameter is theta */
Point Nelsen12CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen12Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen12Copula whose parameter is theta */
Point Nelsen12CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen12Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen12Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen12CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen12Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS