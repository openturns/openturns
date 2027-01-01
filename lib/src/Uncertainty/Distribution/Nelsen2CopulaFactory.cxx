//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen2Copula distribution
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
#include "openturns/Nelsen2CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen2Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen2CopulaFactory)

static const Factory<Nelsen2CopulaFactory> Factory_Nelsen2CopulaFactory;

/* Default constructor */
Nelsen2CopulaFactory::Nelsen2CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen2CopulaFactory *Nelsen2CopulaFactory::clone() const { return new Nelsen2CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen2CopulaFactory::build(const Sample &sample) const { return buildAsNelsen2Copula(sample).clone(); }

Distribution Nelsen2CopulaFactory::build(const Point &parameters) const { return buildAsNelsen2Copula(parameters); }

Distribution Nelsen2CopulaFactory::build() const { return buildAsNelsen2Copula(); }

Nelsen2Copula Nelsen2CopulaFactory::buildAsNelsen2Copula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const Nelsen2Copula *p = dynamic_cast<const Nelsen2Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen2Copula";
  return *p;
}

Nelsen2Copula Nelsen2CopulaFactory::buildAsNelsen2Copula(const Point &parameters) const
{
  try
  {
    Nelsen2Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen2Copula from the given parameters";
  }
}

Nelsen2Copula Nelsen2CopulaFactory::buildAsNelsen2Copula() const { return Nelsen2Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta in ]0, 1], searched over [1e-8, 1]
 */
Point Nelsen2CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0e-8;
  bounds[1] = 1.0;
  return bounds;
}

/* Kendall's tau of the Nelsen2Copula whose parameter is theta */
Point Nelsen2CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen2Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen2Copula whose parameter is theta */
Point Nelsen2CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen2Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen2Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen2CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen2Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS