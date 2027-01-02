//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen14Copula distribution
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
#include "openturns/Nelsen14CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen14Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen14CopulaFactory)

static const Factory<Nelsen14CopulaFactory> Factory_Nelsen14CopulaFactory;

/* Default constructor */
Nelsen14CopulaFactory::Nelsen14CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen14CopulaFactory *Nelsen14CopulaFactory::clone() const { return new Nelsen14CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen14CopulaFactory::build(const Sample &sample) const
{
  return buildAsNelsen14Copula(sample).clone();
}

Distribution Nelsen14CopulaFactory::build(const Point &parameters) const
{
  return buildAsNelsen14Copula(parameters);
}

Distribution Nelsen14CopulaFactory::build() const { return buildAsNelsen14Copula(); }

Nelsen14Copula Nelsen14CopulaFactory::buildAsNelsen14Copula(const Sample &sample) const
{
  const Distribution fitted(ArchimedeanCopulaFactory::build(sample));
  const Nelsen14Copula *p = dynamic_cast<const Nelsen14Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen14Copula";
  return *p;
}

Nelsen14Copula Nelsen14CopulaFactory::buildAsNelsen14Copula(const Point &parameters) const
{
  try
  {
    Nelsen14Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen14Copula from the given parameters";
  }
}

Nelsen14Copula Nelsen14CopulaFactory::buildAsNelsen14Copula() const { return Nelsen14Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [1.0, 100.0]
 */
Point Nelsen14CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen14Copula whose parameter is theta */
Point Nelsen14CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen14Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen14Copula whose parameter is theta */
Point Nelsen14CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen14Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen14Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen14CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen14Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS