//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen5Copula distribution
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
#include "openturns/Nelsen5CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen5Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen5CopulaFactory)

static const Factory<Nelsen5CopulaFactory> Factory_Nelsen5CopulaFactory;

/* Default constructor */
Nelsen5CopulaFactory::Nelsen5CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen5CopulaFactory *Nelsen5CopulaFactory::clone() const { return new Nelsen5CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen5CopulaFactory::build(const Sample &sample) const { return buildAsNelsen5Copula(sample).clone(); }

Distribution Nelsen5CopulaFactory::build(const Point &parameters) const { return buildAsNelsen5Copula(parameters); }

Distribution Nelsen5CopulaFactory::build() const { return buildAsNelsen5Copula(); }

Nelsen5Copula Nelsen5CopulaFactory::buildAsNelsen5Copula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const Nelsen5Copula *p = dynamic_cast<const Nelsen5Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen5Copula";
  return *p;
}

Nelsen5Copula Nelsen5CopulaFactory::buildAsNelsen5Copula(const Point &parameters) const
{
  try
  {
    Nelsen5Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen5Copula from the given parameters";
  }
}

Nelsen5Copula Nelsen5CopulaFactory::buildAsNelsen5Copula() const { return Nelsen5Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [1e-08, 0.5]
 */
Point Nelsen5CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1e-08;
  bounds[1] = 0.5;
  return bounds;
}

/* Kendall's tau of the Nelsen5Copula whose parameter is theta */
Point Nelsen5CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen5Copula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the Nelsen5Copula whose parameter is theta */
Point Nelsen5CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen5Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen5Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen5CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen5Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS