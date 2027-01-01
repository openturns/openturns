//                                               -*- C++ -*-
/**
 *  @brief Factory for GumbelBarnettCopula distribution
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
#include "openturns/GumbelBarnettCopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/GumbelBarnettCopula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GumbelBarnettCopulaFactory)

static const Factory<GumbelBarnettCopulaFactory> Factory_GumbelBarnettCopulaFactory;

/* Default constructor */
GumbelBarnettCopulaFactory::GumbelBarnettCopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
GumbelBarnettCopulaFactory *GumbelBarnettCopulaFactory::clone() const { return new GumbelBarnettCopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution GumbelBarnettCopulaFactory::build(const Sample &sample) const
{
  return buildAsGumbelBarnettCopula(sample).clone();
}

Distribution GumbelBarnettCopulaFactory::build(const Point &parameters) const
{
  return buildAsGumbelBarnettCopula(parameters);
}

Distribution GumbelBarnettCopulaFactory::build() const { return buildAsGumbelBarnettCopula(); }

GumbelBarnettCopula GumbelBarnettCopulaFactory::buildAsGumbelBarnettCopula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const GumbelBarnettCopula *p = dynamic_cast<const GumbelBarnettCopula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a GumbelBarnettCopula";
  return *p;
}

GumbelBarnettCopula GumbelBarnettCopulaFactory::buildAsGumbelBarnettCopula(const Point &parameters) const
{
  try
  {
    GumbelBarnettCopula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a GumbelBarnettCopula from the given parameters";
  }
}

GumbelBarnettCopula GumbelBarnettCopulaFactory::buildAsGumbelBarnettCopula() const { return GumbelBarnettCopula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta in ]0, 1], searched over [1e-8, 1]
 */
Point GumbelBarnettCopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0e-8;
  bounds[1] = 1.0;
  return bounds;
}

/* Kendall's tau of the GumbelBarnettCopula whose parameter is theta */
Point GumbelBarnettCopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, buildAsGumbelBarnettCopula(theta).getKendallTau().operator()(0, 1));
}

/* Spearman's rho of the GumbelBarnettCopula whose parameter is theta */
Point GumbelBarnettCopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsGumbelBarnettCopula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the GumbelBarnettCopula of parameter
 * theta, evaluated in log space
 */
Point GumbelBarnettCopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsGumbelBarnettCopula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS