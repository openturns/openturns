//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen1Copula distribution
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
#include "openturns/Nelsen1CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen1Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen1CopulaFactory)

static const Factory<Nelsen1CopulaFactory> Factory_Nelsen1CopulaFactory;

/* Default constructor */
Nelsen1CopulaFactory::Nelsen1CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen1CopulaFactory *Nelsen1CopulaFactory::clone() const { return new Nelsen1CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen1CopulaFactory::build(const Sample &sample) const { return buildAsNelsen1Copula(sample).clone(); }

Distribution Nelsen1CopulaFactory::build(const Point &parameters) const { return buildAsNelsen1Copula(parameters); }

Distribution Nelsen1CopulaFactory::build() const { return buildAsNelsen1Copula(); }

Nelsen1Copula Nelsen1CopulaFactory::buildAsNelsen1Copula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const Nelsen1Copula *p = dynamic_cast<const Nelsen1Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen1Copula";
  return *p;
}

Nelsen1Copula Nelsen1CopulaFactory::buildAsNelsen1Copula(const Point &parameters) const
{
  try
  {
    Nelsen1Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen1Copula from the given parameters";
  }
}

Nelsen1Copula Nelsen1CopulaFactory::buildAsNelsen1Copula() const { return Nelsen1Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta in [1, +inf[, searched over [1, 100]
 */
Point Nelsen1CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen1Copula whose parameter is theta:
 * tau=1-2/theta, an increasing bijection from [1, +inf[ to [-1, 1[
 */
Point Nelsen1CopulaFactory::KendallTauFromParameter(const Point &theta) const { return Point(1, 1.0 - 2.0 / theta[0]); }

/* Invert Kendall's tau in closed form: theta=2/(1-tau) */
Scalar Nelsen1CopulaFactory::thetaFromKendallTau(const Scalar tau) const
{
  if (tau >= 1.0)
    throw InvalidArgumentException(HERE) << "Error: Kendall's tau must be in [-1, 1[ for the Nelsen1Copula, here tau="
                                         << tau;
  const Scalar theta = 2.0 / (1.0 - tau);
  if (theta < 1.0)
    throw InvalidArgumentException(HERE)
        << "Error: the inverted Kendall's tau gives a parameter outside of [1, +inf[, here theta=" << theta;
  return theta;
}

/* Spearman's rho of the Nelsen1Copula whose parameter is theta */
Point Nelsen1CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen1Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen1Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen1CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen1Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS