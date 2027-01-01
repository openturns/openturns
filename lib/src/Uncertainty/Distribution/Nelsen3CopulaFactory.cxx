//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen3Copula distribution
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
#include "openturns/Nelsen3CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen3Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen3CopulaFactory)

static const Factory<Nelsen3CopulaFactory> Factory_Nelsen3CopulaFactory;

/* Default constructor */
Nelsen3CopulaFactory::Nelsen3CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen3CopulaFactory *Nelsen3CopulaFactory::clone() const { return new Nelsen3CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen3CopulaFactory::build(const Sample &sample) const { return buildAsNelsen3Copula(sample).clone(); }

Distribution Nelsen3CopulaFactory::build(const Point &parameters) const { return buildAsNelsen3Copula(parameters); }

Distribution Nelsen3CopulaFactory::build() const { return buildAsNelsen3Copula(); }

Nelsen3Copula Nelsen3CopulaFactory::buildAsNelsen3Copula(const Sample &sample) const
{
  const Distribution fitted = ArchimedeanCopulaFactory::build(sample);
  const Nelsen3Copula *p = dynamic_cast<const Nelsen3Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen3Copula";
  return *p;
}

Nelsen3Copula Nelsen3CopulaFactory::buildAsNelsen3Copula(const Point &parameters) const
{
  try
  {
    Nelsen3Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen3Copula from the given parameters";
  }
}

Nelsen3Copula Nelsen3CopulaFactory::buildAsNelsen3Copula() const { return Nelsen3Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta in [1, +inf[, searched over [1, 100]
 */
Point Nelsen3CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen3Copula whose parameter is theta:
 * tau=1-2/theta, an increasing bijection from [1, +inf[ to [-1, 1[
 */
Point Nelsen3CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, (theta[0] - 4.0) / (3.0 * theta[0]));
}

/* Invert Kendall's tau in closed form: tau=(theta-4)/(3theta) gives
 * theta=4/(1-3*tau) on tau in [-1, 1/3[
 */
Scalar Nelsen3CopulaFactory::thetaFromKendallTau(const Scalar tau) const
{
  if (tau >= 1.0 / 3.0)
    throw InvalidArgumentException(HERE) << "Error: Kendall's tau must be in [-1, 1/3[ for the Nelsen3Copula, here tau="
                                         << tau;
  const Scalar theta = 4.0 / (1.0 - 3.0 * tau);
  if (theta < 1.0)
    throw InvalidArgumentException(HERE)
        << "Error: the inverted Kendall's tau gives a parameter outside of [1, +inf[, here theta=" << theta;
  return theta;
}

/* Spearman's rho of the Nelsen3Copula whose parameter is theta */
Point Nelsen3CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen3Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen3Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen3CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen3Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS