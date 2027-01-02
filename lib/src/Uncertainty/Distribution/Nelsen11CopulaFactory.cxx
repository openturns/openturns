//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen11Copula distribution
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
#include "openturns/Nelsen11CopulaFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Nelsen11Copula.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen11CopulaFactory)

static const Factory<Nelsen11CopulaFactory> Factory_Nelsen11CopulaFactory;

/* Default constructor */
Nelsen11CopulaFactory::Nelsen11CopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
Nelsen11CopulaFactory *Nelsen11CopulaFactory::clone() const { return new Nelsen11CopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution Nelsen11CopulaFactory::build(const Sample &sample) const { return buildAsNelsen11Copula(sample).clone(); }

Distribution Nelsen11CopulaFactory::build(const Point &parameters) const { return buildAsNelsen11Copula(parameters); }

Distribution Nelsen11CopulaFactory::build() const { return buildAsNelsen11Copula(); }

Nelsen11Copula Nelsen11CopulaFactory::buildAsNelsen11Copula(const Sample &sample) const
{
  const Distribution fitted(ArchimedeanCopulaFactory::build(sample));
  const Nelsen11Copula *p = dynamic_cast<const Nelsen11Copula *>(fitted.getImplementation().get());
  if (!p)
    throw InvalidArgumentException(HERE)
        << "Error: the fitting cascade returned a distribution that is not a Nelsen11Copula";
  return *p;
}

Nelsen11Copula Nelsen11CopulaFactory::buildAsNelsen11Copula(const Point &parameters) const
{
  try
  {
    Nelsen11Copula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a Nelsen11Copula from the given parameters";
  }
}

Nelsen11Copula Nelsen11CopulaFactory::buildAsNelsen11Copula() const { return Nelsen11Copula(); }

/* Bounds of the parameter, used by the maximum likelihood stage:
 * theta range searched over [2.0, 100.0]
 */
Point Nelsen11CopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 2.0;
  bounds[1] = 100.0;
  return bounds;
}

/* Kendall's tau of the Nelsen11Copula whose parameter is theta */
Point Nelsen11CopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, (1.0 - 4.0 / (3.0 * theta[0])));
}

/* Invert Kendall's tau in closed form */
Scalar Nelsen11CopulaFactory::thetaFromKendallTau(const Scalar tau) const
{
  if ((tau < 1.0 / 3.0 || tau >= 1.0))
    throw InvalidArgumentException(HERE)
        << "Error: Kendall's tau must be in the range of the Nelsen11 Copula, here tau=" << tau;
  const Scalar theta = (4.0 / (3.0 * (1.0 - tau)));
  return theta;
}

/* Spearman's rho of the Nelsen11Copula whose parameter is theta */
Point Nelsen11CopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsNelsen11Copula(theta).getSpearmanCorrelation().operator()(0, 1));
}

/* Mean log-likelihood of the sample under the Nelsen11Copula of parameter
 * theta, evaluated in log space
 */
Point Nelsen11CopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsNelsen11Copula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS