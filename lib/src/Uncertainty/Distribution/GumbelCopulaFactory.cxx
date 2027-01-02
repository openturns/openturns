//                                               -*- C++ -*-
/**
 *  @brief Factory for GumbelCopula distribution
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
#include "openturns/GumbelCopulaFactory.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GumbelCopulaFactory)

static const Factory<GumbelCopulaFactory> Factory_GumbelCopulaFactory;

/* Default constructor */
GumbelCopulaFactory::GumbelCopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
GumbelCopulaFactory *GumbelCopulaFactory::clone() const { return new GumbelCopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution GumbelCopulaFactory::build(const Point &parameters) const
{
  return buildAsGumbelCopula(parameters).clone();
}

Distribution GumbelCopulaFactory::build() const { return buildAsGumbelCopula().clone(); }

GumbelCopula GumbelCopulaFactory::buildAsGumbelCopula(const Sample &sample) const
{
  if (sample.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: cannot build a GumbelCopula distribution from an empty sample";
  if (sample.getDimension() != 2)
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a GumbelCopula distribution from a sample of dimension not equal to 2";
  if (SpecFunc::HasNaN(sample))
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a GumbelCopula distribution from a sample containing NaN";
  Scalar knownTheta = 0.0;
  if (getKnownTheta(knownTheta))
  {
    GumbelCopula result(buildAsGumbelCopula(Point(1, knownTheta)));
    result.setDescription(sample.getDescription());
    return result;
  }
  const Scalar tau = sample.computeKendallTau().operator()(0, 1);
  const Scalar theta = thetaFromKendallTau(tau);
  GumbelCopula result(theta);
  result.setDescription(sample.getDescription());
  return result;
}

GumbelCopula GumbelCopulaFactory::buildAsGumbelCopula(const Point &parameters) const
{
  try
  {
    GumbelCopula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a GumbelCopula from the given parameters";
  }
}

GumbelCopula GumbelCopulaFactory::buildAsGumbelCopula() const { return GumbelCopula(); }

Point GumbelCopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = 1.0;
  bounds[1] = 100.0;
  return bounds;
}

Scalar GumbelCopulaFactory::thetaFromKendallTau(const Scalar tau) const
{
  if (!std::isfinite(tau))
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a GumbelCopula distribution from a sample with non-finite Kendall tau";
  if (!(tau >= 0.0))
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a GumbelCopula distribution from a sample with negative Kendall tau (tau=" << tau
        << ")";
  if (!(tau <= 1.0 - SpecFunc::ScalarEpsilon))
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a GumbelCopula distribution from a sample with Kendall tau equal to 1";
  return 1.0 / (1.0 - tau);
}

Point GumbelCopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, (theta[0] - 1.0) / theta[0]);
}

Point GumbelCopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsGumbelCopula(theta).getSpearmanCorrelation().operator()(0, 1));
}

Point GumbelCopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsGumbelCopula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS
