//                                               -*- C++ -*-
/**
 *  @brief Factory for ClaytonCopula distribution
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
#include "openturns/ClaytonCopulaFactory.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(ClaytonCopulaFactory)

static const Factory<ClaytonCopulaFactory> Factory_ClaytonCopulaFactory;

/* Default constructor */
ClaytonCopulaFactory::ClaytonCopulaFactory() : ArchimedeanCopulaFactory()
{
  // Nothing to do
}

/* Virtual constructor */
ClaytonCopulaFactory *ClaytonCopulaFactory::clone() const { return new ClaytonCopulaFactory(*this); }

/* Here is the interface that all derived class must implement */

Distribution ClaytonCopulaFactory::build(const Point &parameters) const
{
  return buildAsClaytonCopula(parameters).clone();
}

Distribution ClaytonCopulaFactory::build() const { return buildAsClaytonCopula().clone(); }

ClaytonCopula ClaytonCopulaFactory::buildAsClaytonCopula(const Sample &sample) const
{
  if (sample.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: cannot build a ClaytonCopula distribution from an empty sample";
  if (sample.getDimension() != 2)
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a ClaytonCopula distribution from a sample of dimension not equal to 2";
  if (SpecFunc::HasNaN(sample))
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a ClaytonCopula distribution from a sample containing NaN";
  Scalar knownTheta = 0.0;
  if (getKnownTheta(knownTheta))
  {
    ClaytonCopula result(buildAsClaytonCopula(Point(1, knownTheta)));
    result.setDescription(sample.getDescription());
    return result;
  }
  const Scalar tau = sample.computeKendallTau().operator()(0, 1);
  const Scalar theta = thetaFromKendallTau(tau);
  ClaytonCopula result(theta);
  result.setDescription(sample.getDescription());
  return result;
}

ClaytonCopula ClaytonCopulaFactory::buildAsClaytonCopula(const Point &parameters) const
{
  try
  {
    ClaytonCopula copula;
    copula.setParameter(parameters);
    return copula;
  }
  catch (const InvalidArgumentException &)
  {
    throw InvalidArgumentException(HERE) << "Error: cannot build a ClaytonCopula from the given parameters";
  }
}

ClaytonCopula ClaytonCopulaFactory::buildAsClaytonCopula() const { return ClaytonCopula(); }

Point ClaytonCopulaFactory::getThetaBounds() const
{
  Point bounds(2);
  bounds[0] = -1.0;
  bounds[1] = 100.0;
  return bounds;
}

Scalar ClaytonCopulaFactory::thetaFromKendallTau(const Scalar tau) const
{
  if (!std::isfinite(tau))
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a ClaytonCopula distribution from a sample with non-finite Kendall tau";
  if (tau == 1)
    throw InvalidArgumentException(HERE)
        << "Error: cannot build a ClaytonCopula distribution from a sample with Kendall tau equal to 1";
  const Scalar theta = 2.0 * tau / (1.0 - tau);
  if (!std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Error: cannot build a ClaytonCopula distribution from a sample with "
                                            "non-finite or too large Kendall tau, here tau="
                                         << tau;
  return theta;
}

Point ClaytonCopulaFactory::KendallTauFromParameter(const Point &theta) const
{
  return Point(1, theta[0] / (theta[0] + 2.0));
}

Point ClaytonCopulaFactory::SpearmanCorrelationFromParameter(const Point &theta) const
{
  return Point(1, buildAsClaytonCopula(theta).getSpearmanCorrelation().operator()(0, 1));
}

Point ClaytonCopulaFactory::MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const
{
  return Point(1, buildAsClaytonCopula(theta).computeLogPDF(sample).computeMean()[0]);
}

END_NAMESPACE_OPENTURNS
