//                                               -*- C++ -*-
/**
 *  @brief Engine of MixtureFactory: candidate grid, chains, criteria, selection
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
#include "openturns/Exception.hxx"
#include "MixtureFactoryInternal.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace MixtureFactoryInternal
{

/* Allocate every buffer of the workspace for the given sample size, dimension
 * and number of components. The candidate owns the workspace and allocates it
 * once, after n, d and K are known; the stages of the chain reuse it. */
void Workspace::resize(const UnsignedInteger size,
                       const UnsignedInteger dimension,
                       const UnsignedInteger nbClusters)
{
  uniformScores = Sample(size, dimension);
  componentLogDensities = Sample(size, nbClusters);
  logMixtureDensity = Point(size);
  logWeights = Point(nbClusters);
  componentUniformScores = Collection<Sample>(nbClusters);
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    componentUniformScores[k] = Sample(size, dimension);
  softResponsibilities = Sample(size, nbClusters);
}

/* Clear the score clamp counters. Called at the beginning of each E-step: the
 * counters describe the clamping of one E-step only, so they must not
 * accumulate across iterations. */
void Workspace::resetCounters()
{
  clampingActive = false;
  clampedCount = 0;
}

} /* namespace MixtureFactoryInternal */

END_NAMESPACE_OPENTURNS
