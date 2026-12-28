//                                               -*- C++ -*-
/**
 *  @brief The test file of PushForwardDistribution parallel lazy search box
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
#include <cmath>
#include <iostream>

#include "openturns/OTconfig.hxx"
#include "openturns/OT.hxx"
#include "openturns/OTtestcode.hxx"
#include "openturns/PushForwardDistribution.hxx"

using namespace OT;
using namespace OT::Test;

int main(int, char *[])
{
  TESTPREAMBLE;
  OStream fullprint(std::cout);

  const char fileName[] = "t_PushForwardDistribution_parallel.xml";
  try
  {
    PushForwardDistribution distribution(SymbolicFunction("x", "x^2"), Uniform(-1.0, 1.0));
    distribution.setParallel(true);
    Study study(fileName);
    study.add("distribution", distribution);
    study.save();

    Study loadedStudy(fileName);
    loadedStudy.load();
    PushForwardDistribution loaded;
    loadedStudy.fillObject("distribution", loaded);
    Os::Remove(fileName);
    if (!loaded.isParallel())
      throw TestFailed("Loaded distribution did not preserve parallel evaluation");

    // The first parallel sample CDF builds the univariate CDF cache
    // concurrently, and the non-affine scalar PDF then reaches the lazily
    // built search box through findPreimages().
    const UnsignedInteger size = 4096;
    Sample sample(size, 1);
    for (UnsignedInteger i = 0; i < size; ++i)
      sample(i, 0) = 0.25;
    const Sample cdf(loaded.computeCDF(sample));
    for (UnsignedInteger i = 0; i < size; ++i)
      if (!(std::abs(cdf(i, 0) - 0.5) <= 1.0e-8))
        throw TestFailed(OSS() << "Wrong CDF value " << cdf(i, 0) << " at index " << i);
    const Sample pdf(loaded.computePDF(sample));
    for (UnsignedInteger i = 0; i < size; ++i)
      if (!(std::abs(pdf(i, 0) - 1.0) <= 1.0e-8))
        throw TestFailed(OSS() << "Wrong PDF value " << pdf(i, 0) << " at index " << i);
    fullprint << "Parallel first CDF and PDF evaluation succeeded" << std::endl;
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
