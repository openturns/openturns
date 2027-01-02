//                                               -*- C++ -*-
/**
 *  @brief The test file of class MaximumLikelihoodFactory for standard methods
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
#include "openturns/OT.hxx"
#include "openturns/OTtestcode.hxx"

using namespace OT;
using namespace OT::Test;

int main(int, char *[])
{
  TESTPREAMBLE;
  OStream fullprint(std::cout);

  try
  {
    Uniform distribution(1.0, 2.5);
    UnsignedInteger size = 10000;
    Sample sample(distribution.getSample(size));
    UniformFactory factory;
    Distribution estimatedDistribution(factory.build(sample));
    fullprint << "Distribution          =" << distribution << std::endl;
    fullprint << "Estimated distribution=" << estimatedDistribution << std::endl;
    estimatedDistribution = factory.build();
    fullprint << "Default distribution=" << estimatedDistribution << std::endl;
    estimatedDistribution = factory.build(distribution.getParameter());
    fullprint << "Distribution from parameters=" << estimatedDistribution << std::endl;
    Uniform estimatedUniform(factory.buildAsUniform(sample));
    fullprint << "Uniform          =" << distribution << std::endl;
    fullprint << "Estimated uniform=" << estimatedUniform << std::endl;
    estimatedUniform = factory.buildAsUniform();
    fullprint << "Default uniform=" << estimatedUniform << std::endl;
    estimatedUniform = factory.buildAsUniform(distribution.getParameter());
    fullprint << "Uniform from parameters=" << estimatedUniform << std::endl;

    // The all-known early return restores the parameter order: the indices need
    // not be sorted, and the explicit box overload must return the values at
    // their indexed positions.
    MaximumLikelihoodFactory mleFactory{Normal()};
    mleFactory.setKnownParameter(Indices({1, 0}), Point({2.0, 10.0}));
    const Point allKnownParameter(mleFactory.buildParameter(
      Sample(1, Point(1, 10.0)), Point(1, 1.0),
      Interval(Point({9.0, 1.0}), Point({11.0, 3.0}))));
    assert_almost_equal(allKnownParameter, Point({10.0, 2.0}), 0.0, 0.0,
                        "the all-known parameter must be in the parameter order");
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }


  return ExitCode::Success;
}
