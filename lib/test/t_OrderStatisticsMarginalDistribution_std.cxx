//                                               -*- C++ -*-
/**
 *  @brief The test file of class OrderStatisticsMarginalDistribution for standard methods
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
    // Default constructor, string conversion and clone
    OrderStatisticsMarginalDistribution defaultDistribution;
    fullprint << defaultDistribution.__repr__() << std::endl;
    fullprint << defaultDistribution.__str__() << std::endl;
    Distribution defaultClone(defaultDistribution.clone());
    if (defaultClone.getDimension() != 1) throw TestFailed("expected a one-dimensional default clone");

    // A non-consecutive marginal of a dependent order statistics distribution
    JointDistribution::DistributionCollection coll;
    coll.add(Uniform(0.0, 1.0));
    coll.add(Uniform(0.5, 1.5));
    coll.add(Uniform(1.0, 2.0));
    const MaximumEntropyOrderStatisticsDistribution parent(coll, false);
    OrderStatisticsMarginalDistribution marginal(parent, Indices({0, 2}));
    fullprint << marginal.__repr__() << std::endl;
    fullprint << marginal.__str__() << std::endl;

    // The density is positive in the ordered window and zero when the kept
    // coordinates are not ordered
    const Scalar density = marginal.computePDF(Point({0.2, 1.2}));
    if (!(density > 0.0)) throw TestFailed("expected a positive marginal density");
    assert_almost_equal(marginal.computePDF(Point({1.2, 0.2})), 0.0, 0.0, 0.0, ", unordered point density");

    // Point dimension mismatch
    {
      Bool thrown = false;
      try
      {
        marginal.computePDF(Point(1, 0.5));
      }
      catch (const InvalidArgumentException &)
      {
        thrown = true;
      }
      if (!thrown) throw TestFailed("expected InvalidArgumentException for a point of wrong dimension");
    }

    // Selection of all coordinates falls back to the plain marginal
    OrderStatisticsMarginalDistribution fullMarginal(parent, Indices({0, 1, 2}));
    assert_almost_equal(fullMarginal.computePDF(Point({0.2, 1.4, 0.7})), 0.0, 0.0, 0.0, ", unordered full point density");
    if (!(fullMarginal.computePDF(Point({0.2, 0.7, 1.4})) >= 0.0)) throw TestFailed("expected a nonnegative full marginal density");

    // Without the integration path, the generic marginal density is used
    marginal.setUsePDF(false);
    const Scalar genericDensity = marginal.computePDF(Point({0.2, 1.2}));
    if (!std::isfinite(genericDensity)) throw TestFailed("expected a finite generic marginal density");
    marginal.setUsePDF(true);

    // A discrete distribution uses the support summation path
    OrderStatisticsMarginalDistribution discreteMarginal(Multinomial(1, Point({0.2, 0.3, 0.5})), Indices({0, 2}));
    assert_almost_equal(discreteMarginal.computePDF(Point({0.0, 1.0})), 0.5, 1.0e-12, 0.0, ", discrete marginal density");

    // Marginal of a marginal composes the indices and validates them
    const Distribution composed(marginal.getMarginal(Indices({1, 0})));
    assert_almost_equal(composed.computePDF(Point({1.2, 0.2})), density, 1.0e-9, 0.0, ", composed marginal density");
    {
      Bool thrown = false;
      try
      {
        marginal.getMarginal(Indices({0, 0}));
      }
      catch (const InvalidArgumentException &)
      {
        thrown = true;
      }
      if (!thrown) throw TestFailed("expected InvalidArgumentException for duplicate marginal indices");
    }
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }


  return ExitCode::Success;
}
