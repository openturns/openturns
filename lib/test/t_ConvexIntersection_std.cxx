//                                               -*- C++ -*-
/**
 *  @brief The test file of the convex mesh intersection kernel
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
#include <algorithm>
#include <cmath>

#include "openturns/OT.hxx"
#include "openturns/OTtestcode.hxx"
#include "ConvexIntersection.hxx"

using namespace OT;
using namespace OT::Test;

int main(int, char *[])
{
  TESTPREAMBLE;

  try
  {
    IntervalMesher mesher(Indices(3, 1));
    const Mesh first(mesher.build(Interval(Point(3, 0.0), Point(3, 1.0))));
    const Mesh second(mesher.build(Interval(Point(3, 0.5), Point(3, 1.5))));

    const ConvexIntersection::ConvexPolytope polytope =
      ConvexIntersection::IntersectPolytope(first, second);
    assert_equal(polytope.dimension, UnsignedInteger(3));
    assert_equal(polytope.vertices.getDimension(), UnsignedInteger(3));
    assert_equal(polytope.vertices.getSize(), UnsignedInteger(8));
    // Both unit cubes contribute six distinct facet planes each.
    assert_equal(polytope.halfSpaces.getSize(), UnsignedInteger(12));
    assert_equal(polytope.activeHalfSpaces.getSize(), UnsignedInteger(8));

    const Scalar tolerance = 1.0e-12;
    for (UnsignedInteger vertex = 0; vertex < polytope.vertices.getSize(); ++vertex)
    {
      for (UnsignedInteger coordinate = 0; coordinate < polytope.dimension; ++coordinate)
      {
        const Scalar value = polytope.vertices(vertex, coordinate);
        if ((std::abs(value - 0.5) > tolerance) && (std::abs(value - 1.0) > tolerance))
          throw TestFailed("Unexpected intersection vertex coordinate");
      }
      const Indices active(polytope.activeHalfSpaces[vertex]);
      assert_equal(active.getSize(), UnsignedInteger(3));
      for (UnsignedInteger constraint = 0; constraint < polytope.halfSpaces.getSize(); ++constraint)
      {
        const Collection<Scalar> & terms = polytope.halfSpaces[constraint];
        Scalar slack = terms[polytope.dimension];
        for (UnsignedInteger coordinate = 0; coordinate < polytope.dimension; ++coordinate)
          slack += terms[coordinate] * polytope.vertices(vertex, coordinate);
        if (slack < -tolerance)
          throw TestFailed("Intersection vertex violates a supporting half-space");
        if (std::binary_search(active.begin(), active.end(), constraint))
        {
          if (std::abs(slack) > tolerance)
            throw TestFailed("Active half-space is not tight at its vertex");
        }
      }
    }

    const Mesh far(mesher.build(Interval(Point(3, 3.0), Point(3, 4.0))));
    const ConvexIntersection::ConvexPolytope empty =
      ConvexIntersection::IntersectPolytope(first, far);
    assert_equal(empty.dimension, UnsignedInteger(3));
    assert_equal(empty.vertices.getSize(), UnsignedInteger(0));
    assert_equal(empty.activeHalfSpaces.getSize(), UnsignedInteger(0));
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
