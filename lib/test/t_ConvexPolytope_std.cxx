//                                               -*- C++ -*-
/**
 *  @brief The test file of the ConvexPolytope class
 *
 *  Copyright 2026 Airbus-EDF-IMACS-ONERA-Phimeca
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

    const ConvexPolytope polytope = ConvexPolytope::Intersect(first, second);
    assert_equal(polytope.getDimension(), UnsignedInteger(3));
    assert_equal(polytope.isEmpty(), Bool(false));
    assert_equal(polytope.getVertices().getSize(), UnsignedInteger(8));
    assert_equal(polytope.getVertices().getDimension(), UnsignedInteger(3));
    // Both unit cubes contribute six distinct facet planes each.
    assert_equal(polytope.getHalfSpaces().getSize(), UnsignedInteger(12));
    assert_equal(polytope.getHalfSpaces().getDimension(), UnsignedInteger(4));
    const Collection<Indices> activeSets(polytope.getActiveHalfSpaces());
    assert_equal(activeSets.getSize(), UnsignedInteger(8));

    const Sample vertices(polytope.getVertices());
    const Sample halfSpaces(polytope.getHalfSpaces());
    const Scalar tolerance = 1.0e-12;
    for (UnsignedInteger vertex = 0; vertex < vertices.getSize(); ++vertex)
    {
      for (UnsignedInteger coordinate = 0; coordinate < 3; ++coordinate)
      {
        const Scalar value = vertices(vertex, coordinate);
        if ((std::abs(value - 0.5) > tolerance) && (std::abs(value - 1.0) > tolerance))
          throw TestFailed("Unexpected intersection vertex coordinate");
      }
      const Indices active(activeSets[vertex]);
      assert_equal(active.getSize(), UnsignedInteger(3));
      for (UnsignedInteger constraint = 0; constraint < halfSpaces.getSize(); ++constraint)
      {
        Scalar slack = halfSpaces(constraint, 3);
        for (UnsignedInteger coordinate = 0; coordinate < 3; ++coordinate)
          slack += halfSpaces(constraint, coordinate) * vertices(vertex, coordinate);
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
    const ConvexPolytope empty = ConvexPolytope::Intersect(first, far);
    assert_equal(empty.getDimension(), UnsignedInteger(3));
    assert_equal(empty.isEmpty(), Bool(true));
    assert_equal(empty.getVertices().getSize(), UnsignedInteger(0));
    assert_equal(empty.getHalfSpaces().getSize(), UnsignedInteger(0));
    assert_equal(empty.getActiveHalfSpaces().getSize(), UnsignedInteger(0));

    const ConvexPolytope defaultPolytope;
    assert_equal(defaultPolytope.getDimension(), UnsignedInteger(0));
    assert_equal(defaultPolytope.isEmpty(), Bool(true));
    const ConvexPolytope fourDimensional(4);
    assert_equal(fourDimensional.getDimension(), UnsignedInteger(4));
    assert_equal(fourDimensional.isEmpty(), Bool(true));

    IntervalMesher mesher2D(Indices(2, 1));
    const Mesh squareA(mesher2D.build(Interval(Point(2, 0.0), Point(2, 1.0))));
    const Mesh squareB(mesher2D.build(Interval(Point(2, 0.5), Point(2, 1.5))));
    const ConvexPolytope square = ConvexPolytope::Intersect(squareA, squareB);
    assert_equal(square.getDimension(), UnsignedInteger(2));
    assert_equal(square.getVertices().getSize(), UnsignedInteger(4));
    assert_equal(square.getHalfSpaces().getSize(), UnsignedInteger(8));
    assert_equal(square.getHalfSpaces().getDimension(), UnsignedInteger(3));
    const Collection<Indices> squareActiveSets(square.getActiveHalfSpaces());
    assert_equal(squareActiveSets.getSize(), UnsignedInteger(4));
    for (UnsignedInteger vertex = 0; vertex < squareActiveSets.getSize(); ++vertex)
      assert_equal(squareActiveSets[vertex].getSize(), UnsignedInteger(2));

    Bool thrown = false;
    try
    {
      Mesh nonConvex(first);
      nonConvex.setIsConvex(false);
      ConvexPolytope::Intersect(nonConvex, second);
    }
    catch (const InvalidArgumentException &)
    {
      thrown = true;
    }
    if (!thrown) throw TestFailed("Non-convex mesh should be rejected");

    thrown = false;
    try
    {
      ConvexPolytope::Intersect(squareA, first);
    }
    catch (const InvalidArgumentException &)
    {
      thrown = true;
    }
    if (!thrown) throw TestFailed("Dimension mismatch should be rejected");
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
