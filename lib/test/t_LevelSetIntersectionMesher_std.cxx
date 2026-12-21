//                                               -*- C++ -*-
/**
 *  @brief The test file of the LevelSetIntersectionMesher class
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
#include <cmath>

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
    ResourceMap::SetAsBool("LevelSetMesher-SolveEquation", true);

    // Default constructor and accessors
    LevelSetIntersectionMesher defaultMesher;
    if (!defaultMesher.getUseQEF())
      throw TestFailed("QEF must be on by default");
    if (!defaultMesher.getUseFeatureGraph())
      throw TestFailed("feature graph must be on by default");
    fullprint << "defaultMesher=" << defaultMesher << std::endl;

    LevelSetIntersectionMesher mesher(Indices(2, 8));
    mesher.setUseQEF(false);
    if (mesher.getUseQEF())
      throw TestFailed("setUseQEF failed");
    mesher.setUseQEF(true);
    if (!mesher.getUseQEF())
      throw TestFailed("setUseQEF failed");
    mesher.setUseFeatureGraph(false);
    if (mesher.getUseFeatureGraph())
      throw TestFailed("setUseFeatureGraph failed");
    mesher.setUseFeatureGraph(true);
    if (!mesher.getUseFeatureGraph())
      throw TestFailed("setUseFeatureGraph failed");
    fullprint << "mesher=" << mesher << std::endl;

    // Single level set parity with LevelSetMesher
    SymbolicFunction disk(Description::BuildDefault(2, "x"), Description(1, "(x0-0.2)^2+x1^2"));
    LevelSet diskLevelSet(disk, LessOrEqual(), 1.0);
    Collection<LevelSet> singleton(0);
    singleton.add(diskLevelSet);
    const Interval diskBox(Point(2, -1.5), Point(2, 1.5));
    LevelSetIntersectionMesher singleMesher(Indices(2, 12));
    LevelSetMesher referenceMesher(Indices(2, 12));
    referenceMesher.setUseQEF(true);
    Mesh singleMesh = singleMesher.build(singleton, diskBox);
    Mesh referenceMesh = referenceMesher.build(diskLevelSet, diskBox);
    assert_almost_equal(singleMesh.getVolume(), referenceMesh.getVolume(), 1.0e-12, 1.0e-12, "single parity volume");
    assert_almost_equal(singleMesh.getVertices(), referenceMesh.getVertices(), 1.0e-12, 1.0e-12, "single parity vertices");

    // 2D lens of two disks
    SymbolicFunction disk1(Description::BuildDefault(2, "x"), Description(1, "(x0+0.5)^2+x1^2"));
    SymbolicFunction disk2(Description::BuildDefault(2, "x"), Description(1, "(x0-0.5)^2+x1^2"));
    Collection<LevelSet> lens(0);
    lens.add(LevelSet(disk1, LessOrEqual(), 1.0));
    lens.add(LevelSet(disk2, LessOrEqual(), 1.0));
    const Interval lensBox(Point(2, -1.6), Point(2, 1.6));
    LevelSetIntersectionMesher lensMesher(Indices(2, 16));
    Mesh lensMesh = lensMesher.build(lens, lensBox);
    if (!lensMesh.isValid())
      throw TestFailed("invalid 2D lens mesh");
    const Scalar lensExact = 8.0 * std::atan(1.0) / 3.0 - 0.5 * std::sqrt(3.0);
    assert_almost_equal(lensMesh.getVolume(), lensExact, 1.0e-9, 3.0e-2, "wrong 2D lens volume");
    Point upperTipPoint(2);
    upperTipPoint[0] = 0.0;
    upperTipPoint[1] = 0.5 * std::sqrt(3.0);
    Scalar tipDistance = std::numeric_limits<Scalar>::infinity();
    for (UnsignedInteger i = 0; i < lensMesh.getVerticesNumber(); ++i)
      tipDistance = std::min(tipDistance, (lensMesh.getVertex(i) - upperTipPoint).norm());
    if (!(tipDistance < 1.0e-5))
      throw TestFailed("2D lens tip must be recovered");

    // 2D box built from four half-spaces: feature graph recovers exact corners
    Collection<LevelSet> box2D(0);
    box2D.add(LevelSet(SymbolicFunction(Description::BuildDefault(2, "x"), Description(1, "x0-0.5")), LessOrEqual(), 0.0));
    box2D.add(LevelSet(SymbolicFunction(Description::BuildDefault(2, "x"), Description(1, "x1-0.5")), LessOrEqual(), 0.0));
    box2D.add(LevelSet(SymbolicFunction(Description::BuildDefault(2, "x"), Description(1, "-x0-0.5")), LessOrEqual(), 0.0));
    box2D.add(LevelSet(SymbolicFunction(Description::BuildDefault(2, "x"), Description(1, "-x1-0.5")), LessOrEqual(), 0.0));
    const Interval box2DBox(Point(2, -1.0), Point(2, 1.0));
    LevelSetIntersectionMesher boxMesher2D(Indices(2, 6));
    boxMesher2D.setUseQEF(false);
    Mesh boxFeatureMesh = boxMesher2D.build(box2D, box2DBox);
    boxMesher2D.setUseFeatureGraph(false);
    Mesh boxNoFeatureMesh = boxMesher2D.build(box2D, box2DBox);
    assert_almost_equal(boxFeatureMesh.getVolume(), 1.0, 1.0e-9, 1.0e-9, "wrong 2D box volume");
    if (!(boxFeatureMesh.getVolume() > boxNoFeatureMesh.getVolume() + 1.0e-2))
      throw TestFailed("feature graph must improve 2D box volume");
    Point corner(2, 0.5);
    Scalar cornerDistance = std::numeric_limits<Scalar>::infinity();
    for (UnsignedInteger i = 0; i < boxFeatureMesh.getVerticesNumber(); ++i)
      cornerDistance = std::min(cornerDistance, (boxFeatureMesh.getVertex(i) - corner).norm());
    if (!(cornerDistance < 1.0e-6))
      throw TestFailed("2D box corner must be recovered");

    // 3D lens of two spheres
    SymbolicFunction sphere1(Description::BuildDefault(3, "x"), Description(1, "(x0+0.5)^2+x1^2+x2^2"));
    SymbolicFunction sphere2(Description::BuildDefault(3, "x"), Description(1, "(x0-0.5)^2+x1^2+x2^2"));
    Collection<LevelSet> lens3D(0);
    lens3D.add(LevelSet(sphere1, LessOrEqual(), 1.0));
    lens3D.add(LevelSet(sphere2, LessOrEqual(), 1.0));
    Point lensLower3D(3);
    lensLower3D[0] = -1.5;
    lensLower3D[1] = -1.0;
    lensLower3D[2] = -1.0;
    Point lensUpper3D(3);
    lensUpper3D[0] = 1.5;
    lensUpper3D[1] = 1.0;
    lensUpper3D[2] = 1.0;
    const Interval lensBox3D(lensLower3D, lensUpper3D);
    LevelSetIntersectionMesher lensMesher3D(Indices(3, 12));
    Mesh lensMesh3D = lensMesher3D.build(lens3D, lensBox3D);
    if (!lensMesh3D.isValid())
      throw TestFailed("invalid 3D lens mesh");
    const Scalar lensExact3D = 5.0 * std::atan(1.0) / 3.0;
    assert_almost_equal(lensMesh3D.getVolume(), lensExact3D, 1.0e-9, 5.0e-2, "wrong 3D lens volume");
    UnsignedInteger circleVertices = 0;
    for (UnsignedInteger i = 0; i < lensMesh3D.getVerticesNumber(); ++i)
    {
      const Point vertex(lensMesh3D.getVertex(i));
      if ((std::abs(vertex[0]) < 1.0e-4) && (std::abs(vertex[1] * vertex[1] + vertex[2] * vertex[2] - 0.75) < 1.0e-6))
        ++circleVertices;
    }
    if (circleVertices == 0)
      throw TestFailed("3D lens feature curve must carry exact vertices");

    // 3D box built from six half-spaces
    Collection<LevelSet> box3D(0);
    box3D.add(LevelSet(SymbolicFunction(Description::BuildDefault(3, "x"), Description(1, "x0-0.5")), LessOrEqual(), 0.0));
    box3D.add(LevelSet(SymbolicFunction(Description::BuildDefault(3, "x"), Description(1, "x1-0.5")), LessOrEqual(), 0.0));
    box3D.add(LevelSet(SymbolicFunction(Description::BuildDefault(3, "x"), Description(1, "x2-0.5")), LessOrEqual(), 0.0));
    box3D.add(LevelSet(SymbolicFunction(Description::BuildDefault(3, "x"), Description(1, "-x0-0.5")), LessOrEqual(), 0.0));
    box3D.add(LevelSet(SymbolicFunction(Description::BuildDefault(3, "x"), Description(1, "-x1-0.5")), LessOrEqual(), 0.0));
    box3D.add(LevelSet(SymbolicFunction(Description::BuildDefault(3, "x"), Description(1, "-x2-0.5")), LessOrEqual(), 0.0));
    const Interval box3DBox(Point(3, -1.0), Point(3, 1.0));
    LevelSetIntersectionMesher boxMesher3D(Indices(3, 6));
    boxMesher3D.setUseQEF(false);
    Mesh boxFeatureMesh3D = boxMesher3D.build(box3D, box3DBox);
    boxMesher3D.setUseFeatureGraph(false);
    Mesh boxNoFeatureMesh3D = boxMesher3D.build(box3D, box3DBox);
    if (!(boxFeatureMesh3D.getVolume() > boxNoFeatureMesh3D.getVolume() + 1.0e-2))
      throw TestFailed("feature graph must improve 3D box volume");
    assert_almost_equal(boxFeatureMesh3D.getVolume(), 0.9718364197530864, 1.0e-9, 1.0e-6, "wrong 3D box volume");

    // Validation
    try
    {
      LevelSetIntersectionMesher(Indices(2, 4)).build(Collection<LevelSet>(0), lensBox);
      throw TestFailed("empty collection must raise");
    }
    catch (const InvalidArgumentException &)
    {
      // expected
    }
    try
    {
      LevelSetIntersectionMesher(Indices(2, 4)).build(lens, Interval(Point(3, -1.0), Point(3, 1.0)));
      throw TestFailed("bounding box dimension mismatch must raise");
    }
    catch (const InvalidArgumentException &)
    {
      // expected
    }
    try
    {
      LevelSetIntersectionMesher badMesher(Indices(2, 0));
      throw TestFailed("invalid discretization must raise");
    }
    catch (const InvalidArgumentException &)
    {
      // expected
    }
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
