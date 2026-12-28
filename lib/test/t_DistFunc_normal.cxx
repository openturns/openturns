//                                               -*- C++ -*-
/**
 *  @brief The test file of class DistFunc for standard methods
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
    // Normal related functions
    {
      // pNormal
      Scalar xMin = 0.1;
      Scalar xMax = 0.9;
      UnsignedInteger nX = 10;
      Point grid(nX);
      for (UnsignedInteger iX = 0; iX < nX; ++iX)
      {
        Scalar x = xMin + (xMax - xMin) * iX / (nX - 1);
        grid[iX] = x;
        fullprint << "pNormal(" << x << ")=" << DistFunc::pNormal(x) << ", complementary=" << DistFunc::pNormal(x, true) << std::endl;
      }
      fullprint << "pNormal(" << grid << ")=" << DistFunc::pNormal(grid) << std::endl;
    } // pNormal
    {
      // qNormal
      Scalar qMin = 0.1;
      Scalar qMax = 0.9;
      UnsignedInteger nQ = 10;
      Point grid(nQ);
      for (UnsignedInteger iQ = 0; iQ < nQ; ++iQ)
      {
        Scalar q = qMin + (qMax - qMin) * iQ / (nQ - 1);
        grid[iQ] = q;
        fullprint << "qNormal(" << q << ")=" << DistFunc::qNormal(q) << ", complementary=" << DistFunc::qNormal(q, true) << std::endl;
      }
      fullprint << "qNormal(" << grid << ")=" << DistFunc::qNormal(grid) << std::endl;
    } // qNormal
    {
      // rNormal
      UnsignedInteger nR = 10;
      for (UnsignedInteger iR = 0; iR < nR; ++iR)
      {
        fullprint << "rNormal()=" << DistFunc::rNormal() << std::endl;
      }
    } // rNormal
    // pNormalND (Genz algorithm)
    {
      fullprint << "MVN d=1 exact" << std::endl;
      TriangularMatrix L(1);
      L(0, 0) = 1.0;
      const Scalar p = DistFunc::pNormalND({-1.0}, {1.0}, L, 100);
      const Scalar expected = DistFunc::pNormal(1.0) - DistFunc::pNormal(-1.0);
      assert_almost_equal(p, expected);
    }
    {
      fullprint << "MVN d=2 independent" << std::endl;
      const UnsignedInteger dim = 2;
      TriangularMatrix L(dim);
      L(0, 0) = 1.0;
      L(1, 0) = 0.0;
      L(1, 1) = 1.0;
      const Point a = {-1.0, -1.0};
      const Point b = {1.0, 1.0};
      const Scalar p = DistFunc::pNormalND(a, b, L, 10000);
      const Scalar p1 = DistFunc::pNormal(1.0) - DistFunc::pNormal(-1.0);
      const Scalar expected = p1 * p1;
      assert_almost_equal(p, expected, 1e-2);
    }
    {
      fullprint << "MVN d=2 correlated" << std::endl;
      const UnsignedInteger dim = 2;
      CovarianceMatrix sigma(dim);
      sigma(0, 0) = 1.0;
      sigma(1, 0) = 0.5;
      sigma(1, 1) = 2.0;
      const TriangularMatrix L(sigma.computeCholesky());
      const Point a = {-1.0, -2.0};
      const Point b = {1.0, 2.0};
      const Scalar p = DistFunc::pNormalND(a, b, L, 10000);
      assert_almost_equal(p, 0.5, 2e-1);
    }
    {
      fullprint << "MVN d=2 with mu" << std::endl;
      const UnsignedInteger dim = 2;
      CovarianceMatrix sigma(dim);
      sigma(0, 0) = 1.0;
      sigma(1, 0) = 0.3;
      sigma(1, 1) = 1.0;
      const TriangularMatrix L(sigma.computeCholesky());
      const Point a = {-1.0, -1.0};
      const Point b = {1.0, 1.0};
      const Point mu = {0.5, -0.5};
      const Scalar p = DistFunc::pNormalND(a, b, mu, L, 10000);
      assert_almost_equal(p, 0.3808, 2e-1);
    }
    {
      fullprint << "Error: dimension mismatch" << std::endl;
      TriangularMatrix L(2);
      L(0, 0) = 1.0;
      L(1, 0) = 0.0;
      L(1, 1) = 1.0;
      try
      {
        DistFunc::pNormalND({-1.0}, {1.0}, L);
        throw TestFailed("Exception has NOT been thrown or caught!");
      }
      catch (const InvalidDimensionException &)
      {
        // expected
      }
    }
    {
      fullprint << "Error: a > b" << std::endl;
      TriangularMatrix L(1);
      L(0, 0) = 1.0;
      try
      {
        DistFunc::pNormalND({1.0}, {-1.0}, L);
        throw TestFailed("Exception has NOT been thrown or caught!");
      }
      catch (const InvalidArgumentException &)
      {
        // expected
      }
    }
    {
      fullprint << "Error: n = 0" << std::endl;
      TriangularMatrix L(1);
      L(0, 0) = 1.0;
      try
      {
        DistFunc::pNormalND({-1.0}, {1.0}, L, 0);
        throw TestFailed("Exception has NOT been thrown or caught!");
      }
      catch (const InvalidArgumentException &)
      {
        // expected
      }
    }
    {
      fullprint << "Error: L(i,i) <= 0" << std::endl;
      TriangularMatrix L(1);
      L(0, 0) = 0.0;
      try
      {
        DistFunc::pNormalND({-1.0}, {1.0}, L);
        throw TestFailed("Exception has NOT been thrown or caught!");
      }
      catch (const InvalidArgumentException &)
      {
        // expected
      }
    }
    {
      fullprint << "Edge: a == b" << std::endl;
      TriangularMatrix L(1);
      L(0, 0) = 1.0;
      const Scalar p = DistFunc::pNormalND({0.0}, {0.0}, L);
      assert_almost_equal(p, 0.0, 0.0, 1e-15);
    }
    {
      fullprint << "Edge: wide interval" << std::endl;
      const UnsignedInteger dim = 2;
      TriangularMatrix L(dim);
      L(0, 0) = 1.0;
      L(1, 0) = 0.0;
      L(1, 1) = 1.0;
      const Scalar p = DistFunc::pNormalND({-10.0, -10.0}, {10.0, 10.0}, L);
      assert_almost_equal(p, 1.0, 1.0, 1e-10);
    }
    {
      const UnsignedInteger dim = 2;
      TriangularMatrix L(dim);
      L(0, 0) = 1.0;
      L(1, 0) = 0.5;
      L(1, 1) = std::sqrt(0.75);
      const Point a = {38.47, -std::numeric_limits<Scalar>::infinity()};
      const Point b = {38.48, std::numeric_limits<Scalar>::infinity()};
      const Point mu(dim, 0.0);
      const GenzMoments moments = DistFunc::NormalMomentsND(a, b, mu, L, 4096);
      if (!(moments.mean[0] >= 38.47 && moments.mean[0] <= 38.48))
        throw TestFailed(OSS() << "Tail conditional mean out of bounds: " << moments.mean[0]);
      if (!(std::isfinite(moments.mean[0]) && std::isfinite(moments.mean[1])))
        throw TestFailed(OSS() << "Non-finite tail conditional mean: " << moments.mean);
      if (!(moments.covariance(0, 0) > 0.0))
        throw TestFailed(OSS() << "Non-positive tail conditional variance: " << moments.covariance(0, 0));
    }
    {
      const UnsignedInteger dim = 2;
      TriangularMatrix L(dim);
      L(0, 0) = 1.0;
      L(1, 0) = -0.5;
      L(1, 1) = std::sqrt(0.75);
      const Point a = {20.0, 20.0};
      const Point b = {21.0, 21.0};
      const Point mu(dim, 0.0);
      const GenzMoments moments = DistFunc::NormalMomentsND(a, b, mu, L, 1000);
      if (!(moments.mean[0] >= 20.0 && moments.mean[0] <= 21.0))
        throw TestFailed(OSS() << "Underflowing box mean out of bounds: " << moments.mean[0]);
      if (!(moments.mean[1] >= 20.0 && moments.mean[1] <= 21.0))
        throw TestFailed(OSS() << "Underflowing box mean out of bounds: " << moments.mean[1]);
      if (!(std::isfinite(moments.mean[0]) && std::isfinite(moments.mean[1])))
        throw TestFailed(OSS() << "Non-finite underflowing box mean: " << moments.mean);
      if (!(moments.covariance(0, 0) > 0.0))
        throw TestFailed(OSS() << "Non-positive underflowing box variance: " << moments.covariance(0, 0));
    }
    {
      fullprint << "MVN d=3 independent" << std::endl;
      const UnsignedInteger dim = 3;
      TriangularMatrix L(dim);
      L(0, 0) = 1.0;
      L(1, 0) = 0.0;
      L(2, 0) = 0.0;
      L(1, 1) = 1.0;
      L(2, 1) = 0.0;
      L(2, 2) = 1.0;
      const Point a = {-1.0, -1.0, -1.0};
      const Point b = {1.0, 1.0, 1.0};
      const Scalar p = DistFunc::pNormalND(a, b, L, 10000);
      const Scalar p1 = DistFunc::pNormal(1.0) - DistFunc::pNormal(-1.0);
      const Scalar expected = p1 * p1 * p1;
      assert_almost_equal(p, expected, 1e-2);
    }
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }


  return ExitCode::Success;
}
