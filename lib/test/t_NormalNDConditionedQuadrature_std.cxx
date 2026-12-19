//                                               -*- C++ -*-
/**
 *  @brief The test file of the N-dimensional Normal conditioned quadrature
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
#include <limits>

#include "openturns/OT.hxx"
#include "openturns/OTtestcode.hxx"
#include "openturns/NormalNDQuadrature.hxx"

using namespace OT;
using namespace OT::Test;

// The equicorrelated references below are the one-factor integral
//     P = int phi(f) prod_j [Phi((b_j - sqrt(rho) f) / sqrt(1 - rho))
//                            - Phi((a_j - sqrt(rho) f) / sqrt(1 - rho))] df
// evaluated with mpmath at 40 significant digits, the line being split around
// the layers where each factor saturates: the coordinates
// Z_j = sqrt(rho) F + sqrt(1 - rho) E_j are independent given F, so this
// reference shares no code with the peeling under test. The independent
// coordinate reference is the product of the marginal probabilities, which is
// exact.

// Equicorrelated correlation matrix
static CorrelationMatrix equicorrelatedMatrix(const UnsignedInteger dimension,
                                              const Scalar rho)
{
  CorrelationMatrix matrix(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    for (UnsignedInteger j = 0; j < i; ++j)
      matrix(i, j) = rho;
  return matrix;
}

// Check a centered box of an equicorrelated matrix against its one-factor
// reference, and report the relative error
static void checkAgainstReference(const Point & lower,
                                  const Point & upper,
                                  const CorrelationMatrix & matrix,
                                  const Scalar reference,
                                  const String & label,
                                  OStream & fullprint)
{
  const Scalar value = DistFunc::pNormalNDConditioned(lower, upper, matrix);
  const Scalar error = std::abs(value - reference);
  fullprint << label << ": value=" << value
            << " reference=" << reference
            << " error=" << error
            << " relative error=" << error / std::abs(reference)
            << std::endl;
  assert_almost_equal(value, reference, 1.0e-12, 0.0, label);
}

int main(int, char *[])
{
  TESTPREAMBLE;
  OStream fullprint(std::cout);

  try
  {
    // Equicorrelated box of dimension 4, [-1, 1]^4: the correlation is far from
    // singular at 0.9 and close to it at 0.9999, where the smallest eigenvalue
    // is 1e-4
    fullprint << "Equicorrelated boxes" << std::endl;
    const UnsignedInteger dimension4 = 4;
    const Point lower4(dimension4, -1.0);
    const Point upper4(dimension4, 1.0);
    checkAgainstReference(lower4, upper4, equicorrelatedMatrix(dimension4, 0.9),
                          0.5114462695823833557, "rho=0.9, [-1,1]^4", fullprint);
    checkAgainstReference(lower4, upper4, equicorrelatedMatrix(dimension4, 0.9999),
                          0.6776945771253747637, "rho=0.9999, [-1,1]^4", fullprint);
    // Dimension 5, [-1, 1]^5
    const UnsignedInteger dimension5 = 5;
    checkAgainstReference(Point(dimension5, -1.0), Point(dimension5, 1.0),
                          equicorrelatedMatrix(dimension5, 0.999),
                          0.6646983481016709370, "rho=0.999, [-1,1]^5", fullprint);
    // A one-sided box, the shape a CDF requests: the lower bound sits at eight
    // marginal standard deviations, where the density is negligible, and the
    // saturation abscissa of the upper bound is the endpoint of the outer
    // integral, which is the configuration the geometric clustering covers
    checkAgainstReference(Point(dimension4, -8.0), Point(dimension4, 0.0),
                          equicorrelatedMatrix(dimension4, 0.9999),
                          0.4958933606343827077, "rho=0.9999, [-8,0]^4", fullprint);

    // The correlation matrix of issue #3475: the first two coordinates are
    // correlated at 1 - 1e-6, so the smallest eigenvalue of the matrix is
    // 1e-6, far below the conditioning threshold of the tensor quadrature
    fullprint << "Issue #3475 matrix" << std::endl;
    CorrelationMatrix nearSingular(dimension4);
    nearSingular(1, 0) = 1.0 - 1.0e-6;
    nearSingular(2, 0) = 0.5;
    nearSingular(2, 1) = 0.5;
    nearSingular(3, 2) = 0.3;
    // Reference: adaptive quadrature of the pair (X0, X1) in the form
    // X1 = r X0 + sqrt(1 - r^2) E, the truncation of E being analytic, with the
    // conditional bivariate probability of (X2, X3) integrated adaptively, after
    // an independent tensor Gauss-Legendre check on a well-conditioned matrix;
    // that route returns 0.3487630528797121 to 0.3487630528797166 depending on
    // its inner rule, i.e. this reference to 6e-15, and the kernel recomputes
    // the quoted double exactly
    checkAgainstReference(lower4, upper4, nearSingular,
                          0.34876305287971815, "issue #3475, [-1,1]^4", fullprint);

    // Independent coordinates: every coordinate is a valid peel direction and
    // the product of the marginals is exact
    fullprint << "Independent coordinates" << std::endl;
    const CorrelationMatrix independent(dimension4);
    const Scalar marginal = 2.0 * DistFunc::pNormal(1.0) - 1.0;
    const Scalar independentValue = DistFunc::pNormalNDConditioned(lower4, upper4, independent);
    fullprint << "independent: value=" << independentValue
              << " reference=" << std::pow(marginal, 4)
              << " error=" << std::abs(independentValue - std::pow(marginal, 4))
              << std::endl;
    assert_almost_equal(independentValue, std::pow(marginal, 4), 1.0e-12, 0.0);

    // A narrow box on independent coordinates: the leaf subtracts eight CDF
    // products which are nearly equal, and the former inclusion-exclusion
    // returned 1.9e-17 for a probability of 4.2e-23. The product of the
    // marginal interval probabilities is exact for independent coordinates;
    // the relative tolerance is the rounding of the narrow differences, not a
    // property of the recursion
    fullprint << "Independent narrow box" << std::endl;
    const Point narrowLower({-1.0, 0.1, 0.1, 0.2});
    const Point narrowUpper({1.0, 0.1000001, 0.1000001, 0.2000001});
    const Scalar narrowReference = (DistFunc::pNormal(narrowUpper[0]) - DistFunc::pNormal(narrowLower[0]))
                                   * (DistFunc::pNormal(narrowUpper[1]) - DistFunc::pNormal(narrowLower[1]))
                                   * (DistFunc::pNormal(narrowUpper[2]) - DistFunc::pNormal(narrowLower[2]))
                                   * (DistFunc::pNormal(narrowUpper[3]) - DistFunc::pNormal(narrowLower[3]));
    const Scalar narrowValue = DistFunc::pNormalNDConditioned(narrowLower, narrowUpper, CorrelationMatrix(dimension4));
    fullprint << "independent narrow: value=" << narrowValue
              << " reference=" << narrowReference << std::endl;
    assert_almost_equal(narrowValue, narrowReference, 1.0e-8, 0.0);

    // A coordinate whose width is below the rounding level of the conditioning
    // shift: the conditional bounds of the kept coordinate coincide and the
    // leaf answers zero. The weakest eigenspace of an equicorrelated matrix is
    // degenerate, so the peel order used to depend on the eigenvector basis;
    // it is chosen by the narrowest box now, and the value is the analytic
    // reduction P = phi(0) * P(kept box | X1 = 0) * width
    fullprint << "Thin box" << std::endl;
    CorrelationMatrix equicorrelated(dimension4);
    for (UnsignedInteger i = 0; i < dimension4; ++i)
      for (UnsignedInteger j = 0; j < i; ++j)
        equicorrelated(i, j) = 0.9375;
    const Point thinLower({1.0, 0.0, -1.0, -1.0});
    const Point thinUpper({2.0, 1.0e-17, 1.0, 1.0});
    const Scalar thinValue = DistFunc::pNormalNDConditioned(thinLower, thinUpper, equicorrelated);
    const Scalar thinScale = std::sqrt(1.0 - 0.9375 * 0.9375);
    const Scalar thinCorrelation = 0.9375 / (1.0 + 0.9375);
    const Scalar keptProbability = DistFunc::pNormal3D(1.0 / thinScale, -1.0 / thinScale, -1.0 / thinScale,
                                                       2.0 / thinScale, 1.0 / thinScale, 1.0 / thinScale,
                                                       thinCorrelation, thinCorrelation, thinCorrelation);
    const Scalar thinReference = SpecFunc::ISQRT2PI * keptProbability * 1.0e-17;
    fullprint << "thin box: value=" << thinValue
              << " reference=" << thinReference << std::endl;
    assert_almost_equal(thinValue, thinReference, 1.0e-8, 0.0);

    // The kernel is exposed unchanged by the DistFunc entry
    fullprint << "Kernel and entry" << std::endl;
    assert_almost_equal(NormalNDConditionedQuadrature(lower4, upper4, nearSingular),
                        DistFunc::pNormalNDConditioned(lower4, upper4, nearSingular),
                        0.0, 0.0);

    // A positive-definite matrix with two eigenvalues of nearly equal modulus
    // (1.98105 and 2.01895, the other two being 1e-6) exhausted the preliminary
    // largest-eigenvalue iteration of the former peel selection, which raised an
    // InternalException after its default 50 iterations and took the whole call
    // with it; the direction is read from the full symmetric eigensolver now.
    // The value is not asserted: this matrix has no independent reference in the
    // test, and the defect under test is the aborted call, not an accuracy
    // claim.
    fullprint << "Equal largest eigenvalue moduli" << std::endl;
    const Scalar theta[4] = {5.5292508914134881, 5.906120163899069,
                             4.3179774344462558, 0.81475918825291149};
    CorrelationMatrix equalModule(dimension4);
    for (UnsignedInteger i = 0; i < dimension4; ++i)
      for (UnsignedInteger j = 0; j < i; ++j)
        equalModule(i, j) = (1.0 - 1.0e-6) * std::cos(theta[i] - theta[j]);
    if (!equalModule.isPositiveDefinite())
      throw TestFailed("The regression matrix must be positive definite");
    const Scalar equalModuleValue = DistFunc::pNormalNDConditioned(lower4, upper4, equalModule);
    fullprint << "equal module: value=" << equalModuleValue << std::endl;
    if (!std::isfinite(equalModuleValue) || (equalModuleValue < 0.0) || (equalModuleValue > 1.0))
      throw TestFailed("The conditioned quadrature must answer a probability on the regression matrix");

    // The kernel rejects the dimensions it is not measured in
    fullprint << "Exceptions" << std::endl;
    try
    {
      NormalNDConditionedQuadrature(Point(3, -1.0), Point(3, 1.0), CorrelationMatrix(3));
      throw TestFailed("The dimension 3 kernel must throw");
    }
    catch (const InvalidDimensionException &) {}
    try
    {
      DistFunc::pNormalNDConditioned(Point(3, -1.0), Point(3, 1.0), CorrelationMatrix(3));
      throw TestFailed("The dimension 3 entry must throw");
    }
    catch (const InvalidDimensionException &) {}
    try
    {
      DistFunc::pNormalNDConditioned(Point(7, -1.0), Point(7, 1.0), CorrelationMatrix(7));
      throw TestFailed("The dimension 7 entry must throw");
    }
    catch (const InvalidDimensionException &) {}
    // a reversed box is not a domain
    try
    {
      Point reversedLower(lower4);
      reversedLower[2] = 2.0;
      DistFunc::pNormalNDConditioned(reversedLower, upper4, equicorrelatedMatrix(dimension4, 0.9));
      throw TestFailed("A reversed box must throw");
    }
    catch (const InvalidArgumentException &) {}
    // a point carries no probability
    assert_almost_equal(DistFunc::pNormalNDConditioned(lower4, lower4, equicorrelatedMatrix(dimension4, 0.9)), 0.0, 0.0, 0.0);
    // A positive-width slice whose transformed bounds collapse at an interior
    // quadrature node is not an empty slice: the kernel reports its failure
    // sentinel instead of a finite zero.
    CorrelationMatrix collapsedSlice(dimension4);
    collapsedSlice(1, 0) = 0.7;
    collapsedSlice(2, 0) = 0.7;
    try
    {
      const Point collapsedLower({0.0, 0.01, -1.0, -1.0});
      const Scalar justAboveShift = std::nextafter(0.01, std::numeric_limits<Scalar>::infinity());
      const Point collapsedUpper({0.125, justAboveShift, 1.0, 1.0});
      DistFunc::pNormalNDConditioned(collapsedLower, collapsedUpper, collapsedSlice);
      throw TestFailed("A collapsed positive-width slice must throw");
    }
    catch (const InvalidArgumentException &) {}
    // a singular correlation matrix has no conditioning block to invert
    CorrelationMatrix singular(dimension4);
    singular(1, 0) = 1.0;
    try
    {
      DistFunc::pNormalNDConditioned(lower4, upper4, singular);
      throw TestFailed("A singular correlation matrix must throw");
    }
    catch (const InvalidArgumentException &) {}
    // The last guard of the entry rejects a value outside [0, 1]. The recursion
    // integrates an exact conditional probability by a converging rule, so no
    // input was found which reaches it: the guard is a last resort against a
    // breakdown of the recursion, not a measured path, and it is not exercised
    // here.

    fullprint << "Test succeeded" << std::endl;
  }
  catch (const TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return EXIT_FAILURE;
  }
  catch (const Exception & ex)
  {
    std::cerr << "Exception: " << ex.what() << std::endl;
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
