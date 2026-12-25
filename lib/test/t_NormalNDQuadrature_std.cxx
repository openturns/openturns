//                                               -*- C++ -*-
/**
 *  @brief The test file of the N-dimensional Normal tensor quadrature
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

#include "openturns/OT.hxx"
#include "openturns/OTtestcode.hxx"
#include "openturns/NormalNDQuadrature.hxx"

using namespace OT;
using namespace OT::Test;

// Probability that an equicorrelated standard normal vector lies in a centered
// box, through the one-factor representation Z_i = sqrt(rho) F + sqrt(1 - rho)
// E_i: the coordinates are independent given F, whose density is integrated by
// the trapezoid rule. The reference is independent of the tensor rule
static Scalar equicorrelatedProbability(const Scalar rho,
                                        const Scalar halfWidth,
                                        const UnsignedInteger dimension)
{
  const Scalar root = std::sqrt(rho);
  const Scalar residual = std::sqrt(1.0 - rho);
  const Scalar step = 0.004;
  const UnsignedInteger pointNumber = 4001;
  Scalar total = 0.0;
  for (UnsignedInteger k = 0; k < pointNumber; ++k)
  {
    const Scalar factor = -8.0 + k * step;
    const Scalar conditional = DistFunc::pNormal((halfWidth - root * factor) / residual)
                               - DistFunc::pNormal((-halfWidth - root * factor) / residual);
    Scalar contribution = 1.0;
    for (UnsignedInteger j = 0; j < dimension; ++j) contribution *= conditional;
    total += DistFunc::dNormal(factor) * contribution;
  }
  return total * step;
}

int main(int, char *[])
{
  TESTPREAMBLE;
  OStream fullprint(std::cout);

  try
  {
    // The rule is measured from dimension 4 to dimension 6, and its node count
    // is the power of the marginal one: 31 in dimension 4, 23 in dimension 5
    // and 15 above. The count exceeds the largest index from dimension 17 on
    fullprint << "Dimension range and node count" << std::endl;
    if (NormalNDMaximumDimension() != 6) throw TestFailed("The largest measured dimension must be 6");
    if (NormalNDNodeNumber(4) != 923521) throw TestFailed("The dimension 4 rule must have 31^4 nodes");
    if (NormalNDNodeNumber(5) != 6436343) throw TestFailed("The dimension 5 rule must have 23^5 nodes");
    if (NormalNDNodeNumber(6) != 11390625) throw TestFailed("The dimension 6 rule must have 15^6 nodes");
    if (NormalNDNodeNumber(17) != 0) throw TestFailed("The dimension 17 count must overflow the index type");
    if (!NormalNDAffordable(6)) throw TestFailed("The dimension 6 rule must be affordable by default");
    if (NormalNDAffordable(7)) throw TestFailed("The rule must not be affordable above its measured dimension");

    // Normal-SmallDimension is a user key, and the cap is the measured range:
    // the key can lower the limit, not raise it
    const UnsignedInteger previousDimension = ResourceMap::GetAsUnsignedInteger("Normal-SmallDimension");
    ResourceMap::SetAsUnsignedInteger("Normal-SmallDimension", 7);
    if (NormalNDAffordable(7)) throw TestFailed("Raising Normal-SmallDimension must not enable the rule above dimension 6");
    ResourceMap::SetAsUnsignedInteger("Normal-SmallDimension", 3);
    if (NormalNDAffordable(4)) throw TestFailed("Lowering Normal-SmallDimension must disable the rule above it");
    ResourceMap::SetAsUnsignedInteger("Normal-SmallDimension", previousDimension);

    // The node budget is a second key, lower than the default 15^6 count when
    // the user asks it
    const UnsignedInteger previousBudget = ResourceMap::GetAsUnsignedInteger("Normal-QuadratureMaximumNodeNumber");
    ResourceMap::SetAsUnsignedInteger("Normal-QuadratureMaximumNodeNumber", 1000);
    if (NormalNDAffordable(6)) throw TestFailed("The node budget must reject the dimension 6 rule");
    ResourceMap::SetAsUnsignedInteger("Normal-QuadratureMaximumNodeNumber", previousBudget);

    // The effective box is the event cut at the numerical range of the
    // distribution and at the significant support of the density: the width
    // guard, the rule and the discarded-mass bound all work on this box
    fullprint << "Effective box" << std::endl;
    const UnsignedInteger dimension = 4;
    const Point mean(dimension, 0.0);
    const Point scale(dimension, 1.0);
    const Point rangeLower(dimension, -SpecFunc::MaxScalar);
    const Point rangeUpper(dimension, SpecFunc::MaxScalar);
    Point lower;
    Point upper;
    Point eventLower(dimension, -1.0);
    Point eventUpper(dimension, 1.0);
    if (!NormalNDEffectiveBox(eventLower, eventUpper, mean, scale, rangeLower, rangeUpper, lower, upper))
      throw TestFailed("A finite box inside the support must not be empty");
    assert_almost_equal(lower, eventLower, 0.0, 0.0);
    assert_almost_equal(upper, eventUpper, 0.0, 0.0);
    // a box entirely beyond the support is empty
    Point farLower(dimension, 6.5);
    Point farUpper(dimension, 7.0);
    if (NormalNDEffectiveBox(farLower, farUpper, mean, scale, rangeLower, rangeUpper, lower, upper))
      throw TestFailed("A box beyond the support must be empty");
    // a box straddling the support is clipped to it
    eventLower = Point(dimension, -8.0);
    eventUpper = Point(dimension, 0.5);
    if (!NormalNDEffectiveBox(eventLower, eventUpper, mean, scale, rangeLower, rangeUpper, lower, upper))
      throw TestFailed("A box straddling the support must not be empty");
    assert_almost_equal(lower, Point(dimension, -6.0), 0.0, 0.0);
    assert_almost_equal(upper, Point(dimension, 0.5), 0.0, 0.0);
    // the event is expressed in the coordinates of the distribution, and the
    // effective box in the standardized coordinates of N(0, R)
    const Point shiftedMean(dimension, 2.0);
    const Point shiftedScale(dimension, 0.5);
    Point shiftedLower(dimension, 3.0);
    Point shiftedUpper(dimension, 4.0);
    if (!NormalNDEffectiveBox(shiftedLower, shiftedUpper, shiftedMean, shiftedScale, rangeLower, rangeUpper, lower, upper))
      throw TestFailed("A shifted box inside the support must not be empty");
    assert_almost_equal(lower, Point(dimension, 2.0), 0.0, 0.0);
    assert_almost_equal(upper, Point(dimension, 4.0), 0.0, 0.0);
    // an empty or reversed box is not a domain
    eventLower = Point(dimension, 1.0);
    eventUpper = Point(dimension, 0.0);
    if (NormalNDEffectiveBox(eventLower, eventUpper, mean, scale, rangeLower, rangeUpper, lower, upper))
      throw TestFailed("A reversed box must be empty");
    // the two constants shared with Normal: the support where the density is
    // resolved, and the relative mass the restriction may discard
    assert_almost_equal(NormalNDSignificantSupport(), 6.0, 0.0, 0.0);
    assert_almost_equal(NormalNDRelativeTolerance(), 1.0e-5, 0.0, 0.0);

    // The rule is exact to rounding for independent coordinates: 31 nodes
    // integrate the standard normal density over one standard deviation to
    // machine precision, and the product rule does the same in four dimensions
    fullprint << "Independent quadrature" << std::endl;
    const CorrelationMatrix independent(dimension);
    const Point symmetricLower(dimension, -1.0);
    const Point symmetricUpper(dimension, 1.0);
    const Scalar marginal = 2.0 * DistFunc::pNormal(1.0) - 1.0;
    const Scalar independentProbability = NormalNDQuadrature(symmetricLower, symmetricUpper, independent);
    assert_almost_equal(independentProbability, std::pow(marginal, 4), 1e-12, 1e-12);

    // On an equicorrelated box with a correlation of 0.5 the rule matches the
    // reference to 1e-14 relative, well inside the accuracy documented for
    // dimension 4: the rule is exact to rounding at a width of two marginal
    // standard deviations, the error grows with the width only
    fullprint << "Equicorrelated quadrature" << std::endl;
    CorrelationMatrix equicorrelated(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i)
      for (UnsignedInteger j = 0; j < i; ++j)
        equicorrelated(i, j) = 0.5;
    const Scalar correlatedProbability = NormalNDQuadrature(symmetricLower, symmetricUpper, equicorrelated);
    const Scalar reference = equicorrelatedProbability(0.5, 1.0, dimension);
    assert_almost_equal(correlatedProbability, reference, 1e-10, 1e-10);

    // The mass discarded by the restriction is the part of the event beyond
    // the effective bounds, on each side: on this box it is the four left tails
    // beyond six standard deviations
    fullprint << "Discarded mass and marginal bound" << std::endl;
    const Point clippedLower(dimension, -6.0);
    const Point clippedUpper(dimension, 0.5);
    const Scalar discardedMass = NormalNDTruncatedMass(Interval(Point(dimension, -8.0), clippedUpper),
                                                       mean, scale, clippedLower, clippedUpper);
    assert_almost_equal(discardedMass, 4.0 * (DistFunc::pNormal(-6.0) - DistFunc::pNormal(-8.0)), 1e-12, 1e-12);
    // a box inside the support loses no mass
    assert_almost_equal(NormalNDTruncatedMass(Interval(symmetricLower, symmetricUpper), mean, scale, symmetricLower, symmetricUpper), 0.0, 0.0, 1e-15);
    // an intersection cannot carry more than its smallest marginal event
    assert_almost_equal(NormalNDMarginalBound(symmetricLower, symmetricUpper), marginal, 0.0, 1e-15);
    const Point asymmetricLower(dimension, -1.0);
    const Point asymmetricUpper(dimension, 0.5);
    assert_almost_equal(NormalNDMarginalBound(asymmetricLower, asymmetricUpper), DistFunc::pNormal(0.5) - DistFunc::pNormal(-1.0), 0.0, 1e-15);

    // The DistFunc entry exposes the same value, and rejects the inputs for
    // which the rule is not defined or not measured
    fullprint << "DistFunc entry" << std::endl;
    assert_almost_equal(DistFunc::pNormalNDQuadrature(symmetricLower, symmetricUpper, equicorrelated), correlatedProbability, 0.0, 0.0);
    try
    {
      DistFunc::pNormalNDQuadrature(Point(3, -1.0), Point(3, 1.0), CorrelationMatrix(3));
      throw TestFailed("The dimension 3 entry must throw");
    }
    catch (const InvalidDimensionException &) {}
    try
    {
      DistFunc::pNormalNDQuadrature(Point(7, -1.0), Point(7, 1.0), CorrelationMatrix(7));
      throw TestFailed("The dimension 7 entry must throw");
    }
    catch (const InvalidDimensionException &) {}
    // a singular correlation matrix has no Cholesky factor
    CorrelationMatrix singular(dimension);
    singular(1, 0) = 1.0;
    try
    {
      DistFunc::pNormalNDQuadrature(symmetricLower, symmetricUpper, singular);
      throw TestFailed("A singular correlation matrix must throw");
    }
    catch (const InvalidArgumentException &) {}
    // the width guard: the effective box is wider than the threshold
    try
    {
      DistFunc::pNormalNDQuadrature(Point(dimension, -10.0), Point(dimension, 10.0), independent);
      throw TestFailed("A box wider than the threshold must throw");
    }
    catch (const InvalidArgumentException &) {}
    // an event beyond the support is empty once clipped
    try
    {
      DistFunc::pNormalNDQuadrature(Point(dimension, 6.5), Point(dimension, 7.0), independent);
      throw TestFailed("An event beyond the support must throw");
    }
    catch (const InvalidArgumentException &) {}
    // a value outside [0, 1] is not a probability: at the width threshold the
    // rule returns 1.00015 on this dimension 5 equicorrelated matrix, and the
    // entry rejects it instead of returning it
    const UnsignedInteger wideDimension = 5;
    CorrelationMatrix stronglyCorrelated(wideDimension);
    for (UnsignedInteger i = 0; i < wideDimension; ++i)
      for (UnsignedInteger j = 0; j < i; ++j)
        stronglyCorrelated(i, j) = 0.89;
    try
    {
      DistFunc::pNormalNDQuadrature(Point(wideDimension, -4.4), Point(wideDimension, 4.4), stronglyCorrelated);
      throw TestFailed("A quadrature value above one must throw");
    }
    catch (const InvalidArgumentException &) {}

    // The union-bound lower bound is expressed in the raw coordinates of the
    // distribution, so it takes its mean and its scale: on the
    // four-dimensional event bounded at -9 of a unit normal shifted to -10,
    // every coordinate carries the marginal pNormal(1) and the bound is
    // 4 pNormal(1) - 3, about 0.365. The same event written in standard
    // coordinates, bounded at 1 with the unit parameters, gives the same
    // number, whereas the unit parameters on the raw bound would answer zero
    const Scalar standardBound = NormalNDUnionLowerBound(Point(4, SpecFunc::LowestScalar), Point(4, 1.0), Point(4, 0.0), Point(4, 1.0));
    const Scalar shiftedBound = NormalNDUnionLowerBound(Point(4, SpecFunc::LowestScalar), Point(4, -9.0), Point(4, -10.0), Point(4, 1.0));
    if (!(std::abs(shiftedBound - standardBound) < 1e-15))
      throw TestFailed("The union bound must not depend on the location of the distribution");
    if (!(shiftedBound > 0.3))
      throw TestFailed("The union bound of the shifted event is not the marginal bound");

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
