//                                               -*- C++ -*-
/**
 *  @brief The test file of class FlippedCopula for standard methods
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
    // Default constructor is a valid 1D independent copula
    FlippedCopula defaultCopula;
    if (defaultCopula.getDimension() != 1) throw TestFailed("default dimension");
    if (defaultCopula.getFlippedIndices().getSize() != 0) throw TestFailed("default flips");
    if (!defaultCopula.isCopula()) throw TestFailed("default isCopula");
    if (!defaultCopula.hasIndependentCopula()) throw TestFailed("default independent");
    assert_almost_equal(defaultCopula.getRange().getLowerBound(), Point(1, 0.0));
    assert_almost_equal(defaultCopula.getRange().getUpperBound(), Point(1, 1.0));

    // Bivariate single flip against the base copula
    FrankCopula base(2.0);
    Indices flippedIndices(1, 0);
    FlippedCopula copula(base, flippedIndices);
    if (!copula.isCopula()) throw TestFailed("copula isCopula");
    if (copula.getDimension() != 2) throw TestFailed("copula dimension");
    if (copula.getFlippedIndices() != flippedIndices) throw TestFailed("copula flips");
    if (copula.getBaseCopula() != base) throw TestFailed("copula base");
    if (copula.getCopula().getImplementation()->getClassName() != "FlippedCopula") throw TestFailed("copula getCopula");

    Point reflected(2);
    Point u = {0.3, 0.4};
    reflected[0] = 1.0 - u[0];
    reflected[1] = u[1];
    assert_almost_equal(copula.computePDF(u), base.computePDF(reflected), 1e-12);
    assert_almost_equal(copula.computeLogPDF(u), base.computeLogPDF(reflected), 1e-12);
    assert_almost_equal(copula.computeCDF(u), u[1] - base.computeCDF(reflected), 1e-12);
    assert_almost_equal(copula.computeCDF(Point({0.0, 0.5})), 0.0);
    assert_almost_equal(copula.computeCDF(Point({2.0, 0.5})), 0.5);
    assert_almost_equal(copula.computeCDF(Point({0.5, 2.0})), 0.5);

    const Interval box(Point({0.1, 0.3}), Point({0.2, 0.4}));
    const Interval mappedBox(Point({0.8, 0.3}), Point({0.9, 0.4}));
    assert_almost_equal(copula.computeProbability(box), base.computeProbability(mappedBox), 1e-12);

    // Clone, equality and string conversion
    FlippedCopula copy(*copula.clone());
    if (!(copy == copula)) throw TestFailed("clone equality");
    copy.setFlippedIndices(Indices());
    if (copy == copula) throw TestFailed("changed flips equality");
    copy.setFlippedIndices(flippedIndices);
    if (!(copy == copula)) throw TestFailed("restored flips equality");
    fullprint << "copula=" << copula << std::endl;
    fullprint << "repr=" << copula.__repr__() << std::endl;

    // 3D normal copula with two flipped coordinates
    CorrelationMatrix R(3);
    R(0, 1) = 0.4;
    R(0, 2) = 0.2;
    R(1, 2) = 0.3;
    NormalCopula normalBase(R);
    Indices twoFlips(2);
    twoFlips[0] = 2;
    twoFlips[1] = 0;
    FlippedCopula normalFlipped(normalBase, twoFlips);
    if (normalFlipped.getDimension() != 3) throw TestFailed("normal dimension");
    const Indices canonicalFlips(normalFlipped.getFlippedIndices());
    if (canonicalFlips.getSize() != 2) throw TestFailed("canonical flips size");
    if (canonicalFlips[0] != 0) throw TestFailed("canonical flips first");
    if (canonicalFlips[1] != 2) throw TestFailed("canonical flips second");
    const Point normalPoint = {0.2, 0.5, 0.7};
    const Point normalReflected = {0.8, 0.5, 0.3};
    assert_almost_equal(normalFlipped.computePDF(normalPoint), normalBase.computePDF(normalReflected), 1e-10);
    assert_almost_equal(normalFlipped.computeLogPDF(normalPoint), normalBase.computeLogPDF(normalReflected), 1e-10);

    // Reflected coordinate outside the support must be clamped before the base CDF
    FlippedCopula singularCopula(MarshallOlkinCopula(0.5, 0.5), Indices(1, 0));
    assert_almost_equal(singularCopula.computeCDF(Point({1.2, 0.4})), 0.4, 1e-12, 1e-12);

    // Parameter updates preserve the wrapper description
    FlippedCopula describedCopula(FrankCopula(2.0), Indices(1, 1));
    Description customDescription(2);
    customDescription[0] = "first";
    customDescription[1] = "second";
    describedCopula.setDescription(customDescription);
    describedCopula.setParameter(Point(1, 1.5));
    if (describedCopula.getDescription() != customDescription) throw TestFailed("description preserved");

    // Low degrees of freedom must not require a covariance lookup
    CorrelationMatrix studentR(2);
    studentR(0, 1) = 0.3;
    StudentCopula studentBase(1.5, studentR);
    FlippedCopula studentCopula(studentBase, Indices(1, 0));
    if (studentCopula.getStandardDistribution().getImplementation()->getClassName() != "Student") throw TestFailed("student standard distribution");
    const Point studentPoint = {0.25, 0.6};
    const Point reflectedStudentPoint = {0.75, 0.6};
    const Point studentImage(studentCopula.getIsoProbabilisticTransformation()(studentPoint));
    assert_almost_equal(studentImage, studentBase.getIsoProbabilisticTransformation()(reflectedStudentPoint), 1e-8, 1e-10);
    assert_almost_equal(studentCopula.getInverseIsoProbabilisticTransformation()(studentImage), studentPoint, 1e-8, 1e-10);
    assert_almost_equal(studentCopula.computeCDF(studentPoint), 0.6 - studentBase.computeCDF(reflectedStudentPoint), 1e-8, 1e-10);

    // Invalid constructions
    Bool raised = false;
    try
    {
      FlippedCopula invalid(Normal(), Indices(1, 0));
    }
    catch (const InvalidArgumentException &)
    {
      raised = true;
    }
    if (!raised) throw TestFailed("non-copula base not rejected");

    raised = false;
    try
    {
      FlippedCopula invalid(FrankCopula(2.0), Indices(1, 2));
    }
    catch (const InvalidArgumentException &)
    {
      raised = true;
    }
    if (!raised) throw TestFailed("out-of-range flip not rejected");

    raised = false;
    try
    {
      Indices duplicates(2);
      duplicates[0] = 0;
      duplicates[1] = 0;
      FlippedCopula invalid(FrankCopula(2.0), duplicates);
    }
    catch (const InvalidArgumentException &)
    {
      raised = true;
    }
    if (!raised) throw TestFailed("duplicate flip not rejected");
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
