//                                               -*- C++ -*-
/**
 *  @brief The test file of AnalyticalResult class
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

    /* We create a numerical math function */
    Description input(4);
    input[0] = "E";
    input[1] = "F";
    input[2] = "L";
    input[3] = "I";
    SymbolicFunction myFunction(input, Description(1, "-F*L^3/(3*E*I)"));

    UnsignedInteger dim = myFunction.getInputDimension();
    /* We create a normal distribution point of dimension 1 */
    Point mean(dim, 0.0);
    mean[0] = 50.0; // E
    mean[1] =  1.0; // F
    mean[2] = 10.0; // L
    mean[3] =  5.0; // I
    Point sigma(dim, 1.0);
    IdentityMatrix R(dim);
    Normal myDistribution(mean, sigma, R);

    /* We create a 'usual' RandomVector from the Distribution */
    RandomVector vect(myDistribution);

    /* We create a composite random vector */
    CompositeRandomVector output(myFunction, vect);

    /* We create an Event from this RandomVector */
    ThresholdEvent myEvent(output, Less(), -3.0);

    /* We create an AnalyticalResult based on fictive results */
    AnalyticalResult result(sigma, myEvent, false);

    Point expectedStandard(4, 1.0);
    assert_almost_equal(result.getStandardSpaceDesignPoint(), expectedStandard);
    Point expectedPhysical(4);
    expectedPhysical[0] = 51.0;
    expectedPhysical[1] = 2.0;
    expectedPhysical[2] = 11.0;
    expectedPhysical[3] = 6.0;
    assert_almost_equal(result.getPhysicalSpaceDesignPoint(), expectedPhysical);
    if (result.getIsStandardPointOriginInFailureSpace()) throw TestFailed("Origin must not be in the failure space");
    Point expectedImportance(4, 0.25);
    assert_almost_equal(Point(result.getImportanceFactors()), expectedImportance);
    assert_almost_equal(Point(result.getImportanceFactors(AnalyticalResult::CLASSICAL)), expectedImportance);
    Point expectedPhysicalImportance(4);
    expectedPhysicalImportance[0] = 0.00109055676978887;
    expectedPhysicalImportance[1] = 0.709134539555215;
    expectedPhysicalImportance[2] = 0.21098217705775;
    expectedPhysicalImportance[3] = 0.0787927266172461;
    assert_almost_equal(Point(result.getImportanceFactors(AnalyticalResult::PHYSICAL)), expectedPhysicalImportance);
    assert_almost_equal(result.getHasoferReliabilityIndex(), 2.0);
    result.drawImportanceFactors();
    result.drawImportanceFactors(AnalyticalResult::CLASSICAL);
    result.drawHasoferReliabilityIndexSensitivity();
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }


  return ExitCode::Success;
}
