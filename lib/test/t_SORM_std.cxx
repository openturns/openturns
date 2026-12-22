//                                               -*- C++ -*-
/**
 *  @brief The test file of SORM class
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

    /* We create a NearestPoint algorithm */
    AbdoRackwitz myAbdoRackwitz;
    myAbdoRackwitz.setStartingPoint(mean);
    myAbdoRackwitz.setMaximumIterationNumber(100);
    myAbdoRackwitz.setMaximumAbsoluteError(1.0e-10);
    myAbdoRackwitz.setMaximumRelativeError(1.0e-10);
    myAbdoRackwitz.setMaximumResidualError(1.0e-10);
    myAbdoRackwitz.setMaximumConstraintError(1.0e-10);

    /* We create a SORM algorithm */
    /* The first parameter is an OptimizationAlgorithm */
    /* The second parameter is an event */
    /* The third parameter is a starting point for the design point research */
    SORM myAlgo(myAbdoRackwitz, myEvent);

    /* Perform the simulation */
    myAlgo.run();

    /* Stream out the result */
    const SORMResult result(myAlgo.getResult());
    assert_almost_equal(result.getEventProbabilityBreitung(), 0.14895531142213544);
    assert_almost_equal(result.getGeneralisedReliabilityIndexBreitung(), 1.0409244291970117);
    assert_almost_equal(result.getEventProbabilityHohenbichler(), 0.14579898772875557);
    assert_almost_equal(result.getGeneralisedReliabilityIndexHohenbichler(), 1.0546225736972652);
    assert_almost_equal(result.getEventProbabilityTvedt(), 0.14510390387603847);
    assert_almost_equal(result.getGeneralisedReliabilityIndexTvedt(), 1.057665854057788);
    Point curvatures(result.getSortedCurvatures());
    curvatures[2] = 0.0;
    Point expectedCurvatures(4);
    expectedCurvatures[0] = -0.041640984036849585;
    expectedCurvatures[1] = -0.0004078162494416054;
    expectedCurvatures[2] = 0.0;
    expectedCurvatures[3] = 0.15029004686316386;
    assert_almost_equal(curvatures, expectedCurvatures);
    Point expectedStandardPoint(4);
    expectedStandardPoint[0] = -0.03103544983879298;
    expectedStandardPoint[1] = 0.8419411808498958;
    expectedStandardPoint[2] = 0.4454045199187264;
    expectedStandardPoint[3] = -0.3322381640592859;
    assert_almost_equal(result.getStandardSpaceDesignPoint(), expectedStandardPoint);
    Point expectedPhysicalPoint(4);
    expectedPhysicalPoint[0] = 49.96896455016121;
    expectedPhysicalPoint[1] = 1.8419411808498958;
    expectedPhysicalPoint[2] = 10.445404519918727;
    expectedPhysicalPoint[3] = 4.6677618359407145;
    assert_almost_equal(result.getPhysicalSpaceDesignPoint(), expectedPhysicalPoint);
    if (result.getIsStandardPointOriginInFailureSpace()) throw TestFailed("Origin must not be in the failure space");
    Point expectedImportance(4);
    expectedImportance[0] = 0.0009456149309810432;
    expectedImportance[1] = 0.6959238751093254;
    expectedImportance[2] = 0.19476345567246547;
    expectedImportance[3] = 0.10836705428722809;
    assert_almost_equal(Point(result.getImportanceFactors()), expectedImportance);
    assert_almost_equal(Point(result.getImportanceFactors(AnalyticalResult::CLASSICAL)), expectedImportance);
    assert_almost_equal(result.getHasoferReliabilityIndex(), 1.009254940626564);

  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }


  return ExitCode::Success;
}
