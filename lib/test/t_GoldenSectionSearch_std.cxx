//                                               -*- C++ -*-
/**
 *  @brief The test file of class GoldenSectionSearch for standard methods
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

using namespace OT;
using namespace OT::Test;

int main(int, char *[])
{
  TESTPREAMBLE;
  OStream fullprint(std::cout);
  try
  {
    Log::Show(Log::NONE);

    // The minimum of exp(x) + exp(-2x) is located at log(2) / 3
    const SymbolicFunction objective(Description(1, "x"), Description(1, "exp(x) + exp(-2.0 * x)"));
    const Scalar expectedAbscissa = std::log(2.0) / 3.0;
    OptimizationProblem problem(objective);
    problem.setBounds(Interval(Point(1, -5.0), Point(1, 5.0)));
    GoldenSectionSearch search(problem);
    fullprint << "search=" << search << std::endl;
    search.setMaximumAbsoluteError(1.0e-13);
    search.setMaximumRelativeError(0.0);
    search.run();
    const OptimizationResult result(search.getResult());
    const Scalar abscissa = result.getOptimalPoint()[0];
    fullprint << "x*=" << abscissa << " expected=" << expectedAbscissa << " f(x*)=" << result.getOptimalValue()[0] << std::endl;
    assert_almost_equal(abscissa, expectedAbscissa, 0.0, 5.0e-7, "wrong optimal abscissa");
    assert_almost_equal(result.getOptimalValue()[0], objective(Point(1, expectedAbscissa))[0], 1.0e-15, 0.0, "wrong optimal value");
    // The requested width is reached: the search is not stopped by the
    // resolution of the objective values, which is far below it here
    if (!(result.getAbsoluteError() <= 1.0e-13)) throw TestFailed("The requested width was not reached");
    if (result.getStatus() != OptimizationResult::SUCCESS) throw TestFailed("The search did not succeed");
    // One evaluation per iteration, plus the two initial ones and the final
    // evaluation at the optimal point
    if (result.getCallsNumber() != result.getIterationNumber() + 3) throw TestFailed("Wrong calls number");
    fullprint << "iterations=" << result.getIterationNumber() << " calls=" << result.getCallsNumber() << " status=" << result.getStatusMessage() << std::endl;

    // The same function maximized on the same interval: its maximum is at the
    // lower bound, which the search approaches without ever evaluating it
    problem.setMinimization(false);
    GoldenSectionSearch maximizer(problem);
    maximizer.setMaximumAbsoluteError(1.0e-10);
    maximizer.setMaximumRelativeError(0.0);
    maximizer.run();
    const Scalar abscissaMax = maximizer.getResult().getOptimalPoint()[0];
    fullprint << "argmax=" << abscissaMax << std::endl;
    assert_almost_equal(abscissaMax, -5.0, 0.0, 1.0e-8, "wrong optimal abscissa on a monotone function");

    // The relative error is measured with respect to the width of the initial
    // interval, not with respect to the abscissa of the extremum
    assert_almost_equal(result.getRelativeError(), result.getAbsoluteError() / 10.0, 0.0, 1.0e-12, "wrong relative error");

    // A problem whose bounds are exhausted before convergence reports it
    // through the status of the result instead of raising an exception
    GoldenSectionSearch shortSearch(problem);
    shortSearch.setMaximumCallsNumber(3);
    shortSearch.setCheckStatus(false);
    shortSearch.run();
    fullprint << "status after 3 calls=" << shortSearch.getResult().getStatusMessage() << std::endl;
    if (shortSearch.getResult().getStatus() != OptimizationResult::MAXIMUMCALLS) throw TestFailed("The maximum calls number was not reported");
    // The budget is a bound: the refinement at the midpoint of the final
    // interval is not started once it is spent
    if (shortSearch.getResult().getCallsNumber() != 3) throw TestFailed("Wrong calls number on a budget stop");

    // Invalid problems are rejected by the constructor
    UnsignedInteger exceptionNumber = 0;
    try
    {
      const OptimizationProblem unbounded(objective);
      GoldenSectionSearch wrongSearch(unbounded);
    }
    catch (const InvalidArgumentException &)
    {
      ++exceptionNumber;
    }
    try
    {
      const SymbolicFunction twoVariables(Description(2, "x"), Description(1, "x0 + x1"));
      OptimizationProblem wrongProblem(twoVariables);
      wrongProblem.setBounds(Interval(Point(2, -1.0), Point(2, 1.0)));
      GoldenSectionSearch wrongSearch(wrongProblem);
    }
    catch (const InvalidArgumentException &)
    {
      ++exceptionNumber;
    }
    try
    {
      const SymbolicFunction twoOutputs(Description{"x"}, Description{"x", "x"});
      OptimizationProblem wrongProblem(twoOutputs);
      wrongProblem.setBounds(Interval(Point(1, -1.0), Point(1, 1.0)));
      GoldenSectionSearch wrongSearch(wrongProblem);
    }
    catch (const InvalidArgumentException &)
    {
      ++exceptionNumber;
    }
    try
    {
      OptimizationProblem wrongProblem(objective);
      wrongProblem.setBounds(Interval(Point(1, 1.0), Point(1, -1.0)));
      GoldenSectionSearch wrongSearch(wrongProblem);
    }
    catch (const InvalidArgumentException &)
    {
      ++exceptionNumber;
    }
    fullprint << "exceptions=" << exceptionNumber << std::endl;
    if (exceptionNumber != 4) throw TestFailed("Invalid problems were not all rejected");

    // The copy constructor and the virtual constructor agree
    const GoldenSectionSearch copy(search);
    if (copy.getMaximumAbsoluteError() != search.getMaximumAbsoluteError()) throw TestFailed("Wrong copy");
    const OptimizationAlgorithmImplementation * p_clone = search.clone();
    if (p_clone->getMaximumAbsoluteError() != search.getMaximumAbsoluteError()) throw TestFailed("Wrong clone");
    delete p_clone;
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }
  catch (Exception & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
