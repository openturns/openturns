//                                               -*- C++ -*-
/**
 *  @brief The test file of class NLopt for standard methods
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
#include "openturns/PushForwardDistribution.hxx"

#include <memory>

using namespace OT;
using namespace OT::Test;


namespace
{
// One-dimensional evaluation that reports a finite value once and then raises
// an interruption, as a user-requested stop would do during an evaluation.
class InterruptionEvaluation : public EvaluationImplementation
{
public:
  InterruptionEvaluation()
    : EvaluationImplementation()
    , callsNumber_(std::make_shared<UnsignedInteger>(0))
  {
    // Nothing to do
  }

  InterruptionEvaluation * clone() const override
  {
    return new InterruptionEvaluation(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Point operator()(const Point & inP) const override
  {
    ++(*callsNumber_);
    if (*callsNumber_ > 1)
      throw InterruptionException(HERE) << "Simulated interruption";
    return Point(1, inP[0]);
  }

private:
  std::shared_ptr<UnsignedInteger> callsNumber_;
};
}


int main(int, char *[])
{
  TESTPREAMBLE;
  OStream fullprint(std::cout);

  try
  {
    Description inVars;
    inVars.add("x");
    inVars.add("y");
    Description formula(1, "3*(1-x)^2*exp(-x^2-(y+1)^2)-10*(x/5-x^3-y^5)*exp(-x^2-y^2)-exp(-(x+1)^2-y^2)/3");
    SymbolicFunction model(inVars, formula);

    UnsignedInteger dim = model.getInputDimension();
    Point startingPoint(dim);

    Interval bounds(Point(dim, -3.0), Point(dim, 3.0));

    // problem
    OptimizationProblem problem(model);
    problem.setBounds(bounds);

    // solver
    TNC solver(problem);
    solver.setStartingPoint(startingPoint);

    // run locally
    solver.run();
    OptimizationResult result(solver.getResult());
    const Point localOptimalPoint = {0.296446, 0.320196};
    Scalar localOptimalValue = -0.0649359;
    assert_almost_equal(result.getOptimalPoint(), localOptimalPoint, 1e-5, 0.0);
    assert_almost_equal(result.getOptimalValue()[0], localOptimalValue, 1e-5, 0.0);


    // multistart
    Normal distribution(dim);
    const UnsignedInteger size = 20;
    LHSExperiment experiment(distribution, size);
    Sample startingSample(experiment.generate());
    MultiStart algo(solver, startingSample);
    algo.setMaximumCallsNumber(100);
    algo.run();
    result = algo.getResult();
    const Point trueOptimalPoint = {0.228279, -1.62553};
    Scalar trueOptimalValue = -6.55113;
    assert_almost_equal(result.getOptimalPoint(), trueOptimalPoint, 1e-5, 0.0);
    assert_almost_equal(result.getOptimalValue()[0], trueOptimalValue, 1e-5, 0.0);
    assert_almost_equal(1.0 * algo.getResultCollection().getSize(), 4.0);
    // Deactivate intermediate results history
    algo = MultiStart(solver, startingSample);
    algo.setKeepResults(false);
    algo.run();
    assert_almost_equal(1.0 * algo.getResultCollection().getSize(), 0.0);

    // An interruption raised by the objective must propagate through Cobyla
    // and MultiStart instead of being turned into a failed local search.
    for (UnsignedInteger withMultiStart = 0; withMultiStart < 2; ++ withMultiStart)
    {
      const Function interruptingFunction = Function(InterruptionEvaluation());
      const OptimizationProblem interruptingProblem(interruptingFunction);
      OptimizationAlgorithm interruptingSolver(OptimizationAlgorithm::GetByName("Cobyla"));
      interruptingSolver.setProblem(interruptingProblem);
      interruptingSolver.setStartingPoint(Point(1, 0.0));
      Bool caught = false;
      try
      {
        if (withMultiStart)
        {
          Sample startingPoints(2, 1);
          startingPoints[0][0] = 0.0;
          startingPoints[1][0] = 1.0;
          MultiStart multiStart(interruptingSolver, startingPoints);
          multiStart.setMaximumCallsNumber(10);
          multiStart.run();
        }
        else
        {
          interruptingSolver.setMaximumCallsNumber(10);
          interruptingSolver.run();
        }
      }
      catch (const InterruptionException &)
      {
        caught = true;
      }
      if (!caught)
        throw TestFailed("Interruption was not propagated by the optimization algorithm");
    }

    // An interruption raised by the objective must propagate through TNC
    // and MultiStart as well.
    for (UnsignedInteger withMultiStart = 0; withMultiStart < 2; ++ withMultiStart)
    {
      const Function interruptingFunction = Function(InterruptionEvaluation());
      const OptimizationProblem interruptingProblem(interruptingFunction);
      OptimizationAlgorithm interruptingSolver(OptimizationAlgorithm::GetByName("TNC"));
      interruptingSolver.setProblem(interruptingProblem);
      interruptingSolver.setStartingPoint(Point(1, 0.0));
      Bool tncCaught = false;
      try
      {
        if (withMultiStart)
        {
          Sample startingPoints(2, 1);
          startingPoints[0][0] = 0.0;
          startingPoints[1][0] = 1.0;
          MultiStart multiStart(interruptingSolver, startingPoints);
          multiStart.setMaximumCallsNumber(10);
          multiStart.run();
        }
        else
        {
          interruptingSolver.setMaximumCallsNumber(10);
          interruptingSolver.run();
        }
      }
      catch (const InterruptionException &)
      {
        tncCaught = true;
      }
      if (!tncCaught)
        throw TestFailed("Interruption was not propagated by TNC");
    }

    // The push-forward range optimization must also let the interruption
    // reach its caller instead of installing a range, both with the default
    // Cobyla solver and when TNC is selected.
    for (UnsignedInteger withTNC = 0; withTNC < 2; ++ withTNC)
    {
      const String configuredSolver = ResourceMap::GetAsString("PushForwardDistribution-OptimizationAlgorithm");
      if (withTNC)
        ResourceMap::SetAsString("PushForwardDistribution-OptimizationAlgorithm", "TNC");
      Bool caught = false;
      try
      {
        const Function pushingFunction = Function(InterruptionEvaluation());
        PushForwardDistribution interruptingDistribution(pushingFunction, Uniform(0.0, 1.0));
      }
      catch (const InterruptionException &)
      {
        caught = true;
      }
      ResourceMap::SetAsString("PushForwardDistribution-OptimizationAlgorithm", configuredSolver);
      if (!caught)
        throw TestFailed(withTNC ? "Interruption was not propagated by PushForwardDistribution with TNC" : "Interruption was not propagated by PushForwardDistribution");
    }
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
