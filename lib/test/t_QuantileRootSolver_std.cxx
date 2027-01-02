//                                               -*- C++ -*-
/**
 *  @brief The test file of class QuantileRootSolver for standard methods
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
#include "openturns/QuantileRootSolver.hxx"

using namespace OT;
using namespace OT::Test;

namespace
{

void checkCond(const Bool condition, const String & message)
{
  if (!condition)
    throw TestFailed(OSS() << message);
}

} // anonymous namespace

int main(int, char *[])
{
  TESTPREAMBLE;

  try
  {
    // Overflow-safe midpoint: 0.5 * (9e307 + 1e308) overflows.
    {
      const Scalar lowerBound = 9.0e307;
      const Scalar upperBound = 1.0e308;
      const QuantileRootSolver solver(1.0e-12, 200);
      const QuantileRootSolver::FunctionType objective =
          [](const Scalar threshold) { return 9.5e307 - threshold; };
      const Scalar lowerValue = objective(lowerBound);
      const Scalar upperValue = objective(upperBound);
      Scalar residual = 0.0;
      Interval bracket;
      UnsignedInteger iterationCount = 0;
      Bool converged = false;
      const Scalar estimate = solver.solveBisection(objective, lowerBound, upperBound,
                                                    lowerValue, upperValue, residual,
                                                    bracket, iterationCount, converged);
      checkCond(std::isfinite(estimate), "The overflow-safe midpoint must stay finite");
      checkCond(converged, "The large finite bracket must converge");
      checkCond(std::isfinite(residual), "The final residual must be finite");
      checkCond(std::abs(estimate - 9.5e307) <= 1.0e-11 * 9.5e307, "The estimate must be near 9.5e307");
    }

    // The cached residual must match the returned estimate, not the previous
    // evaluated midpoint when rounding rounds the next midpoint to an endpoint.
    {
      const Scalar lowerBound = 1.0;
      const Scalar padding = std::nextafter(1.0, 2.0) - 1.0;
      const Scalar upperBound = std::nextafter(std::nextafter(1.0, 2.0), 2.0);
      const Scalar firstMidpoint = 1.0 + padding;
      Scalar lastThreshold = lowerBound;
      UnsignedInteger callCount = 0;
      const QuantileRootSolver::FunctionType objective =
          [&lastThreshold, &callCount, firstMidpoint](const Scalar threshold) -> Scalar
      {
        lastThreshold = threshold;
        ++callCount;
        return (threshold <= firstMidpoint) ? 1.0 : -1.0;
      };
      const QuantileRootSolver solver(1.0e-20, 10);
      Scalar residual = 0.0;
      Interval bracket;
      UnsignedInteger iterationCount = 0;
      Bool converged = false;
      const Scalar estimate = solver.solveBisection(objective, lowerBound, upperBound,
                                                    1.0, -1.0, residual, bracket,
                                                    iterationCount, converged);
      checkCond(converged, "The floating-point-limited bracket must converge");
      checkCond(estimate == upperBound, "The estimate must round to the upper endpoint");
      checkCond(lastThreshold == estimate, "The last callback must use the returned estimate");
      checkCond(residual == -1.0, "The residual must be evaluated at the returned estimate");
      checkCond(callCount == 2, "Expected one bisection evaluation and one final residual evaluation");
    }

    // A non-finite residual at the returned estimate must be rejected even
    // when the bracket already meets the tolerance.
    {
      const QuantileRootSolver solver(1.0, 10);
      const QuantileRootSolver::FunctionType objective =
          [](const Scalar threshold) -> Scalar
      {
        return (threshold == 0.5) ? std::numeric_limits<Scalar>::quiet_NaN() : -threshold;
      };
      Scalar residual = 0.0;
      Interval bracket;
      UnsignedInteger iterationCount = 0;
      Bool converged = false;
      Bool raised = false;
      try
      {
        solver.solveBisection(objective, 0.0, 1.0, 1.0, -1.0, residual, bracket,
                              iterationCount, converged);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A non-finite residual at the returned estimate must raise");
      checkCond(iterationCount == 0, "The residual check must not add a bisection iteration");
    }

    // A finite residual at the returned estimate returns without an extra
    // bisection iteration.
    {
      const QuantileRootSolver solver(1.0, 10);
      const QuantileRootSolver::FunctionType objective =
          [](const Scalar threshold) { return threshold - 0.5; };
      Scalar residual = 0.0;
      Interval bracket;
      UnsignedInteger iterationCount = 0;
      Bool converged = false;
      const Scalar estimate = solver.solveBisection(objective, 0.0, 1.0, 1.0, -1.0,
                                                    residual, bracket, iterationCount,
                                                    converged);
      checkCond(converged, "The wide-tolerance bracket must converge");
      checkCond(iterationCount == 0, "The wide-tolerance bracket needs no iteration");
      checkCond(estimate == 0.5, "The estimate must be the bracket midpoint");
      checkCond(residual == 0.0, "The residual must be evaluated at the returned estimate");
    }

    // Bracket expansion stays inside the finite scalar range and rejects an
    // endpoint whose finite value still has the wrong sign without probing
    // infinity.
    {
      const QuantileRootSolver solver(1.0e-12, 200);
      const Scalar maxFinite = std::numeric_limits<Scalar>::max();

      Bool sawNonFinite = false;
      const QuantileRootSolver::FunctionType upperObjective =
          [&sawNonFinite](const Scalar threshold) -> Scalar
      {
        if (!std::isfinite(threshold))
          sawNonFinite = true;
        return 1.7e308 - threshold;
      };
      Scalar lowerBound = 0.0;
      Scalar upperBound = 0.0;
      Scalar lowerValue = 0.0;
      Scalar upperValue = 0.0;
      solver.bracket(upperObjective, 1.6e308, lowerBound, upperBound,
                     lowerValue, upperValue, 2.0e307);
      checkCond(!sawNonFinite, "Upper expansion must stay finite");
      checkCond(lowerBound == 1.6e308, "The upper bracket must keep the start value");
      checkCond(upperBound == maxFinite, "The upper bracket must reach the largest finite scalar");
      checkCond(lowerValue > 0.0 && upperValue <= 0.0, "The upper bracket must enclose the root");

      sawNonFinite = false;
      const QuantileRootSolver::FunctionType lowerObjective =
          [&sawNonFinite](const Scalar threshold) -> Scalar
      {
        if (!std::isfinite(threshold))
          sawNonFinite = true;
        return -1.7e308 - threshold;
      };
      solver.bracket(lowerObjective, -1.6e308, lowerBound, upperBound,
                     lowerValue, upperValue, 2.0e307);
      checkCond(!sawNonFinite, "Lower expansion must stay finite");
      checkCond(upperBound == -1.6e308, "The lower bracket must keep the start value");
      checkCond(lowerBound == -maxFinite, "The lower bracket must reach the smallest finite scalar");
      checkCond(lowerValue > 0.0 && upperValue <= 0.0, "The lower bracket must enclose the root");

      Bool raised = false;
      sawNonFinite = false;
      const QuantileRootSolver::FunctionType constantPositive =
          [&sawNonFinite](const Scalar threshold) -> Scalar
      {
        if (!std::isfinite(threshold))
          sawNonFinite = true;
        return 1.0;
      };
      try
      {
        solver.bracket(constantPositive, 1.0, lowerBound, upperBound,
                       lowerValue, upperValue, 1.0e308);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A positive finite endpoint must fail the upper bracket");
      checkCond(!sawNonFinite, "A failed upper bracket must not call infinity");

      raised = false;
      sawNonFinite = false;
      const QuantileRootSolver::FunctionType constantNegative =
          [&sawNonFinite](const Scalar threshold) -> Scalar
      {
        if (!std::isfinite(threshold))
          sawNonFinite = true;
        return -1.0;
      };
      try
      {
        solver.bracket(constantNegative, 1.0, lowerBound, upperBound,
                       lowerValue, upperValue, 1.0e308);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A negative finite endpoint must fail the lower bracket");
      checkCond(!sawNonFinite, "A failed lower bracket must not call infinity");
    }

    // Relative width must be normalized by the bracket scale to avoid
    // overflowing both sides of the comparison.
    {
      checkCond(!QuantileRootSolver::isBracketResolved(-1.5e308, 1.5e308, 1.5),
                "A relative width of two must not meet tolerance 1.5");
      checkCond(QuantileRootSolver::isBracketResolved(-1.5e308, 1.5e308, 2.0),
                "A relative width of two must meet tolerance 2");
      const QuantileRootSolver solver(1.5, 10);
      const QuantileRootSolver::FunctionType objective =
          [](const Scalar threshold) { return -threshold; };
      Scalar residual = 0.0;
      Interval bracket;
      UnsignedInteger iterationCount = 0;
      Bool converged = false;
      const Scalar estimate = solver.solveBisection(objective, -1.5e308, 1.5e308,
                                                    1.5e308, -1.5e308, residual,
                                                    bracket, iterationCount, converged);
      checkCond(converged, "The normalized-width bracket must converge");
      checkCond(iterationCount == 1, "The normalized-width bracket needs one iteration");
      checkCond(std::isfinite(estimate), "The normalized-width estimate must be finite");
      checkCond(std::isfinite(residual), "The normalized-width residual must be finite");
    }

    // A small-output bracket must still bisect relative to its own width.
    {
      const QuantileRootSolver solver(1.0e-4, 100);
      const QuantileRootSolver::FunctionType objective =
          [](const Scalar threshold) { return 1.25e-6 - threshold; };
      Scalar residual = 0.0;
      Interval bracket;
      UnsignedInteger iterationCount = 0;
      Bool converged = false;
      const Scalar estimate = solver.solveBisection(objective, 1.0e-6, 2.0e-6,
                                                    2.5e-7, -7.5e-7, residual,
                                                    bracket, iterationCount, converged);
      checkCond(converged, "The small-output bracket must converge");
      checkCond(iterationCount >= 1, "The small-output bracket must bisect");
      checkCond(std::abs(estimate - 1.25e-6) <= 1.0e-4 * 1.25e-6,
                "The small-output estimate must meet the relative tolerance");
      checkCond(std::isfinite(residual), "The small-output residual must be finite");
    }

    // The final floating-point resolution check must apply after the last
    // allowed update, so budgets of one and two bisections agree.
    {
      const Scalar lowerBound = 1.0;
      const Scalar firstMidpoint = std::nextafter(lowerBound, 2.0);
      const Scalar upperBound = std::nextafter(firstMidpoint, 2.0);
      const QuantileRootSolver::FunctionType objective =
          [firstMidpoint](const Scalar threshold) -> Scalar
      {
        return (threshold <= firstMidpoint) ? 1.0 : -1.0;
      };
      Scalar previousEstimate = 0.0;
      for (UnsignedInteger maximumIteration = 1; maximumIteration <= 2; ++maximumIteration)
      {
        const QuantileRootSolver solver(1.0e-20, maximumIteration);
        Scalar residual = 0.0;
        Interval bracket;
        UnsignedInteger iterationCount = 0;
        Bool converged = false;
        const Scalar estimate = solver.solveBisection(objective, lowerBound, upperBound,
                                                      1.0, -1.0, residual, bracket,
                                                      iterationCount, converged);
        checkCond(converged, "The resolution-limited bracket must converge for either budget");
        checkCond(iterationCount == 1, "The resolution-limited bracket must use one bisection");
        checkCond(std::isfinite(residual), "The resolution-limited residual must be finite");
        if (maximumIteration == 1)
          previousEstimate = estimate;
        else
          checkCond(estimate == previousEstimate, "Both budgets must return the same estimate");
      }
    }

    // Default constructor, accessors and string conversion
    {
      QuantileRootSolver solver;
      checkCond(solver.getTolerance() == 1.0e-4, "The default tolerance must be 1e-4");
      checkCond(solver.getMaximumIteration() == 100, "The default maximum iteration must be 100");
      checkCond(solver.__repr__().find("QuantileRootSolver") != String::npos,
                "The representation must name the class");
      solver.setTolerance(1.0e-6);
      checkCond(solver.getTolerance() == 1.0e-6, "The tolerance must be stored");
      solver.setMaximumIteration(7);
      checkCond(solver.getMaximumIteration() == 7, "The maximum iteration must be stored");

      const Scalar invalidTolerances[] = {0.0, -1.0, std::numeric_limits<Scalar>::infinity(),
                                          std::numeric_limits<Scalar>::quiet_NaN()};
      for (UnsignedInteger i = 0; i < 4; ++i)
      {
        Bool raised = false;
        try
        {
          solver.setTolerance(invalidTolerances[i]);
        }
        catch (const InvalidArgumentException &)
        {
          raised = true;
        }
        checkCond(raised, "An invalid tolerance must be rejected");
      }
      Bool raised = false;
      try
      {
        solver.setMaximumIteration(0);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "A zero maximum iteration must be rejected");
    }

    // Geometric bracket expansion on both sides
    {
      const QuantileRootSolver solver(1.0e-12, 200);
      const QuantileRootSolver::FunctionType upperObjective =
          [](const Scalar threshold) { return 100.0 - threshold; };
      Scalar lowerBound = 0.0;
      Scalar upperBound = 0.0;
      Scalar lowerValue = 0.0;
      Scalar upperValue = 0.0;
      solver.bracket(upperObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      checkCond(lowerBound == 0.0 && lowerValue == 100.0, "The upper bracket must keep the start value");
      checkCond(upperBound == 127.0 && upperValue <= 0.0, "The upper bracket must expand geometrically");

      const QuantileRootSolver::FunctionType lowerObjective =
          [](const Scalar threshold) { return -100.0 - threshold; };
      solver.bracket(lowerObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      checkCond(upperBound == 0.0 && upperValue == -100.0, "The lower bracket must keep the start value");
      checkCond(lowerBound == -127.0 && lowerValue > 0.0, "The lower bracket must expand geometrically");

      // Non-finite or non-positive initial steps fall back to one
      solver.bracket(upperObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue,
                     std::numeric_limits<Scalar>::quiet_NaN());
      checkCond(upperBound == 127.0, "A NaN initial step must fall back to one");
      solver.bracket(upperObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue, -2.0);
      checkCond(upperBound == 127.0, "A negative initial step must fall back to one");
    }

    // Bracket rejection paths and finite-range clipping
    {
      const QuantileRootSolver solver(1.0e-12, 200);
      const Scalar maxFinite = std::numeric_limits<Scalar>::max();
      Scalar lowerBound = 0.0;
      Scalar upperBound = 0.0;
      Scalar lowerValue = 0.0;
      Scalar upperValue = 0.0;

      Bool raised = false;
      const QuantileRootSolver::FunctionType unsetObjective;
      try
      {
        solver.bracket(unsetObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "An unset bracket objective must be rejected");

      const QuantileRootSolver::FunctionType decreasingObjective =
          [](const Scalar threshold) { return -threshold; };
      raised = false;
      try
      {
        solver.bracket(decreasingObjective, std::numeric_limits<Scalar>::infinity(),
                       lowerBound, upperBound, lowerValue, upperValue, 1.0);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A non-finite start value must be rejected");

      const QuantileRootSolver::FunctionType nanObjective =
          [](const Scalar) { return std::numeric_limits<Scalar>::quiet_NaN(); };
      raised = false;
      try
      {
        solver.bracket(nanObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A non-finite start value of the objective must be rejected");

      // Expanding above the largest finite scalar
      const QuantileRootSolver::FunctionType positiveAtMax =
          [maxFinite](const Scalar threshold) { return maxFinite - 0.5 * threshold; };
      raised = false;
      try
      {
        solver.bracket(positiveAtMax, maxFinite, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A start at the largest scalar with a positive value must be rejected");

      // Expanding below the smallest finite scalar
      const QuantileRootSolver::FunctionType negativeAtMin =
          [maxFinite](const Scalar threshold) { return -maxFinite - 0.5 * threshold; };
      raised = false;
      try
      {
        solver.bracket(negativeAtMin, -maxFinite, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A start at the smallest scalar with a negative value must be rejected");

      // A rounded-away step is doubled within the expansion budget
      const Scalar roundedUpperRoot = 1.0e16 + 4.0;
      UnsignedInteger upperStartEvaluations = 0;
      const QuantileRootSolver::FunctionType roundedUpperObjective =
          [&upperStartEvaluations, roundedUpperRoot](const Scalar threshold)
          {
            if (threshold == 1.0e16)
              ++upperStartEvaluations;
            return roundedUpperRoot - threshold;
          };
      solver.bracket(roundedUpperObjective, 1.0e16, lowerBound, upperBound,
                     lowerValue, upperValue, 1.0);
      checkCond(lowerBound == 1.0e16 && lowerValue > 0.0,
                "The rounded-away upper bracket must keep the start value");
      checkCond((lowerBound <= roundedUpperRoot) && (roundedUpperRoot <= upperBound)
                    && (upperValue <= 0.0),
                "A rounded-away upper step must be doubled until it brackets the root");
      checkCond(upperStartEvaluations == 1,
                "The unchanged upper endpoint must not be evaluated twice");

      const Scalar roundedLowerRoot = -1.0e16 - 4.0;
      UnsignedInteger lowerStartEvaluations = 0;
      const QuantileRootSolver::FunctionType roundedLowerObjective =
          [&lowerStartEvaluations, roundedLowerRoot](const Scalar threshold)
          {
            if (threshold == -1.0e16)
              ++lowerStartEvaluations;
            return roundedLowerRoot - threshold;
          };
      solver.bracket(roundedLowerObjective, -1.0e16, lowerBound, upperBound,
                     lowerValue, upperValue, 1.0);
      checkCond(upperBound == -1.0e16 && upperValue <= 0.0,
                "The rounded-away lower bracket must keep the start value");
      checkCond((lowerBound <= roundedLowerRoot) && (roundedLowerRoot <= upperBound)
                    && (lowerValue > 0.0),
                "A rounded-away lower step must be doubled until it brackets the root");
      checkCond(lowerStartEvaluations == 1,
                "The unchanged lower endpoint must not be evaluated twice");

      // Root far beyond the expansion budget
      const QuantileRootSolver::FunctionType hugeObjective =
          [maxFinite](const Scalar threshold) { return maxFinite - threshold; };
      raised = false;
      try
      {
        solver.bracket(hugeObjective, 1.0e16, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "An unrepresentable upper expansion must be rejected");

      const QuantileRootSolver::FunctionType hugeNegativeObjective =
          [](const Scalar threshold) { return -1.0e300 - threshold; };
      raised = false;
      try
      {
        solver.bracket(hugeNegativeObjective, -1.0e16, lowerBound, upperBound, lowerValue, upperValue, 1.0);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "An unrepresentable lower expansion must be rejected");

      // Finite clipping when the first expansion reaches the scalar range
      const QuantileRootSolver::FunctionType clippedUpperObjective =
          [](const Scalar threshold) { return 1.7e308 - threshold; };
      solver.bracket(clippedUpperObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue, 1.0e308);
      checkCond(upperBound == maxFinite && upperValue <= 0.0,
                "An upper expansion beyond the scalar range must clip to the largest finite scalar");

      const QuantileRootSolver::FunctionType clippedLowerObjective =
          [](const Scalar threshold) { return -1.7e308 - threshold; };
      solver.bracket(clippedLowerObjective, 0.0, lowerBound, upperBound, lowerValue, upperValue, 1.0e308);
      checkCond(lowerBound == -maxFinite && lowerValue > 0.0,
                "A lower expansion beyond the scalar range must clip to the smallest finite scalar");

      // Clipping the starting step itself on both sides
      const QuantileRootSolver::FunctionType saturatedUpperObjective =
          [](const Scalar threshold) { return 1.5e308 - 0.5 * threshold; };
      raised = false;
      try
      {
        solver.bracket(saturatedUpperObjective, 1.0e308, lowerBound, upperBound, lowerValue, upperValue, 1.0e308);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A saturated upper expansion with a positive value must be rejected");

      const QuantileRootSolver::FunctionType saturatedLowerObjective =
          [](const Scalar threshold) { return -1.0e308 - threshold; };
      solver.bracket(saturatedLowerObjective, -1.0e308, lowerBound, upperBound, lowerValue, upperValue, 1.0e308);
      checkCond(lowerBound == -maxFinite && lowerValue > 0.0,
                "A saturated lower step must clip to the smallest finite scalar");
    }

    // Bisection rejection paths and unresolved budget
    {
      const QuantileRootSolver solver(1.0e-20, 1);
      Scalar residual = 0.0;
      Interval bracket;
      UnsignedInteger iterationCount = 0;
      Bool converged = false;
      const QuantileRootSolver::FunctionType objective =
          [](const Scalar threshold) { return -threshold; };

      Bool raised = false;
      const QuantileRootSolver::FunctionType unsetObjective;
      try
      {
        solver.solveBisection(unsetObjective, 0.0, 1.0, 1.0, -1.0, residual, bracket,
                              iterationCount, converged);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "An unset bisection objective must be rejected");

      raised = false;
      try
      {
        solver.solveBisection(objective, 1.0, 0.0, 1.0, -1.0, residual, bracket,
                              iterationCount, converged);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "An unordered bracket must be rejected");

      raised = false;
      try
      {
        solver.solveBisection(objective, 0.0, 1.0, -1.0, -1.0, residual, bracket,
                              iterationCount, converged);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A non-positive lower value must be rejected");

      raised = false;
      try
      {
        solver.solveBisection(objective, 0.0, 1.0, 1.0, 1.0, residual, bracket,
                              iterationCount, converged);
      }
      catch (const NotDefinedException &)
      {
        raised = true;
      }
      checkCond(raised, "A positive upper value must be rejected");

      // A single precision-limited bracket is already resolved
      checkCond(QuantileRootSolver::isBracketResolved(1.0, std::nextafter(1.0, 2.0), 1.0e-30),
                "Adjacent scalars must be resolved");

      // Exhausting the iteration budget before reaching the tolerance leaves
      // the result unconverged while still returning a finite residual.
      const Scalar estimate = solver.solveBisection(objective, -1.0, 1.0, 1.0, -1.0,
                                                    residual, bracket, iterationCount, converged);
      checkCond(!converged, "A tiny budget must exhaust before convergence");
      checkCond(iterationCount == 1, "The tiny budget must consume one iteration");
      checkCond(std::isfinite(estimate), "The exhausted-budget estimate must be finite");
      checkCond(std::isfinite(residual), "The exhausted-budget residual must be finite");
    }
  }
  catch (const TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
