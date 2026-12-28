//                                               -*- coding: utf-8 -*-
/**
 *  @brief The test file of class QuantileConditionalSampler for standard methods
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
#include "openturns/QuantileConditionalSampler.hxx"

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
    // Default constructor and accessors
    {
      QuantileConditionalSampler sampler;
      checkCond(sampler.getDimension() == 1, "Default dimension must be 1");
      checkCond(sampler.getProposalRange() == 2.0, "Default proposal range must be 2");
      checkCond(sampler.getBurnIn() == 1, "Default burn-in must be 1");
      checkCond(sampler.__repr__().find("QuantileConditionalSampler") != String::npos,
                "The representation must name the class");
      checkCond(sampler.getAcceptanceRate() == 0.0, "No transition must give a zero rate");
      checkCond(sampler.getTransitionCount() == 0, "No transition must be counted yet");
      checkCond(sampler.getAcceptedTransitionCount() == 0, "No accepted transition must be counted yet");
      checkCond(sampler.getEvaluationCount() == 0, "No evaluation must be counted yet");
    }

    // Scalar non-composite random vector: population, evaluation and diagnostics
    {
      const RandomVector output(Normal(1));
      QuantileConditionalSampler sampler(output, 3.0, 2);
      checkCond(sampler.getDimension() == 1, "An univariate output must have dimension 1");
      checkCond(sampler.getProposalRange() == 3.0, "The proposal range must be stored");
      checkCond(sampler.getBurnIn() == 2, "The burn-in must be stored");

      const Sample population = sampler.generatePopulation(6);
      checkCond(population.getSize() == 6, "The population must have the requested size");
      checkCond(population.getDimension() == 1, "The population must be standard-space scalar");
      checkCond(sampler.getEvaluationCount() == 0, "Generating a population evaluates nothing");

      const Sample evaluatedSample = sampler.evaluate(population);
      checkCond(evaluatedSample.getSize() == 6, "The evaluated sample keeps the population size");
      checkCond(sampler.getEvaluationCount() == 6, "Evaluating a sample counts every point");
      const Scalar evaluatedPoint = sampler.evaluate(Point(1));
      checkCond(std::isfinite(evaluatedPoint), "Evaluating a point must be finite");
      checkCond(sampler.getEvaluationCount() == 7, "Evaluating a point counts once");

      // An always satisfied constraint accepts every proposal.
      const Greater greaterImplementation;
      const ComparisonOperator alwaysSatisfied(greaterImplementation);
      const Scalar lowThreshold = -1.0e300;
      const Point acceptedStart(1, 0.5);
      RandomGenerator::SetSeed(12345);
      const Point accepted = sampler.sample(acceptedStart, alwaysSatisfied, lowThreshold);
      checkCond(accepted.getDimension() == 1, "The sampled point stays univariate");
      checkCond(sampler.getTransitionCount() == 2, "The burn-in must perform every transition");
      checkCond(sampler.getAcceptedTransitionCount() == 2, "Every always-true transition must be accepted");
      checkCond(sampler.getAcceptanceRate() == 1.0, "The acceptance rate must be one");

      // An unsatisfiable constraint rejects every proposal and returns the start.
      const Scalar highThreshold = 1.0e300;
      const Point rejected = sampler.sample(acceptedStart, alwaysSatisfied, highThreshold);
      checkCond(rejected == acceptedStart, "A rejected transition must return the starting point");
      checkCond(sampler.getTransitionCount() == 4, "The second burn-in adds its transitions");
      checkCond(sampler.getAcceptedTransitionCount() == 2, "The rejected transitions must not count");
      checkCond(sampler.getAcceptanceRate() == 0.5, "The acceptance rate must be one half");

      sampler.resetDiagnostics();
      checkCond(sampler.getAcceptanceRate() == 0.0, "Reset must clear the acceptance rate");
      checkCond(sampler.getTransitionCount() == 0, "Reset must clear the transition count");
      checkCond(sampler.getAcceptedTransitionCount() == 0, "Reset must clear the accepted count");
      checkCond(sampler.getEvaluationCount() == 0, "Reset must clear the evaluation count");
    }

    // Composite scalar output of dimension two
    {
      const Function function(SymbolicFunction(Description({"x0", "x1"}), Description(1, "x0 + x1")));
      const RandomVector antecedent(Normal(2));
      const CompositeRandomVector output(function, antecedent);
      QuantileConditionalSampler sampler(output, 1.5, 1);
      checkCond(sampler.getDimension() == 2, "The composite output dimension must be its antecedent dimension");
      const Sample population = sampler.generatePopulation(4);
      checkCond(population.getSize() == 4, "The two-dimensional population must have the requested size");
      checkCond(population.getDimension() == 2, "The population must stay two-dimensional");
      const Sample evaluated = sampler.evaluate(population);
      checkCond(evaluated.getDimension() == 1, "The evaluated composite output is scalar");
      const Point start(2, 0.25);
      const Greater greaterImplementation;
      RandomGenerator::SetSeed(54321);
      const Point sampled = sampler.sample(start, ComparisonOperator(greaterImplementation), -1.0e300);
      checkCond(sampled.getDimension() == 2, "The sampled point stays two-dimensional");
      checkCond(sampler.getTransitionCount() > 0, "The composite sampler must perform transitions");
      checkCond(sampler.getEvaluationCount() > 0, "The composite sampler must evaluate the output");
    }

    // Invalid constructor arguments
    {
      const CompositeRandomVector vectorOutput(IdentityFunction(2), RandomVector(Normal(2)));
      Bool raised = false;
      try
      {
        QuantileConditionalSampler sampler(vectorOutput, 2.0, 1);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "A vector output must be rejected");

      raised = false;
      try
      {
        const RandomVector unknownDistribution;
        QuantileConditionalSampler sampler(unknownDistribution, 2.0, 1);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "A random vector without a retrievable distribution must be rejected");
    }

    // Invalid accessor and evaluation arguments
    {
      QuantileConditionalSampler sampler;
      const Scalar invalidRanges[] = {0.0, -1.0, std::numeric_limits<Scalar>::infinity(), std::numeric_limits<Scalar>::quiet_NaN()};
      for (UnsignedInteger i = 0; i < 4; ++i)
      {
        Bool raised = false;
        try
        {
          sampler.setProposalRange(invalidRanges[i]);
        }
        catch (const InvalidArgumentException &)
        {
          raised = true;
        }
        checkCond(raised, "An invalid proposal range must be rejected");
      }

      Bool raised = false;
      try
      {
        sampler.setBurnIn(0);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "A zero burn-in must be rejected");

      raised = false;
      try
      {
        sampler.generatePopulation(0);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "An empty population must be rejected");

      raised = false;
      try
      {
        sampler.evaluate(Sample(2, 3));
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "A sample with the wrong dimension must be rejected");

      raised = false;
      try
      {
        sampler.evaluate(Point(2));
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "A point with the wrong dimension must be rejected");

      const Greater greaterImplementation;
      raised = false;
      try
      {
        sampler.sample(Point(2), ComparisonOperator(greaterImplementation), 0.0);
      }
      catch (const InvalidArgumentException &)
      {
        raised = true;
      }
      checkCond(raised, "A starting point with the wrong dimension must be rejected");
    }
  }
  catch (const TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
