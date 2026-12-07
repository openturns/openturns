#!/usr/bin/env python

from pathlib import Path
from tempfile import TemporaryDirectory

import openturns as ot


def run(make, cov=None, std=None):
    algo = make()
    algo.setMaximumOuterSampling(300)
    if cov is not None:
        algo.setMaximumCoefficientOfVariation(cov)
    if std is not None:
        algo.setMaximumStandardDeviation(std)

    ot.RandomGenerator.SetSeed(0)
    with TemporaryDirectory() as directory:
        filename = Path(directory) / "simulation.log"
        ot.Log.Show(ot.Log.WARN)
        ot.Log.SetFile(str(filename))
        try:
            algo.run()
        finally:
            ot.Log.Reset()
        warnings = filename.read_text()

    result = algo.getResult()
    return (
        result.getOuterSampling(),
        result.getProbabilityEstimate(),
        result.getVarianceEstimate(),
        ot.RandomGenerator.Generate(),
    ), warnings


event = ot.ThresholdEvent(
    ot.CompositeRandomVector(
        ot.SymbolicFunction(["x1", "x2"], ["x1+x2"]), ot.RandomVector(ot.Normal(2))
    ),
    ot.Greater(),
    4.0,
)


def make_physical_ceis():
    algo = ot.PhysicalSpaceCrossEntropyImportanceSampling(
        event, ot.Normal(2), [0, 2], [0.0, 0.0], ot.Interval([-8.0] * 2, [8.0] * 2), 0.5
    )
    algo.setOptimizationAlgorithm(ot.Cobyla())
    return algo


cov_text = "maximum coefficient of variation as a stopping criterion."
std_text = "maximum standard deviation as a stopping criterion."

for make in (
    lambda: ot.NAIS(event, 0.5),
    lambda: ot.StandardSpaceCrossEntropyImportanceSampling(event, 0.5),
    make_physical_ceis,
    lambda: ot.SubsetSampling(event),
):
    name = make().getClassName()
    cov_warning = name + " does not use the " + cov_text
    std_warning = name + " does not use the " + std_text
    baseline, warnings = run(make)
    assert cov_warning not in warnings and std_warning not in warnings, name

    for cov, std, expected_cov, expected_std in (
        (0.5, None, 1, 0),
        (None, 0.5, 0, 1),
        (0.5, 0.5, 1, 1),
    ):
        result, warnings = run(make, cov, std)
        assert (warnings.count(cov_warning), warnings.count(std_warning)) == (
            expected_cov,
            expected_std,
        ), (name, cov, std, warnings)
        # Includes the next RNG draw: diagnostics must not change the simulation.
        assert result == baseline, (name, baseline, result)

# Monte Carlo really does support these criteria and must not warn.
def make_mc():
    return ot.ProbabilitySimulationAlgorithm(event, ot.MonteCarloExperiment())


baseline, _ = run(make_mc)
result, warnings = run(make_mc, std=0.5)
assert result[0] < baseline[0]
assert cov_text not in warnings and std_text not in warnings
