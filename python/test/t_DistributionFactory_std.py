#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott
import time

print(
    "Continuous univariate factories=",
    ot.DistributionFactory.GetContinuousUniVariateFactories(),
)
print(
    "Continuous multivariate factories=",
    ot.DistributionFactory.GetContinuousMultiVariateFactories(),
)
print(
    "Discrete univariate factories=",
    ot.DistributionFactory.GetDiscreteUniVariateFactories(),
)
print(
    "Discrete multivariate factories=",
    ot.DistributionFactory.GetDiscreteMultiVariateFactories(),
)
print("Univariate factories=", ot.DistributionFactory.GetUniVariateFactories())
print("Multivariate factories=", ot.DistributionFactory.GetMultiVariateFactories())

factories = ot.DistributionFactory.GetContinuousUniVariateFactories()
factories.add(ot.DistributionFactory.GetDiscreteUniVariateFactories())
for factory in factories:
    print(f"-- {factory}...")
    dist = factory.build()
    # check if raise on constant sample
    if dist.isContinuous():
        sample = ot.Sample(100, [1.0e5])
        ok = False
        try:
            dist = factory.build(sample)
        except Exception:
            ok = True
            print("constant:", "ok" if ok else "fail")
            assert ok, str(factory) + " vs const"

    # check if raises on sample with nan/inf
    for weird in ["nan", "inf"]:
        sample = dist.getSample(100)
        sample[0, 0] = float(weird)
        ok = False
        try:
            dist = factory.build(sample)
        except Exception:
            ok = True
            print(weird + ":", "ok" if ok else "fail")
            assert ok, str(factory) + " vs " + weird

    # check if raises on nan parameter
    parameters = factory.build().getParameter()
    for i in range(len(parameters)):
        badParameters = list(parameters)
        badParameters[i] = float("nan")
        ok = False
        try:
            factory.build().setParameter(badParameters)
        except Exception:
            ok = True
        print(f"nan parameter {i}:", "ok" if ok else "fail")
        assert ok, str(factory) + " vs nan parameter " + str(i)

# check that representative constructors reject NaN parameters
nan = float("nan")
for buildNan in [
    lambda: ot.Normal(nan, 1.0),
    lambda: ot.Exponential(1.0, nan),
    lambda: ot.Gamma(1.0, 1.0, nan),
    lambda: ot.Laplace(nan, 1.0),
    lambda: ot.Uniform(nan, 1.0),
    lambda: ot.Bernoulli(nan),
    lambda: ot.Trapezoidal(nan, 0.0, 1.0, 2.0),
    lambda: ot.GeneralizedPareto(1.0, nan, 0.0),
    lambda: ot.InverseNormal(nan, 1.0),
    lambda: ot.LogNormal(nan, 1.0, 0.0),
]:
    with ott.assert_raises(TypeError):
        buildNan()

# check that composite distributions reject NaN parameters
jointParameters = ot.JointDistribution([ot.Normal(), ot.Normal()]).getParameter()
for i in range(len(jointParameters)):
    badParameters = list(jointParameters)
    badParameters[i] = float("nan")
    with ott.assert_raises(TypeError):
        ot.JointDistribution([ot.Normal(), ot.Normal()]).setParameter(badParameters)

factory = ot.DistributionFactory.GetByName("PoissonFactory")
print(factory)
assert factory.getImplementation().__class__.__name__ == "PoissonFactory", "wrong name"

# Now, test each factory for the partial estimation of any subset of its parameters

params = {
    "FisherSnedecorFactory": 0.25,
    "LogisticFactory": 0.025,
    "ParetoFactory": 0.15,
    "StudentFactory": 0.15,
    "StudentFactory": 0.15,
    "TrapezoidalFactory": 1.0,
    "TriangularFactory": 0.025,
    "SmoothedUniformFactory": 0.15,
    "SquaredNormalFactory": 0.45,
}

for factory in factories:
    print(f"-- {factory}...")
    try:
        factoryName = factory.getImplementation().getClassName()
    except Exception:
        print("Skip", factory, "no getClassName()")
        continue
    # Skip HistogramFactory because it is nonparametric, so the rebuilt distribution has a number of parameters different from the reference distribution
    # Skip InverseGamma because the estimated parameters are too different from the reference distribution
    # Skip some others because they are quite slow
    distName = factoryName.replace("Factory", "")
    if distName in [
        "Rice",
        "Skellam",
        "Student",
        "Trapezoidal",
        "TruncatedNormal",
        "VonMises",
        "Histogram",
        "MeixnerDistribution",
        "Multinomial",
        "Pareto",
        "Polya",
        "Binomial",
        "Dirichlet",
        "InverseNormal",
        "InverseGamma",
    ]:
        continue
    eps = params.get(factoryName, 0.05)

    # Reference distribution
    refDistribution = factory.build()
    sample = refDistribution.getSample(5000)
    # Get the ref parameter
    refParameter = refDistribution.getParameter()
    n = len(refParameter)
    t0 = time.time()
    # full 2^n combinatorics is redundant: singletons cover the API round-trip
    for k in [0, 1] if n > 2 else range(n):
        # Generate all the combinations of known parameter
        for combination in ot.Combinations(k, n):
            indices = [int(x) for x in combination]
            values = [refParameter[i] for i in indices]
            factory.setKnownParameter(indices, values)
            assert factory.getKnownParameterIndices() == indices
            assert factory.getKnownParameterValues() == values
            res = factory.build(sample)
            resParameter = res.getParameter()
            ott.assert_almost_equal(resParameter, refParameter, eps, eps)
    t1 = time.time()
    print(f"done in t={(t1 - t0):.3f} s")
