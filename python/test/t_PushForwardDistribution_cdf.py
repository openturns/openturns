# -*- coding: utf-8 -*-
import math
import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

# Bounded monotone map: Y = 2 X with X ~ U(-1, 1) is U(-2, 2).
increasing = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(-1.0, 1.0)
)
for y in [-2.5, -2.0, -1.0, 0.0, 1.5, 2.0, 2.5]:
    expected = min(1.0, max(0.0, 0.25 * (y + 2.0)))
    ott.assert_almost_equal(increasing.computeCDF([y]), expected, 1e-10, 1e-12)

# Interval probabilities on the same distribution, including intervals that
# straddle the support.
for lower, upper in [(-1.0, 1.0), (-3.0, -2.5), (-0.5, 0.5), (2.2, 3.0)]:
    expected = max(0.0, min(2.0, upper) - max(-2.0, lower)) / 4.0
    ott.assert_almost_equal(
        increasing.computeProbability(ot.Interval([lower], [upper])),
        expected,
        1e-10,
        1e-12,
    )

# Decreasing monotone map: Y = -X with X ~ U(0, 1) is U(-1, 0).
decreasing = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["-x"]), ot.Uniform(0.0, 1.0)
)
for y in [-2.0, -1.0, -0.25, 0.0, 1.0]:
    expected = min(1.0, max(0.0, y + 1.0))
    ott.assert_almost_equal(decreasing.computeCDF([y]), expected, 1e-10, 1e-12)

# Singular map at the lower boundary of the antecedent support: the derivative
# of the square root is infinite at zero, so the closed support endpoints are
# clipped at the epsilon quantiles and never evaluated at zero. The neglected
# tail mass is at most twice Distribution-DefaultQuantileEpsilon, below the test tolerance.
squareRoot = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["sqrt(x)"]), ot.Uniform(0.0, 1.0)
)
for y in [0.0, 0.25, 0.5, 1.0]:
    ott.assert_almost_equal(squareRoot.computeCDF([y]), y * y, 1e-10, 1e-12)

# Non-injective map on an unbounded antecedent: Y = X^2 with X ~ N(0, 1) is a
# chi-square distribution with one degree of freedom.
squared = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x^2"]), ot.Normal()
)
chiSquare = ot.ChiSquare(1)
for y in [-1.0, 0.0, 0.5, 1.0, 4.0]:
    expected = 0.0 if y <= 0.0 else chiSquare.computeCDF([y])
    ott.assert_almost_equal(squared.computeCDF([y]), expected, 1e-8, 1e-12)

# Interval probability of the same non-injective map.
ott.assert_almost_equal(
    squared.computeProbability(ot.Interval([0.25], [1.0])),
    chiSquare.computeProbability(ot.Interval([0.25], [1.0])),
    1e-8,
    1e-12,
)

# Bounded antecedent with integrable singular densities at both support
# endpoints: the monotone partition keeps both endpoints, so the exact CDF is
# recovered without losing mass in a numerical margin.
beta = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Beta(0.5, 0.5, 0.0, 1.0)
)
for y in [0.0, 1.0e-8, 0.25, 0.5, 0.75, 1.0]:
    expected = 0.0 if y == 0.0 else (1.0 if y == 1.0 else (2.0 / math.pi) * math.asin(math.sqrt(y)))
    ott.assert_almost_equal(beta.computeCDF([y]), expected, 1e-8, 1e-12)

# Wide clipped support: FisherSnedecor(1, 3) has a finite mean but a very
# heavy upper tail; the quantization tolerance of the inversion solver must
# not grow with the clipped support width.
fisher = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.FisherSnedecor(1.0, 3.0)
)
fisherReference = ot.FisherSnedecor(1.0, 3.0)
for y in [0.25, 0.5, 1.0, 2.0, 4.0]:
    ott.assert_almost_equal(
        fisher.computeCDF([y]), fisherReference.computeCDF([y]), 1e-8, 1e-10
    )

# Unbounded monotone map: Y = 2 X with X ~ N(0, 1) is N(0, 2). The clipping
# of the antecedent range neglects at most twice
# Distribution-DefaultQuantileEpsilon of mass.
normalAntecedent = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Normal()
)
reference = ot.Normal(0.0, 2.0)
for y in [-100.0, -3.0, -0.5, 0.0, 1.0, 3.0, 100.0]:
    expected = reference.computeCDF([y])
    ott.assert_almost_equal(
        normalAntecedent.computeCDF([y]), expected, 1e-8, 1e-12
    )
ott.assert_almost_equal(
    normalAntecedent.computeProbability(ot.Interval([-1.0], [2.0])),
    reference.computeProbability(ot.Interval([-1.0], [2.0])),
    1e-8,
    1e-12,
)
# An unbounded side carrying a finite placeholder coordinate must be treated as
# unbounded by the scalar probability path.
ott.assert_almost_equal(
    normalAntecedent.computeProbability(
        ot.Interval([-1.0], [1.0], [False], [True])
    ),
    reference.computeCDF([1.0]),
    1e-8,
    1e-12,
)
ott.assert_almost_equal(
    normalAntecedent.computeProbability(
        ot.Interval([0.5], [1.0], [True], [False])
    ),
    1.0 - reference.computeCDF([0.5]),
    1e-8,
    1e-12,
)
ott.assert_almost_equal(
    normalAntecedent.computeProbability(
        ot.Interval([-1.0], [1.0], [False], [False])
    ),
    1.0,
    1e-8,
    1e-12,
)
# Far in the tail the CDF saturates, with only the clipped tail mass missing.
# The clipped support is not renormalized: the remaining probability is the
# original measure restricted to the clipped support, strictly below one.
epsilon = ot.ResourceMap.GetAsScalar("Distribution-DefaultQuantileEpsilon")
assert abs(normalAntecedent.computeCDF([-100.0])) <= 2.0 * epsilon + 1e-15
assert abs(normalAntecedent.computeCDF([100.0]) - 1.0) <= 2.0 * epsilon + 1e-15
assert normalAntecedent.computeCDF([100.0]) <= 1.0 - epsilon

# A semi-infinite antecedent is clipped on its unbounded side only.
halfNormal = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x + 1.0"]),
    ot.TruncatedDistribution(ot.Normal(), 0.0, ot.TruncatedDistribution.LOWER),
)
referenceHalfNormal = ot.TruncatedDistribution(
    ot.Normal(1.0, 1.0), 1.0, ot.TruncatedDistribution.LOWER
)
for y in [0.5, 1.0, 2.0, 4.0]:
    ott.assert_almost_equal(
        halfNormal.computeCDF([y]),
        referenceHalfNormal.computeCDF([y]),
        1e-8,
        1e-12,
    )

# A finite support near the scalar overflow threshold must not overflow the
# composite grid intermediates: sin(x / 1e307) with x uniform on [-1e307, 1e307]
# is the sine of a uniform variable on [-1, 1], whose CDF at zero is one half
hugeUniform = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["sin(x / 1.0e307)"]),
    ot.Uniform(-1.0e307, 1.0e307),
)
ott.assert_almost_equal(hugeUniform.computeCDF([0.0]), 0.5, 1e-4, 1e-6)

# The cached univariate partition follows function and parameter updates, and
# survives a save/load round trip.
assert squared.computeCDF([1.0]) == squared.computeCDF([1.0])
squared.setFunction(ot.SymbolicFunction(["x"], ["x"]))
squared.setAntecedent(ot.Normal())
ott.assert_almost_equal(
    squared.computeCDF([0.5]), ot.Normal().computeCDF([0.5]), 1e-8, 1e-12
)
updated = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(0.0, 1.0)
)
ott.assert_almost_equal(updated.computeCDF([0.5]), 0.25, 1e-10, 1e-12)
updated.setParameter([0.0, 0.5])
ott.assert_almost_equal(updated.computeCDF([0.5]), 0.5, 1e-10, 1e-12)

# Quantile endpoints of a degenerate image keep the stored range.
constantMap = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["0.0"]), ot.Uniform(0.0, 1.0)
)
ott.assert_almost_equal(constantMap.getRange().getLowerBound()[0], 0.0, 1e-12, 1e-12)
ott.assert_almost_equal(constantMap.getRange().getUpperBound()[0], 0.0, 1e-12, 1e-12)
ott.assert_almost_equal(constantMap.computeQuantile(0.0)[0], 0.0, 1e-12, 1e-12)
ott.assert_almost_equal(constantMap.computeQuantile(1.0)[0], 0.0, 1e-12, 1e-12)

# A target above the retained probability mass of a clipped unbounded
# antecedent uses the finite clipped image endpoint instead of expanding
# until overflow.
identityNormal = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Normal()
)
clippedUpper = identityNormal.getRange().getUpperBound()[0]
clippedQuantile = identityNormal.computeQuantile(1.0 - 1.0e-15)[0]
assert math.isfinite(clippedQuantile)
ott.assert_almost_equal(clippedQuantile, clippedUpper, 1e-10, 1e-12)

# On a CDF plateau, a quantile is the infimum of the plateau, including when
# a USER range endpoint lies inside the plateau.
identityMap = ot.SymbolicFunction(["x"], ["x"])
equalMixture = ot.Mixture(
    [ot.Uniform(0.0, 1.0), ot.Uniform(2.0, 3.0)], [0.5, 0.5]
)
for lower, upper in [(1.5, 4.0), (0.5, 1.8), (0.0, 4.0)]:
    plateau = otexp.PushForwardDistribution(identityMap, equalMixture)
    plateau.setRange(ot.Interval([lower], [upper]))
    ott.assert_almost_equal(plateau.computeQuantile(0.5)[0], 1.0, 1e-8, 1e-12)
shiftedMixture = ot.Mixture(
    [ot.Uniform(1.0, 2.0), ot.Uniform(4.0, 5.0)], [0.5, 0.5]
)
plateau = otexp.PushForwardDistribution(identityMap, shiftedMixture)
plateau.setRange(ot.Interval([1.0], [3.0]))
ott.assert_almost_equal(plateau.computeQuantile(0.5)[0], 2.0, 1e-8, 1e-12)

# Loading a readable archive must not evaluate the restored antecedent: the
# search interval it feeds is derived lazily, on first use.


class ProbeUniform(ot.PythonDistribution):
    getMeanCalls = 0

    def __init__(self, a=-1.0, b=1.0):
        ot.PythonDistribution.__init__(self, 1)
        self.a = a
        self.b = b

    def getRange(self):
        return ot.Interval([self.a], [self.b], [True], [True])

    def getRealization(self):
        return [self.a + (self.b - self.a) * ot.RandomGenerator.Generate()]

    def computeCDF(self, x):
        return min(1.0, max(0.0, (x[0] - self.a) / (self.b - self.a)))

    def computePDF(self, x):
        return 1.0 / (self.b - self.a) if self.a <= x[0] <= self.b else 0.0

    def getMean(self):
        ProbeUniform.getMeanCalls += 1
        return [0.5 * (self.a + self.b)]


probed = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Distribution(ProbeUniform(-1.0, 1.0))
)
if HAVE_LIBXML2:
    probedFile = "t_PushForwardDistribution_cdf_probe.xml"
    if os.path.exists(probedFile):
        os.remove(probedFile)
    probedStudy = ot.Study()
    probedStudy.setStorageManager(ot.XMLStorageManager(probedFile))
    probedStudy.add("distribution", probed)
    probedStudy.save()
    ProbeUniform.getMeanCalls = 0
    loadedProbedStudy = ot.Study()
    loadedProbedStudy.setStorageManager(ot.XMLStorageManager(probedFile))
    loadedProbedStudy.load()
    loadedProbed = otexp.PushForwardDistribution()
    loadedProbedStudy.fillObject("distribution", loadedProbed)
    assert ProbeUniform.getMeanCalls == 0
    ott.assert_almost_equal(loadedProbed.computeCDF([0.5]), 0.625, 1e-8, 1e-12)
    assert ProbeUniform.getMeanCalls == 0
    ott.assert_almost_equal(loadedProbed.computePDF([0.5]), 0.25, 1e-8, 1e-12)
    assert ProbeUniform.getMeanCalls > 0
    os.remove(probedFile)

if HAVE_LIBXML2:
    studyFile = "t_PushForwardDistribution_cdf.xml"
    if os.path.exists(studyFile):
        os.remove(studyFile)
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(studyFile))
    study.add("distribution", normalAntecedent)
    study.save()
    loadedStudy = ot.Study()
    loadedStudy.setStorageManager(ot.XMLStorageManager(studyFile))
    loadedStudy.load()
    loaded = otexp.PushForwardDistribution()
    loadedStudy.fillObject("distribution", loaded)
    ott.assert_almost_equal(loaded.computeCDF([1.0]), reference.computeCDF([1.0]), 1e-8, 1e-12)
    os.remove(studyFile)

# Higher-dimensional maps keep the generic integration of the pushed density.
sumDimension = 2
sumFunction = ot.SymbolicFunction(
    ["x0", "x1"], ["x0 + x1"]
)
sumDistribution = otexp.PushForwardDistribution(
    sumFunction, ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * sumDimension)
)
ott.assert_almost_equal(sumDistribution.computeCDF([0.0]), 0.5, 1e-4, 1e-6)
ott.assert_almost_equal(
    sumDistribution.computeProbability(ot.Interval([-0.5], [0.5])), 0.4375, 1e-4, 1e-6
)
