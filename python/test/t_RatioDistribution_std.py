#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# The ratio of two independent standard normal variables is a Cauchy
# distribution.  Checking the density at zero is a regression test for the
# singularity of the old X * (1 / Y) composition.
normal = ot.Normal()
ratio = otexp.RatioDistribution(normal, normal)
assert ratio.getClassName() == "RatioDistribution"
assert ratio.getDimension() == 1
assert ratio.isContinuous()
assert not ratio.isDiscrete()
assert not ratio.isIntegral()
assert not ratio.isElliptical()
assert not ratio.getRange().getFiniteLowerBound()[0]
assert not ratio.getRange().getFiniteUpperBound()[0]

for z, pdf, cdf in [
    (0.0, 1.0 / math.pi, 0.5),
    (1.0, 1.0 / (2.0 * math.pi), 0.75),
    (-1.0, 1.0 / (2.0 * math.pi), 0.25),
    (2.0, 1.0 / (5.0 * math.pi), 0.5 + math.atan(2.0) / math.pi),
]:
    ott.assert_almost_equal(ratio.computePDF([z]), pdf, 1e-10, 1e-10)
    ott.assert_almost_equal(ratio.computeCDF([z]), cdf, 1e-10, 1e-10)

ott.assert_almost_equal(
    ratio.computeProbability(ot.Interval(0.0, 1.0)), 0.25, 1e-9, 1e-9
)
ott.assert_almost_equal(ratio.computeQuantile(0.25), [-1.0], 1e-9, 1e-9)
ott.assert_almost_equal(ratio.computeQuantile(0.5), [0.0], 1e-9, 1e-9)
ott.assert_almost_equal(ratio.computeQuantile(0.75), [1.0], 1e-9, 1e-9)
ott.assert_almost_equal(ratio.computeQuantile(0.75, True), [-1.0], 1e-9, 1e-9)

# The CDF must remain accurate far in the tails, where the contribution of a
# vanishing denominator is concentrated in an interval of width 1 / |z|.
for z in [100.0, 1000.0, 2048.0, 1.0e5, -100.0, -1000.0, -2048.0, -1.0e5]:
    ott.assert_almost_equal(
        ratio.computeCDF([z]), 0.5 + math.atan(z) / math.pi, 1e-12, 1e-12
    )
for z in [100.0, 2048.0, 1.0e5]:
    ott.assert_almost_equal(
        ratio.computeComplementaryCDF([z]),
        math.atan(1.0 / z) / math.pi,
        1e-12,
        1e-15,
    )

# A one-sided denominator support containing zero exercises the remaining
# tail branch.  The exact CDF follows from integrating the uniform numerator
# CDF against the exponential density.
uniform = ot.Uniform(-1.0, 1.0)
exponential = ot.Exponential()
exponential_ratio = otexp.RatioDistribution(uniform, exponential)
for z in [2048.0, -2048.0]:
    a = 1.0 / abs(z)
    if z > 0.0:
        expected = 0.5 * z * (1.0 - (1.0 + a) * math.exp(-a))
        expected += 0.5 * (1.0 + math.exp(-a))
    else:
        expected = 0.5 * (
            (1.0 - math.exp(-a)) - abs(z) * (1.0 - (1.0 + a) * math.exp(-a))
        )
    cdf = exponential_ratio.computeCDF([z])
    ott.assert_almost_equal(cdf, expected, 1e-10, 1e-10)

# The symmetric numerator makes the distribution unchanged when the
# denominator sign is flipped.
negative_exponential = ot.Exponential() * -1.0
negative_ratio = otexp.RatioDistribution(uniform, negative_exponential)
for z in [2048.0, -2048.0]:
    cdf = negative_ratio.computeCDF([z])
    expected = exponential_ratio.computeCDF([z])
    ott.assert_almost_equal(cdf, expected, 1e-10, 1e-10)


# The normal/normal ratio is a standard Cauchy distribution.  The exact
# quantiles exercise both tail branches and the bracket expansion.  Evaluate
# the tangent in its stable form near the tails.
def cauchy_quantile(p):
    if p < 0.5:
        return -1.0 / math.tan(math.pi * p)
    return 1.0 / math.tan(math.pi * (1.0 - p))


for p in [1.0e-6, 1.0 - 1.0e-6, 1.0 - 1.0e-10, 1.0 - 1.0e-12, 1.0 - 1.0e-14]:
    ott.assert_almost_equal(
        ratio.computeQuantile(p),
        [cauchy_quantile(p)],
        1e-10,
        1e-8,
    )
ott.assert_almost_equal(
    ratio.computeQuantile(1.0e-12, True),
    [1.0 / math.tan(math.pi * 1.0e-12)],
    1e-10,
    1e-8,
)
ott.assert_almost_equal(
    ratio.computeCharacteristicFunction(1.0),
    complex(math.exp(-1.0), 0.0),
    1e-9,
    1e-9,
)

# The division operator must dispatch to RatioDistribution for continuous
# operands and must be accurate at zero.
quotient = ot.Normal() / ot.Normal()
assert quotient.getImplementation().getClassName() == "RatioDistribution"
pdf_zero = quotient.computePDF([0.0])
ott.assert_almost_equal(pdf_zero, 1.0 / math.pi, 1e-10, 1e-10)

# A bounded ratio with an analytic density.
bounded = otexp.RatioDistribution(ot.Uniform(0.0, 1.0), ot.Uniform(1.0, 2.0))
ott.assert_almost_equal(bounded.getRange().getLowerBound(), [0.0])
ott.assert_almost_equal(bounded.getRange().getUpperBound(), [1.0])
assert bounded.getRange().getFiniteLowerBound()[0]
assert bounded.getRange().getFiniteUpperBound()[0]
# The range inherits the finiteness of the numerator bounds: a normal
# numerator is unbounded even when the denominator is bounded away from zero.
unbounded_numerator = otexp.RatioDistribution(ot.Normal(), ot.Uniform(1.0, 2.0))
assert not unbounded_numerator.getRange().getFiniteLowerBound()[0]
assert not unbounded_numerator.getRange().getFiniteUpperBound()[0]
negative_unbounded_numerator = otexp.RatioDistribution(
    ot.Normal(), ot.Uniform(-2.0, -1.0)
)
assert not negative_unbounded_numerator.getRange().getFiniteLowerBound()[0]
assert not negative_unbounded_numerator.getRange().getFiniteUpperBound()[0]
# A one-sided numerator only bounds the matching side of the ratio range.
half_bounded = otexp.RatioDistribution(ot.Exponential(), ot.Uniform(1.0, 2.0))
assert half_bounded.getRange().getFiniteLowerBound()[0]
assert not half_bounded.getRange().getFiniteUpperBound()[0]

# A nonnegative denominator whose support only touches zero at its lower bound
# gives a nonnegative ratio: its range must not span negative values, and the
# ratio must accept a fractional power, see issue #3516.
gumbel = ot.TruncatedDistribution(
    ot.Gumbel(1013.0, 558.0), 0.0, ot.TruncatedDistribution.LOWER
)
normal_truncated = ot.TruncatedDistribution(
    ot.Normal(30.0, 7.5), 0.0, ot.TruncatedDistribution.LOWER
)
nonnegative_ratio = gumbel / normal_truncated
assert nonnegative_ratio.getImplementation().getClassName() == "RatioDistribution"
range_ = nonnegative_ratio.getRange()
ott.assert_almost_equal(range_.getLowerBound(), [0.0])
assert range_.getFiniteLowerBound()[0]
assert not range_.getFiniteUpperBound()[0]
powered = nonnegative_ratio**0.6
assert powered.getRange().getLowerBound()[0] >= 0.0
ott.assert_almost_equal(nonnegative_ratio.computeCDF(1.0), 0.0111324486, 1e-8, 1e-6)

# Symmetrically for a nonpositive denominator touching zero at its upper bound.
nonpositive_denominator = ot.Uniform(0.0, 1.0) * -1.0
negative_ratio = ot.Uniform(1.0, 2.0) / nonpositive_denominator
range_ = negative_ratio.getRange()
ott.assert_almost_equal(range_.getUpperBound(), [-1.0])
assert range_.getFiniteUpperBound()[0]
assert not range_.getFiniteLowerBound()[0]

# An unbounded denominator endpoint must not leak its numerical cutoff into
# the finite-side ratio bound.
positive_exponential = ot.Exponential()
negative_exponential = positive_exponential * -1.0
for numerator, denominator, lower, upper in [
    (ot.Uniform(1.0, 2.0), positive_exponential, 0.0, None),
    (ot.Uniform(-2.0, -1.0), positive_exponential, None, 0.0),
    (ot.Uniform(1.0, 2.0), negative_exponential, None, 0.0),
    (ot.Uniform(-2.0, -1.0), negative_exponential, 0.0, None),
]:
    range_ = otexp.RatioDistribution(numerator, denominator).getRange()
    if lower is None:
        assert not range_.getFiniteLowerBound()[0]
    else:
        assert range_.getFiniteLowerBound()[0]
        ott.assert_almost_equal(range_.getLowerBound(), [lower])
    if upper is None:
        assert not range_.getFiniteUpperBound()[0]
    else:
        assert range_.getFiniteUpperBound()[0]
        ott.assert_almost_equal(range_.getUpperBound(), [upper])

half_bounded = otexp.RatioDistribution(ot.Uniform(1.0, 2.0), positive_exponential)
ott.assert_almost_equal(half_bounded.computeQuantile(0.0), [0.0])

ott.assert_almost_equal(bounded.computePDF([0.25]), 1.5, 1e-10, 1e-10)
ott.assert_almost_equal(bounded.computePDF([0.75]), 7.0 / 18.0, 1e-10, 1e-10)
ott.assert_almost_equal(bounded.computeCDF([0.25]), 0.375, 1e-10, 1e-10)
ott.assert_almost_equal(bounded.computeCDF([0.5]), 0.75, 1e-10, 1e-10)
ott.assert_almost_equal(bounded.computeCDF([0.75]), 23.0 / 24.0, 1e-10, 1e-10)
ott.assert_almost_equal(
    bounded.computeProbability(ot.Interval(0.25, 0.75)), 7.0 / 12.0, 1e-9, 1e-9
)
ott.assert_almost_equal(bounded.computeQuantile(0.375), [0.25], 1e-9, 1e-9)
ott.assert_almost_equal(bounded.computeQuantile(0.5), [1.0 / 3.0], 1e-9, 1e-9)
# The same ratio with a negative denominator exercises the negative branch of
# the CDF integral.
negative = otexp.RatioDistribution(ot.Uniform(0.0, 1.0), ot.Uniform(-2.0, -1.0))
ott.assert_almost_equal(negative.getRange().getLowerBound(), [-1.0])
ott.assert_almost_equal(negative.getRange().getUpperBound(), [0.0])
ott.assert_almost_equal(negative.computePDF([-0.5]), 1.5, 1e-10, 1e-10)
ott.assert_almost_equal(negative.computeCDF([-0.5]), 0.25, 1e-10, 1e-10)
# The density is concentrated in a very narrow interval close to the upper
# bound: this checks that the integration domain is restricted to the
# numerator support.
ott.assert_almost_equal(
    bounded.computePDF([0.9999]), 0.00010001500200016724, 1e-12, 1e-12
)

mean = 0.5 * math.log(2.0)
variance = 1.0 / 6.0 - mean * mean
ott.assert_almost_equal(bounded.getMean(), [mean], 1e-10, 1e-10)
ott.assert_almost_equal(bounded.getMoment(1), [mean], 1e-10, 1e-10)
ott.assert_almost_equal(bounded.getMoment(2), [1.0 / 6.0], 1e-10, 1e-10)
ott.assert_almost_equal(bounded.getCovariance()[0, 0], variance, 1e-10, 1e-10)

# A denominator whose support only touches zero at an endpoint may have finite
# inverse moments.  The lognormal density vanishes faster than any power at
# zero, while a gamma density with shape k has a finite inverse moment of order
# n as long as k > n.
logNormalRatio = otexp.RatioDistribution(ot.Normal(), ot.LogNormal())
ott.assert_almost_equal(logNormalRatio.getMean(), [0.0], 1e-10, 1e-10)
ott.assert_almost_equal(logNormalRatio.getMoment(1), [0.0], 1e-10, 1e-10)
ott.assert_almost_equal(logNormalRatio.getMoment(2), [math.exp(2.0)], 1e-8, 1e-8)
ott.assert_almost_equal(logNormalRatio.getCovariance()[0, 0], math.exp(2.0), 1e-8, 1e-8)
gammaRatio = otexp.RatioDistribution(ot.Normal(), ot.Gamma(3.0, 1.0))
ott.assert_almost_equal(gammaRatio.getMean(), [0.0], 1e-10, 1e-10)
ott.assert_almost_equal(gammaRatio.getMoment(1), [0.0], 1e-10, 1e-10)
ott.assert_almost_equal(gammaRatio.getMoment(2), [0.5], 1e-8, 1e-8)
ott.assert_almost_equal(gammaRatio.getCovariance()[0, 0], 0.5, 1e-8, 1e-8)

# The first inverse moment of a gamma(k) denominator is finite for k > 1, but
# the second one diverges for k = 2.
partialGammaRatio = otexp.RatioDistribution(ot.Normal(), ot.Gamma(2.0, 1.0))
ott.assert_almost_equal(partialGammaRatio.getMean(), [0.0], 1e-10, 1e-10)
with ott.assert_raises(RuntimeError):
    partialGammaRatio.getCovariance()

# An exponential denominator vanishes linearly at zero: its inverse moments
# diverge and must be reported as not defined instead of returning a large
# finite quadrature value.
divergentRatio = otexp.RatioDistribution(ot.Normal(), ot.Exponential())
with ott.assert_raises(RuntimeError):
    divergentRatio.getMoment(1)
with ott.assert_raises(RuntimeError):
    divergentRatio.getMean()

ott.assert_almost_equal(bounded.getLeft(), ot.Uniform(0.0, 1.0))
ott.assert_almost_equal(bounded.getRight(), ot.Uniform(1.0, 2.0))
ott.assert_almost_equal(bounded.getParameter(), [0.0, 1.0, 1.0, 2.0])
bounded.setParameter([0.5, 1.0, 2.0, 3.0])
ott.assert_almost_equal(bounded.getLeft(), ot.Uniform(0.5, 1.0))
ott.assert_almost_equal(bounded.getRight(), ot.Uniform(2.0, 3.0))

bounded = otexp.RatioDistribution(ot.Uniform(0.0, 1.0), ot.Uniform(1.0, 2.0))
validation = ott.DistributionValidation(bounded)
validation.skipPDFAtLowerBound()
validation.skipEntropy()
validation.setMomentsSamplingSize(100000)
validation.setDomainSamplingSize(10000)
validation.run()

# The ratio of a standard normal variable by a standard normal variable has
# no finite moments because the denominator support contains zero.
for method in [ratio.getMean, ratio.getCovariance, ratio.getSkewness]:
    with ott.assert_raises(RuntimeError):
        method()
with ott.assert_raises(RuntimeError):
    ratio.getMoment(1)

# Error cases
with ott.assert_raises(TypeError):
    ratio.computePDF([1.0, 2.0])
with ott.assert_raises(TypeError):
    ratio.computeCDF([1.0, 2.0])
with ott.assert_raises(TypeError):
    ratio.setParameter([1.0])
with ott.assert_raises(TypeError):
    otexp.RatioDistribution(ot.Normal(2), ot.Normal())
with ott.assert_raises(TypeError):
    otexp.RatioDistribution(ot.Poisson(), ot.Normal())
with ott.assert_raises(TypeError):
    bounded.setLeft(ot.Poisson())
with ott.assert_raises(TypeError):
    bounded.setRight(ot.Normal(2))

# --- RatioDistribution: direct logarithmic characteristic function ---
assert ratio.computeLogCharacteristicFunction(0.0) == 0.0
for t in [1.0e-4, 1.0e-3, 0.01, 0.1, 0.5, 1.0, 2.0]:
    log_cf = ratio.computeLogCharacteristicFunction(t)
    cf = ratio.computeCharacteristicFunction(t)
    # The standard Cauchy characteristic function is exp(-|t|).
    ott.assert_almost_equal(log_cf.real, -t, 1e-8, 1e-10)
    ott.assert_almost_equal(log_cf.imag, 0.0, 0.0, 1e-8)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-8, 1e-10)
    ott.assert_almost_equal(
        ratio.computeLogCharacteristicFunction(-t), log_cf.conjugate(), 1e-12, 1e-12
    )
# A non-symmetric bounded ratio exercises the generic quadrature branch.
for t in [0.5, -0.5]:
    log_cf = bounded.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(
        cmath.exp(log_cf), bounded.computeCharacteristicFunction(t), 1e-9, 1e-10
    )

# --- RatioDistribution: Cauchy tails, zero-crossing denominator and oscillatory
# numerator characteristic functions ---
# The standard normal ratio is cauchy: phi(t) = exp(-|t|).  The relative
# tolerance checks the exponentially small tail at large arguments, where an
# absolute tolerance would return the quadrature noise floor instead.
for t in [0.5, 1.0, 2.0, 10.0, 50.0, 100.0]:
    reference = math.exp(-t)
    cf = ratio.computeCharacteristicFunction(t)
    log_cf = ratio.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12 * reference)
    ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14 * reference)
    ott.assert_almost_equal(log_cf.real, -t, 1e-12, 1e-12)
    ott.assert_almost_equal(log_cf.imag, 0.0, 0.0, 1e-12)
    ott.assert_almost_equal(
        ratio.computeLogCharacteristicFunction(-t),
        log_cf.conjugate(),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        cmath.exp(log_cf), cf, 1e-12, 1e-12 * reference
    )

# A denominator whose finite support crosses zero exercises the split at the
# pole.  The references integrate the uniform density (denominator) against
# the normal CF: int_{-1}^{1} (1/2) exp(-t^2 / (2 u^2)) du.
normal_over_uniform = otexp.RatioDistribution(ot.Normal(), ot.Uniform(-1.0, 1.0))
for t, reference in {
    0.5: 0.49580244340678738540,
    1.0: 0.20884091428928197557,
    2.0: 0.021283035250828595341,
    10.0: 1.8735944074586699191e-24,
}.items():
    cf = normal_over_uniform.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12 * reference)
    ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14 * reference)
    log_cf = normal_over_uniform.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(
        cmath.exp(log_cf), cf, 1e-12, 1e-12 * reference
    )

# An unbounded denominator with a numerator whose CF oscillates with zero
# limiting magnitude (uniform) exercises the transformed integral near u = 0.
# The independent references use the substitution v = t / u and integrate the
# resulting oscillatory integral by a high-precision quadrature.
uniform_over_normal = otexp.RatioDistribution(ot.Uniform(0.0, 1.0), ot.Normal())
assert not uniform_over_normal.getRange().getFiniteLowerBound()[0]
assert not uniform_over_normal.getRange().getFiniteUpperBound()[0]
for t, reference in {
    0.5: 0.7252413066066788920000196,
    1.0: 0.5164716806302984656154394,
    2.0: 0.2427183816667783101517371,
    5.0: -0.009501421915708663402110537,
    10.0: -0.005263492238070287776810201,
}.items():
    cf = uniform_over_normal.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf.real, reference, 1e-6, 1e-6)
    ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-10)
    log_cf = uniform_over_normal.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-6, 1e-10)
    ott.assert_almost_equal(
        uniform_over_normal.computeCharacteristicFunction(-t),
        cf.conjugate(),
        1e-6,
        1e-10,
    )

# A bounded denominator away from zero with an unbounded normal numerator
# keeps the bounded quadrature branch and uses the exact normal CF.
normal_over_positive_uniform = otexp.RatioDistribution(
    ot.Normal(), ot.Uniform(0.5, 1.0)
)
for t, reference in {
    0.5: 0.78276397252429279524,
    1.0: 0.3963987933277353558,
    2.0: 0.042548159994840977058,
    10.0: 3.7471888149173398382e-24,
}.items():
    cf = normal_over_positive_uniform.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12 * reference)
    ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14 * reference)
