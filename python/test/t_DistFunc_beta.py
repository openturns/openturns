#!/usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

p1_values = [0.2, 1.4, 2.6, 3.8, 5.0]
p2_values = [0.2, 1.4, 2.6, 3.8, 5.0]
x_values = [0.1, 0.3, 0.5, 0.7, 0.9]
q_values = [0.1, 0.3, 0.5, 0.7, 0.9]

# pBeta: symmetry, complementary CDF and consistency with the Beta distribution
for p1 in p1_values:
    for p2 in p2_values:
        for x in x_values:
            value = ot.DistFunc.pBeta(p1, p2, x)
            assert 0.0 <= value <= 1.0
            ott.assert_almost_equal(
                ot.DistFunc.pBeta(p1, p2, x, True), 1.0 - value, 1e-12, 1e-15
            )
            ott.assert_almost_equal(
                value, 1.0 - ot.DistFunc.pBeta(p2, p1, 1.0 - x), 1e-12, 1e-15
            )

# pBeta: closed-form values
for x in x_values:
    ott.assert_almost_equal(ot.DistFunc.pBeta(1.0, 1.0, x), x, 1e-14, 0.0)
    ott.assert_almost_equal(
        ot.DistFunc.pBeta(1.0, 2.5, x), 1.0 - (1.0 - x) ** 2.5, 1e-14, 0.0
    )
    ott.assert_almost_equal(ot.DistFunc.pBeta(2.5, 1.0, x), x**2.5, 1e-14, 0.0)

# qBeta: inverse of pBeta, symmetry and tail flag
for p1 in p1_values:
    for p2 in p2_values:
        for q in q_values:
            value = ot.DistFunc.qBeta(p1, p2, q)
            assert 0.0 <= value <= 1.0
            ott.assert_almost_equal(ot.DistFunc.pBeta(p1, p2, value), q, 1e-10, 0.0)
            ott.assert_almost_equal(
                ot.DistFunc.qBeta(p1, p2, q, True),
                ot.DistFunc.qBeta(p1, p2, 1.0 - q),
                1e-12,
                0.0,
            )
            ott.assert_almost_equal(
                value,
                1.0 - ot.DistFunc.qBeta(p2, p1, 1.0 - q),
                1e-9,
                0.0,
            )

# qBeta: closed-form values
for q in q_values:
    ott.assert_almost_equal(ot.DistFunc.qBeta(1.0, 1.0, q), q, 1e-14, 0.0)
    ott.assert_almost_equal(
        ot.DistFunc.qBeta(1.0, 2.5, q), 1.0 - (1.0 - q) ** (1.0 / 2.5), 1e-13, 0.0
    )
    ott.assert_almost_equal(
        ot.DistFunc.qBeta(2.5, 1.0, q), q ** (1.0 / 2.5), 1e-13, 0.0
    )
    ott.assert_almost_equal(ot.DistFunc.qBeta(0.5, 1.0, q), q**2.0, 1e-13, 0.0)
    ott.assert_almost_equal(
        ot.DistFunc.qBeta(1.0, 2.5, q, True),
        1.0 - q ** (1.0 / 2.5),
        1e-13,
        0.0,
    )
    ott.assert_almost_equal(
        ot.DistFunc.qBeta(2.5, 1.0, q, True),
        (1.0 - q) ** (1.0 / 2.5),
        1e-13,
        0.0,
    )
    ott.assert_almost_equal(
        ot.DistFunc.qBeta(0.5, 1.0, q, True), (1.0 - q) ** 2.0, 1e-13, 0.0
    )
ott.assert_almost_equal(
    ot.DistFunc.qBeta(0.5, 1.0, 1.0e-100), 1.0e-200, 1e-12, 0.0
)
ott.assert_almost_equal(
    ot.DistFunc.qBeta(1000.0, 1.0, ot.SpecFunc.MinScalar),
    math.exp(math.log(ot.SpecFunc.MinScalar) / 1000.0),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.DistFunc.qBeta(1.0, 1000.0, ot.SpecFunc.MinScalar, True),
    -math.expm1(math.log(ot.SpecFunc.MinScalar) / 1000.0),
    1e-12,
    0.0,
)

# dBeta and logdBeta: consistency and closed-form values
for p1 in p1_values:
    for p2 in p2_values:
        for x in x_values:
            logpdf = ot.DistFunc.logdBeta(p1, p2, x)
            pdf = ot.DistFunc.dBeta(p1, p2, x)
            expected_logpdf = (
                (p1 - 1.0) * math.log(x)
                + (p2 - 1.0) * math.log1p(-x)
                - (math.lgamma(p1) + math.lgamma(p2) - math.lgamma(p1 + p2))
            )
            assert math.isfinite(logpdf)
            assert pdf > 0.0
            ott.assert_almost_equal(pdf, math.exp(logpdf), 1e-15, 0.0)
            ott.assert_almost_equal(logpdf, expected_logpdf, 1e-11, 0.0)
            ott.assert_almost_equal(
                logpdf, ot.DistFunc.logdBeta(p2, p1, 1.0 - x), 1e-13, 0.0
            )

ott.assert_almost_equal(ot.DistFunc.logdBeta(1.0, 1.0, 0.5), 0.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.DistFunc.dBeta(1.0, 1.0, 0.5), 1.0, 1e-15, 0.0)

# Independent references: for integer shapes the CDF is a binomial sum,
# and B(2, 3) = 1 / 12
ott.assert_almost_equal(ot.DistFunc.pBeta(2.0, 3.0, 0.4), 0.5248, 1e-14, 0.0)
ott.assert_almost_equal(ot.DistFunc.pBeta(3.0, 2.0, 0.4), 0.1792, 1e-14, 0.0)
ott.assert_almost_equal(ot.DistFunc.dBeta(2.0, 3.0, 0.4), 1.728, 1e-14, 0.0)
ott.assert_almost_equal(
    ot.DistFunc.logdBeta(2.0, 3.0, 0.4), math.log(1.728), 1e-14, 0.0
)

# Boundary values and invalid parameters
for x in [0.0, 1.0, -0.5, 1.5]:
    assert ot.DistFunc.logdBeta(2.5, 3.5, x) == -math.inf
    assert ot.DistFunc.dBeta(2.5, 3.5, x) == 0.0
for p1, p2 in [(0.0, 1.0), (-1.0, 1.0), (1.0, 0.0), (1.0, -1.0)]:
    with ott.assert_raises(Exception):
        ot.DistFunc.logdBeta(p1, p2, 0.5)
    with ott.assert_raises(Exception):
        ot.DistFunc.dBeta(p1, p2, 0.5)

# rBeta: scalar and vector generations stay in the support
ot.RandomGenerator.SetSeed(0)
for p1 in p1_values:
    for p2 in p2_values:
        for _ in range(5):
            value = ot.DistFunc.rBeta(p1, p2)
            assert 0.0 <= value <= 1.0
        sample = ot.DistFunc.rBeta(p1, p2, 5000)
        assert len(sample) == 5000
        assert min(sample) >= 0.0
        assert max(sample) <= 1.0
        expected_mean = p1 / (p1 + p2)
        variance = p1 * p2 / ((p1 + p2) ** 2 * (p1 + p2 + 1.0))
        standard_error = math.sqrt(variance / len(sample))
        assert abs(sum(sample) / len(sample) - expected_mean) < 6.0 * standard_error

# Quantiles below the smallest normal float must not fail at root finders
tiny = ot.SpecFunc.MinScalar
assert 0.0 <= ot.DistFunc.qBeta(0.5, 2.5, tiny) < tiny
assert 0.0 < ot.DistFunc.qBeta(2.5, 0.5, tiny) < 1.0
assert ot.DistFunc.qBeta(2.5, 0.5, tiny, True) == 1.0

# qBeta rejects out-of-range and nan levels instead of clamping/leaking
for bad_p in [-0.5, 1.5, float("nan")]:
    with ott.assert_raises(Exception):
        ot.DistFunc.qBeta(2.0, 3.0, bad_p)
    with ott.assert_raises(Exception):
        ot.DistFunc.qBeta(2.0, 3.0, bad_p, True)

# Tiny shapes amplify the normalization error in the small-root expansion
tiny_shape = 1.0e-17
level = 0.999999999999996
ott.assert_almost_equal(
    ot.DistFunc.qBeta(tiny_shape, 1.0, level),
    math.exp(math.log(level) / tiny_shape),
    1e-12,
    0.0,
)
level = 0.9999999999999928
ott.assert_almost_equal(
    ot.DistFunc.qBeta(tiny_shape, 1.0, level),
    math.exp(math.log(level) / tiny_shape),
    1e-8,
    0.0,
)

# Equal tiny shapes keep the normalization at the median
ott.assert_almost_equal(ot.DistFunc.qBeta(1.0e-300, 1.0e-300, 0.5), 0.5, 0.0, 1e-12)
ott.assert_almost_equal(
    ot.DistFunc.qBeta(1.0e-300, 1.0e-300, 0.5, True), 0.5, 0.0, 1e-12
)
# A level above the flat central plateau rounds to the upper endpoint.
assert ot.DistFunc.qBeta(1.0e-20, 7.343451690939231e-21, 0.4234135062500669) == 1.0
assert (
    ot.DistFunc.qBeta(1.0e-20, 7.343451690939231e-21, 0.4234135062500669, True)
    == 1.0
)

# Overlapping normalization shapes must complete without recursion.
tinyShapeRoot = ot.DistFunc.qBeta(0.02, 1.0e-310, 1.0e-310)
assert math.isfinite(tinyShapeRoot) and 0.0 < tinyShapeRoot < 1.0
swappedTinyRoot = ot.DistFunc.qBeta(1.0e-310, 0.02, 0.02, True)
assert swappedTinyRoot == 0.0
# Subnormal shape ratio must keep its multiplication residual.
assert (
    ot.DistFunc.qBeta(1.0e-308, 5.022196551063736e-309, 0.33431838905796435)
    == 1.0
)

# The small-root expansion and relative bisection agree across the handoff.
handoffRootFirst = ot.DistFunc.qBeta(0.5, 2.0, 2.2351741790770548e-08)
handoffRootSecond = ot.DistFunc.qBeta(0.5, 2.0, 2.2351741790770551e-08)
assert handoffRootSecond >= handoffRootFirst
ott.assert_almost_equal(handoffRootFirst, 2.2204460492501275e-16, 1e-14, 0.0)

# A tiny shape shift keeps relative accuracy without subtracting inverse powers.
ott.assert_almost_equal(
    ot.DistFunc.qBeta(1.0e-30, 0.5, 5.0e-29, True),
    7.714999391855714e-22,
    1e-12,
    0.0,
)
# The double-double small-root estimate stays monotone at the handoff to the
# bisection path for a small first shape.
tinyShiftFirst = ot.DistFunc.qBeta(0.02, 2.0, 0.49605402318026559)
tinyShiftSecond = ot.DistFunc.qBeta(0.02, 2.0, 0.49605402318026565)
assert tinyShiftSecond >= tinyShiftFirst
ott.assert_almost_equal(tinyShiftFirst, 2.2204460492503e-16, 1e-11, 0.0)
ott.assert_almost_equal(tinyShiftSecond, 2.2204460492503e-16, 1e-11, 0.0)
# Adjacent probabilities straddle the expansion acceptance cutoff.
smallFirst = ot.DistFunc.qBeta(0.0001, 3.0, 0.9982107842032246)
smallSecond = ot.DistFunc.qBeta(0.0001, 3.0, 0.9982107842032247)
assert smallSecond >= smallFirst
ott.assert_almost_equal(smallFirst, 3.725290326212318e-9, 1e-12, 0.0)
ott.assert_almost_equal(smallSecond, 3.725290326216462e-9, 1e-12, 0.0)
