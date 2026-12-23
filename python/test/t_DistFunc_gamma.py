#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Gamma related functions
# pGamma
kMin = 0.2
kMax = 5.0
nK = 5
xMin = 0.1
xMax = 0.9
nX = 5
for i1 in range(nK):
    k = kMin + (kMax - kMin) * i1 / (nK - 1)
    for iX in range(nX):
        x = xMin + (xMax - xMin) * iX / (nX - 1)
        print(
            "pGamma(",
            k,
            ",  %.12g" % x,
            ")=%.6g" % ot.DistFunc.pGamma(k, x),
            ", complementary=%.6g" % ot.DistFunc.pGamma(k, x, True),
        )
# qGamma
kMin = 0.2
kMax = 5.0
nK = 5
qMin = 0.1
qMax = 0.9
nQ = 5
for i1 in range(nK):
    k = kMin + (kMax - kMin) * i1 / (nK - 1)
    for iQ in range(nQ):
        q = qMin + (qMax - qMin) * iQ / (nQ - 1)
        print(
            "qGamma(",
            k,
            ",  %.12g" % q,
            ")=%.6g" % ot.DistFunc.qGamma(k, q),
            ", complementary=%.6g" % ot.DistFunc.qGamma(k, q, True),
        )
# qChiSquare
nuMin = 0.5
nuMax = 5.0
nNu = 5
qMin = 0.1
qMax = 0.9
nQ = 5
for i1 in range(nNu):
    nu = nuMin + (nuMax - nuMin) * i1 / (nNu - 1)
    for iQ in range(nQ):
        q = qMin + (qMax - qMin) * iQ / (nQ - 1)
        print(
            "qChiSquare(",
            nu,
            ",  %.12g" % q,
            ")=%.6g" % ot.DistFunc.qChiSquare(nu, q),
            ", complementary=%.6g" % ot.DistFunc.qChiSquare(nu, q, True),
        )
# qChi
nuMin = 0.5
nuMax = 5.0
nNu = 5
qMin = 0.1
qMax = 0.9
nQ = 5
for i1 in range(nNu):
    nu = nuMin + (nuMax - nuMin) * i1 / (nNu - 1)
    for iQ in range(nQ):
        q = qMin + (qMax - qMin) * iQ / (nQ - 1)
        print(
            "qChi(",
            nu,
            ",  %.12g" % q,
            ")=%.6g" % ot.DistFunc.qChi(nu, q),
            ", complementary=%.6g" % ot.DistFunc.qChi(nu, q, True),
        )
# rGamma
kMin = 0.2
kMax = 5.0
nK = 5
nR = 5
for i1 in range(nK):
    k = kMin + (kMax - kMin) * i1 / (nK - 1)
    for iR in range(nR):
        print("rGamma(", k, ")=%.6g" % ot.DistFunc.rGamma(k))

# Quantiles below the smallest normal float must not fail at root finders
tiny = ot.SpecFunc.MinScalar
assert 0.0 <= ot.DistFunc.qGamma(0.5, tiny) < tiny
assert 0.0 < ot.DistFunc.qGamma(1.0, tiny)
assert ot.DistFunc.qGamma(2.0, tiny) > tiny

# qGamma rejects out-of-range and nan levels instead of extrapolating
for bad_p in [-0.5, 1.5, float("nan")]:
    with ott.assert_raises(Exception):
        ot.DistFunc.qGamma(2.0, bad_p)
    with ott.assert_raises(Exception):
        ot.DistFunc.qGamma(2.0, bad_p, True)

# qGamma(1, p) at the smallest normal level: its root is p itself, but
# Boost 1.93 halley_iterate throws there instead of returning it
q = ot.DistFunc.qGamma(1.0, ot.SpecFunc.MinScalar)
assert 0.0 <= q <= 2.0 * ot.SpecFunc.MinScalar
ott.assert_almost_equal(
    ot.DistFunc.qGamma(1.0, ot.SpecFunc.MinScalar * (1.0 + 1e-9)),
    ot.SpecFunc.MinScalar * (1.0 + 1e-9),
    1e-6,
    0.0,
)
assert ot.Gamma(1.0, 1.0).computeQuantile(ot.SpecFunc.MinScalar)[0] >= 0.0

# Tiny shapes retain logGamma(1 + a) in the small-root normalization
ott.assert_almost_equal(
    ot.DistFunc.qGamma(1.0e-17, 0.9999999999999928),
    2.2023776545e-314,
    1e-8,
    0.0,
)

# Small shapes near one reject the inaccurate small-root expansion
ott.assert_almost_equal(
    ot.DistFunc.qGamma(1.0e-16, 1.0 - ot.SpecFunc.ScalarEpsilon),
    0.064976775206971,
    1e-10,
    0.0,
)
