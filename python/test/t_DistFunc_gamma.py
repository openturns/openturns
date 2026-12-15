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

# qGamma rejects out-of-range and nan levels instead of extrapolating
for bad_p in [-0.5, 1.5, float("nan")]:
    with ott.assert_raises(Exception):
        ot.DistFunc.qGamma(2.0, bad_p)
    with ott.assert_raises(Exception):
        ot.DistFunc.qGamma(2.0, bad_p, True)
