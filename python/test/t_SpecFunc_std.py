#!/usr/bin/env python

import ctypes
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

for lx in range(10):
    ott.assert_almost_equal(ot.SpecFunc.Log2(2**lx), lx, 1e-15, 0.0)

for lx in range(10):
    ott.assert_almost_equal(ot.SpecFunc.BitCount(2**lx - 1), lx, 0.0, 0.0)

for x, expected in [
    (0, 1),
    (1, 1),
    (2, 2),
    (3, 4),
    (4, 4),
    (10, 16),
    (100, 128),
    (1000, 1024),
]:
    ott.assert_almost_equal(ot.SpecFunc.NextPowerOfTwo(x), expected, 0.0, 0.0)

for x in [-2.0, -1.0, 0.0, 1.0, 2.0]:
    for n in [0, 1, 2]:
        ott.assert_almost_equal(ot.SpecFunc.IPow(x, n), x**n, 1e-15, 0.0)

# Integer power saturates at the largest unsigned integer instead of wrapping
# around: the result is used as an iteration budget (issue #3488).
# UnsignedInteger is unsigned long: 64 bits on Linux and macOS, 32 bits on
# Windows and mingw, so the largest value is platform dependent
max_unsigned = 2 ** (8 * ctypes.sizeof(ctypes.c_ulong)) - 1
assert ot.SpecFunc.IPow(10000, 4) == min(10**16, max_unsigned)
assert ot.SpecFunc.IPow(2, 31) == min(2**31, max_unsigned)
assert ot.SpecFunc.IPow(3, 20) == min(3**20, max_unsigned)
for m, n in [(10000, 4), (2, 63), (2, 64), (2, 65), (3, 40), (10, 9)]:
    exact_power = m**n
    assert ot.SpecFunc.IPow(m, n) == (exact_power if exact_power <= max_unsigned else max_unsigned)
assert ot.SpecFunc.IPow(10000, 5) == max_unsigned
assert ot.SpecFunc.IPow(10000, 6) == max_unsigned
assert ot.SpecFunc.IPow(2, 200) == max_unsigned
assert ot.SpecFunc.IPow(1, 1000) == 1
assert ot.SpecFunc.IPow(0, 0) == 1
assert ot.SpecFunc.IPow(0, 5) == 0

for x, n, expected in [
    (-4.0, 1, -4.0),
    (4.0, 1, 4.0),
    (4.0, 2, 2.0),
    (9.0, 1, 9.0),
    (9.0, 2, 3.0),
]:
    ott.assert_almost_equal(ot.SpecFunc.IRoot(x, n), expected, 1e-15, 0.0)

ott.assert_almost_equal(
    ot.SpecFunc.RegularizedIncompleteBeta(2.0, 0.0, 0.95), 0.0, 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.RegularizedIncompleteBeta(0.0, 1.0, 0.95), 1.0, 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.RegularizedIncompleteBeta(2.0, 0.0, 0.95, True), 1.0, 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.RegularizedIncompleteBeta(0.0, 1.0, 0.95, True), 0.0, 1e-15, 0.0
)

x = [1.0, 2.0**53, -(2.0**53)]
s2 = ot.SpecFunc.AccurateSum(x)
assert s2 == 1.0, "accurate sum(x) not 1"

# LogSumExp: two-argument and collection overloads
ott.assert_almost_equal(
    ot.SpecFunc.LogSumExp(math.log(2.0), math.log(3.0)), math.log(5.0), 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.LogSumExp([math.log(2.0), math.log(3.0)]), math.log(5.0), 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.LogSumExp([1000.0, 1001.0]),
    1001.0 + math.log1p(math.exp(-1.0)),
    1e-15,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogSumExp([1000.0, 1001.0, 999.0]),
    1001.0 + math.log(1.0 + math.exp(-1.0) + math.exp(-2.0)),
    1e-15,
    0.0,
)
# Kahan compensation keeps the error at one ulp for many nearly equal terms
log_values = [0.0] + [-1.0e-12] * 999
ott.assert_almost_equal(
    ot.SpecFunc.LogSumExp(log_values),
    math.log(1.0 + 999.0 * math.exp(-1.0e-12)),
    1e-15,
    0.0,
)
assert ot.SpecFunc.LogSumExp(-math.inf, -math.inf) == -math.inf
assert ot.SpecFunc.LogSumExp(-math.inf, 1.0) == 1.0
assert ot.SpecFunc.LogSumExp(1.0, -math.inf) == 1.0
assert ot.SpecFunc.LogSumExp(math.inf, 1.0) == math.inf
assert ot.SpecFunc.LogSumExp([-math.inf, -math.inf]) == -math.inf
assert ot.SpecFunc.LogSumExp([math.inf, 1.0]) == math.inf
assert ot.SpecFunc.LogSumExp([]) == -math.inf
assert math.isnan(ot.SpecFunc.LogSumExp(math.nan, 1.0))
assert math.isnan(ot.SpecFunc.LogSumExp([1.0, math.nan]))

# Clip01
assert ot.SpecFunc.Clip01(0.2) == 0.2
assert ot.SpecFunc.Clip01(0.2, True) == 0.8
assert ot.SpecFunc.Clip01(-5.0) == 0.0
assert ot.SpecFunc.Clip01(5.0) == 1.0
assert ot.SpecFunc.Clip01(-5.0, True) == 1.0
assert ot.SpecFunc.Clip01(5.0, True) == 0.0

# Clip
assert ot.SpecFunc.Clip(1.7, 1.5, 2.3) == 1.7
assert ot.SpecFunc.Clip(1.2, 1.5, 2.3) == 1.5
assert ot.SpecFunc.Clip(2.6, 1.5, 2.3) == 2.3

# HasNaN: point and sample overloads; infinities are not NaN
assert not ot.SpecFunc.HasNaN([])
assert not ot.SpecFunc.HasNaN([1.0, -2.5])
assert ot.SpecFunc.HasNaN([1.0, math.nan])
assert ot.SpecFunc.HasNaN(ot.Point([math.nan]))
assert not ot.SpecFunc.HasNaN([math.inf, -math.inf])
assert not ot.SpecFunc.HasNaN(ot.Sample())
assert not ot.SpecFunc.HasNaN([[1.0, 2.0], [3.0, 4.0]])
assert ot.SpecFunc.HasNaN([[1.0, 2.0], [3.0, math.nan]])
assert not ot.SpecFunc.HasNaN(ot.Sample([[math.inf], [1.0]]))

# BesselInu/logBesselInu
# Reference values from Maple
# Check all the evaluation paths
params = [
    [1500.0, 2.5, 1495.4224506065839550, 2.8426174170203945360e649, 1e-15, None],
    [2000.0, 3.5, 1995.2776094874001304, 3.4518798080622279823e866, 1e-15, None],
    [35.0, 14.5, 29.303622290454120552, 5.3260036596760458083e12, 1e-15, 1e-14],
    [60.0, 16.5, 54.762680869475176692, 6.0691813672397311592e23, 1e-15, 1e-14],
    [275.0, 160.5, 225.57392772376926644, 9.2365986216876391890e97, 1e-15, 1e-13],
    [5.0, 300.5, -1142.3928958923650425, 7.3294122292332096791e-497, 1e-15, None],
    [85.0, 160.5, -45.398843277559942573, 1.9210243940397574031e-20, 1e-15, 1e-14],
    [5.0, 57.5, -125.63045577010892469, 2.7503394613839650378e-55, 1e-15, 1e-13],
    [40.0, 19.5, 32.520156685324717256, 1.3283869457280616997e14, 1e-15, 1e-14],
    [5.0, 21.5, -26.943567676609168226, 1.9886448747677890673e-12, 1e-15, 1e-14],
    [20.0, 12.5, 13.711695522233587559, 9.0139200731704084287e5, 1e-15, 1e-14],
    [5.0, 13.5, -11.067600244195792337, 1.5609977821969966950e-5, 1e-15, 1e-14],
    [15.0, 12.5, 7.6416656645837741856, 2083.2108588531338025, 1e-15, 1e-14],
]

for x, nu, logref, ref, epslog, eps in params:
    logy = ot.SpecFunc.LogBesselInu(x, nu)
    ott.assert_almost_equal(logy, logref, epslog, 0.0)
    if eps is not None:
        y = ot.SpecFunc.BesselInu(x, nu)
        ott.assert_almost_equal(y, ref, eps, 0.0)

# Test BesselInu with integer nu and negative x
y = ot.SpecFunc.BesselInu(-2.5, 2.0)
ref = 1.2764661478191642825
eps = 1e-15
ott.assert_almost_equal(y, ref, eps, 0.0)
y = ot.SpecFunc.BesselInu(-2.5, 3.0)
ref = -0.47437040877803558955
eps = 1e-15
ott.assert_almost_equal(y, ref, eps, 0.0)

# Test BesselJ/BesselJDerivative
# Reference values from scipy
for nu, x, ref, refprime in [
    [0.5, 3.0, 0.06500818287737592, -0.4668835179408628],
    [1.5, 10.0, 0.19798249275589247, -0.16696110966843367],
    [2.0, 5.0, 0.04656511627775229, -0.34620518410256607],
    [0.0, 1.0, 0.7651976865579666, -0.44005058574493355],
    [2.5, 0.5, 0.009236407819379731, 0.045519660528752726],
    [10.5, 25.0, -0.14462968429758666, 0.08015496250377363],
]:
    y = ot.SpecFunc.BesselJ(nu, x)
    ott.assert_almost_equal(y, ref, 1e-14, 0.0)
    yp = ot.SpecFunc.BesselJDerivative(nu, x)
    ott.assert_almost_equal(yp, refprime, 1e-14, 0.0)

# Integer reflections: J_2(-5) == J_2(5), J_{-3}(4) == -J_3(4)
y = ot.SpecFunc.BesselJ(2.0, -5.0)
ott.assert_almost_equal(y, 0.04656511627775229, 1e-14, 0.0)
y = ot.SpecFunc.BesselJ(-3.0, 4.0)
ott.assert_almost_equal(y, -0.43017147387562193, 1e-14, 0.0)
yp = ot.SpecFunc.BesselJDerivative(2.0, -5.0)
ott.assert_almost_equal(yp, 0.34620518410256607, 1e-14, 0.0)

# Non-finite inputs must throw instead of hanging in boost
for bad_nu, bad_x in [
    (float("inf"), 1.0),
    (float("nan"), 1.0),
    (0.0, float("inf")),
    (0.0, float("nan")),
]:
    with ott.assert_raises(TypeError):
        ot.SpecFunc.BesselJ(bad_nu, bad_x)
    with ott.assert_raises(TypeError):
        ot.SpecFunc.BesselJDerivative(bad_nu, bad_x)

# Noninteger order with negative argument has no real value and must throw;
# huge integer orders overflow UnsignedInteger and must throw
for bad_nu, bad_x in [
    (0.5, -1.0),
    (2.5, -0.5),
]:
    with ott.assert_raises(TypeError):
        ot.SpecFunc.BesselJ(bad_nu, bad_x)
    with ott.assert_raises(TypeError):
        ot.SpecFunc.BesselJDerivative(bad_nu, bad_x)
# LogHyperGeom_1_1
# Reference values from mpmath (50 digits)
params = [
    [0.5, 1.5, 1.0, 0.38025105262664983, 1e-12],
    [0.5, 1.5, 10.0, 7.0632454586326093, 1e-12],
    [0.5, 1.5, -7.5, -1.1283412648628479, 1e-12],
    [2.0, 3.0, 5.0, 3.8622487864048326, 1e-12],
    [2.0, 3.0, -30.0, -6.1092475827672663, 1e-12],
    [0.5, 1.5, 100.0, 94.706746732979597, 1e-10],
    [1.5, 0.5, 20.0, 23.713572066704308, 1e-10],
    [0.5, 1.5, -1000.0, -3.5746598771263137, 1e-10],
]
for p1, q1, x, logref, eps in params:
    logy = ot.SpecFunc.LogHyperGeom_1_1(p1, q1, x)
    ott.assert_almost_equal(logy, logref, eps, 0.0)

# Extended range: the logarithm stays finite far beyond the double range
# (log of the largest double is about 709.78)
logy = ot.SpecFunc.LogHyperGeom_1_1(0.5, 1.5, 1000.0)
assert math.isfinite(logy) and logy > 709.78
ott.assert_almost_equal(logy, 992.39959816700513, 1e-10, 0.0)

# Degenerate cases
ott.assert_almost_equal(ot.SpecFunc.LogHyperGeom_1_1(0.5, 1.5, 0.0), 0.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.LogHyperGeom_1_1(2.0, 2.0, 3.0), 3.0, 1e-15, 0.0)

# Nonpositive 1F1 has no real logarithm and must throw (here the
# fallback series itself does not converge within the iteration cap)
with ott.assert_raises(Exception):
    ot.SpecFunc.LogHyperGeom_1_1(-0.5, 1.0, 1000.0)

# Lauricella F_A
# In one dimension F_A reduces to the Gauss hypergeometric function 2F1
for x in [0.2, 0.5, 0.8]:
    value = ot.SpecFunc.LauricellaF_A(1.5, [2.0], [3.0], [x])
    expected = ot.SpecFunc.HyperGeom_2_1(1.5, 2.0, 3.0, x)
    ott.assert_almost_equal(value, expected, 1e-12, 0.0)
# A vanishing first parameter gives F_A = 1
ott.assert_almost_equal(
    ot.SpecFunc.LauricellaF_A(0.0, [2.0, 3.0], [4.0, 5.0], [0.2, 0.1]),
    1.0,
    1e-15,
    0.0,
)
# A vanishing variable reduces to the one-dimensional function
ott.assert_almost_equal(
    ot.SpecFunc.LauricellaF_A(1.5, [2.0, 3.0], [2.5, 4.0], [0.5, 0.0]),
    ot.SpecFunc.HyperGeom_2_1(1.5, 2.0, 2.5, 0.5),
    1e-12,
    0.0,
)
# Reference values from mpmath (50 digits)
lauricella_params = [
    [0.5, [1.5, 2.5], [2.0, 3.0], [0.2, 0.1], 1.1440685953643620],
    [-2.5, [1.5, 2.5], [2.0, 3.0], [0.3, -0.2], 0.87335183445907323],
    [2.5, [0.5, 1.5], [3.0, 4.0], [0.1, 0.2], 1.2873765836948652],
]
for a, b, c, x, ref in lauricella_params:
    value = ot.SpecFunc.LauricellaF_A(a, b, c, x)
    ott.assert_almost_equal(value, ref, 1e-12, 0.0)

# LogLauricellaF_A returns the logarithm, the sign and a cancellation guess
available, logValue, cancellation, sign = ot.SpecFunc.LogLauricellaF_A(
    1.5, [2.0], [3.0], [0.5]
)
assert available
ott.assert_almost_equal(
    sign * math.exp(logValue),
    ot.SpecFunc.LauricellaF_A(1.5, [2.0], [3.0], [0.5]),
    1e-12,
    0.0,
)
assert cancellation > 0.0
# A negative value is reported through the sign
available, logValue, cancellation, sign = ot.SpecFunc.LogLauricellaF_A(
    -1.0, [3.0], [1.0], [0.5]
)
assert available
ott.assert_almost_equal(sign, -1.0, 0.0, 0.0)
ott.assert_almost_equal(sign * math.exp(logValue), -0.5, 1e-15, 0.0)
assert cancellation > 1.0
# Rejected domains are reported through the returned flag
for b, c, x in [
    ([2.0], [0.0], [0.2]),
    ([2.0], [3.0], [float("nan")]),
    ([2.0, 3.0], [4.0, 5.0], [0.6, 0.5]),
]:
    assert not ot.SpecFunc.LogLauricellaF_A(1.5, b, c, x)[0]
with ott.assert_raises(TypeError):
    ot.SpecFunc.LogLauricellaF_A(1.5, [2.0, 3.0], [4.0], [0.2, 0.1])

# The series remains accurate close to its convergence radius, where the
# terms decay slowly
ott.assert_almost_equal(
    ot.SpecFunc.LauricellaF_A(1.5, [2.0], [3.0], [0.87]),
    ot.SpecFunc.HyperGeom_2_1(1.5, 2.0, 3.0, 0.87),
    1e-12,
    0.0,
)
# Closer to the radius, where hundreds of terms are needed, the result
# remains accurate.
ott.assert_almost_equal(
    ot.SpecFunc.LauricellaF_A(-0.5, [2.0], [3.0], [0.975]),
    ot.SpecFunc.HyperGeom_2_1(-0.5, 2.0, 3.0, 0.975),
    1e-11,
    0.0,
)

# Mismatched dimensions are a usage error
with ott.assert_raises(TypeError):
    ot.SpecFunc.LauricellaF_A(1.5, [2.0, 3.0], [4.0], [0.2, 0.1])

# Degenerate inputs and rejected domains return NaN
assert ot.SpecFunc.LauricellaF_A(1.5, [], [], []) == 1.0
for b, c, x in [
    ([2.0], [0.0], [0.2]),
    ([2.0], [3.0], [float("nan")]),
    ([2.0], [3.0], [float("inf")]),
    ([2.0, 3.0], [4.0, 5.0], [0.6, 0.5]),
]:
    assert math.isnan(ot.SpecFunc.LauricellaF_A(1.5, b, c, x))

# A tolerance outside (0, 1), including NaN, is rejected
lauricellaTolerance = ot.ResourceMap.GetAsScalar("SpecFunc-LauricellaTolerance")
try:
    for tolerance in [0.0, -1.0, 1.0, 2.0, float("nan")]:
        ot.ResourceMap.SetAsScalar("SpecFunc-LauricellaTolerance", tolerance)
        with ott.assert_raises(Exception):
            ot.SpecFunc.LauricellaF_A(1.5, [2.0], [3.0], [0.5])
finally:
    ot.ResourceMap.SetAsScalar("SpecFunc-LauricellaTolerance", lauricellaTolerance)

# Coverage for SpecFunc incomplete/dawson/faddeeva paths
ott.assert_almost_equal(
    ot.SpecFunc.IncompleteBeta(2.0, 3.0, 0.5),
    ot.SpecFunc.RegularizedIncompleteBeta(2.0, 3.0, 0.5) * ot.SpecFunc.Beta(2.0, 3.0),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.IncompleteGamma(2.0, 1.0),
    ot.SpecFunc.RegularizedIncompleteGamma(2.0, 1.0) * ot.SpecFunc.Gamma(2.0),
    1e-12,
    0.0,
)
assert ot.SpecFunc.IncompleteGammaInverse(2.0, 1.0) > 0.0
assert ot.SpecFunc.IncompleteBetaInverse(2.0, 3.0, 1.0) > 0.0
assert ot.SpecFunc.Dawson(0.5) > 0.0
assert ot.SpecFunc.Dawson(1.0 + 2.0j) != 0j
assert ot.SpecFunc.Faddeeva(1.0 + 0.0j) != 0j
assert ot.SpecFunc.FaddeevaIm(1.0) != 0.0
assert ot.SpecFunc.Ei(1.0) > 0.0
assert abs(ot.SpecFunc.LogGamma1p(0.1)) >= 0.0
assert math.isfinite(ot.SpecFunc.LogBesselK(0.0, 1.0))
assert math.isfinite(ot.SpecFunc.LogBesselK(1.5, 1.0))
assert math.isfinite(ot.SpecFunc.LogGamma(100.0))
assert math.isfinite(ot.SpecFunc.IGamma1pm1(0.2))
# Floating-point limits used below, no hardcoded extremal literals
maxScalar = ot.SpecFunc.MaxScalar
minDenormal = ot.SpecFunc.MinScalar * ot.SpecFunc.ScalarEpsilon
assert minDenormal == 5e-324
# IGamma1pm1(a) = 1/Gamma(1+a) - 1: shift recurrences and extreme values
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(1.0), 0.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(2.0), -0.5, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(3.0), -5.0 / 6.0, 1e-15, 0.0)
ott.assert_almost_equal(
    ot.SpecFunc.IGamma1pm1(-0.75), 1.0 / math.gamma(0.25) - 1.0, 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.IGamma1pm1(-1.5), 1.0 / math.gamma(-0.5) - 1.0, 1e-15, 0.0
)
# negative integers are poles of Gamma: 1/Gamma is 0 by continuity
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(-3.0), -1.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(-21.0), -1.0, 1e-15, 0.0)
# large positive a: 1/Gamma(1+a) underflows, no stack overflow
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(25.0), -1.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(1.0e10), -1.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(maxScalar), -1.0, 1e-15, 0.0)
# large negative a: no stack overflow
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(-1.0e10), -1.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IGamma1pm1(-maxScalar), -1.0, 1e-15, 0.0)
ott.assert_almost_equal(
    ot.SpecFunc.IGamma1pm1(-21.5), 1.0 / math.gamma(-20.5) - 1.0, 1e-12, 0.0
)
# large arguments must not silently underflow via 2*pi*x overflow
ott.assert_almost_equal(ot.SpecFunc.BesselI0(maxScalar), ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.BesselI0(-maxScalar), ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.BesselI1(maxScalar), ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.BesselI1(-maxScalar), -ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.LogBesselI0(maxScalar), maxScalar, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.LogBesselI1(maxScalar), maxScalar, 1e-12, 0.0)
# ErfInverse hits the branches at +-1 and the linear regime for tiny x
ott.assert_almost_equal(ot.SpecFunc.ErfInverse(1.0), ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.ErfInverse(-1.0), -ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.ErfInverse(0.0), 0.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.ErfInverse(1.0e-300), 0.5 * math.sqrt(math.pi) * 1.0e-300, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.ErfInverse(-1.0e-16), 0.5 * math.sqrt(math.pi) * -1.0e-16, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.ErfInverse(0.5), 0.4769362762044699, 1e-15, 0.0)
# IncompleteBeta with denormal b: Reg underflows to 0 while Beta overflows
ott.assert_almost_equal(ot.SpecFunc.IncompleteBeta(2.0, minDenormal, 0.5), 0.1931471805599453, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IncompleteBeta(2.0, 1e-310, 0.5), 0.1931471805599453, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IncompleteBeta(2.0, minDenormal, 0.0), 0.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IncompleteBeta(2.0, minDenormal, 1.0, True), 0.0, 1e-15, 0.0)
# IncompleteBeta with overflowing Beta at x=0.9: direct tail, not inf-inf=nan
ott.assert_almost_equal(
    ot.SpecFunc.IncompleteBeta(2.0, 1e-310, 0.9), 1.402585092994046, 1e-12, 0.0
)
# DiGammaInv overflows like exp for large a, underflows like -1/a for tiny a
ott.assert_almost_equal(ot.SpecFunc.DiGammaInv(1.0e10), ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.DiGammaInv(800.0), ot.SpecFunc.Infinity, 1e-15, 0.0)
assert math.isfinite(ot.SpecFunc.DiGammaInv(709.0))
ott.assert_almost_equal(ot.SpecFunc.DiGammaInv(-maxScalar), 1.0 / maxScalar, 1e-15, 0.0)
# HyperGeom_2_2 MPFR loop used += instead of *= (wrong values, hangs)
ott.assert_almost_equal(ot.SpecFunc.HyperGeom_2_2(1.0, 1.0, 2.0, 2.0, 0.0), 1.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.HyperGeom_2_2(1.0, 1.0, 2.0, 2.0, 0.5), 1.1403028410431721, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.HyperGeom_2_2(1.0, 1.0, 2.0, 2.0, minDenormal), 1.0, 1e-15, 0.0)
# Negative parameters: the log-domain fallback must track factor signs
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_2_2(-0.5, 1.0, 2.0, 2.0, 0.5), 0.9356782323818729, 1e-12, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_2_2(1.0, 1.0, -0.5, 2.0, 0.5), 0.06824862749324608, 1e-12, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_2_2(-1.0, 1.0, 2.0, 2.0, 0.5), 0.875, 1e-15, 0.0
)
# Non-positive integer q is a pole of the series
with ott.assert_raises(TypeError):
    ot.SpecFunc.HyperGeom_2_2(1.0, 1.0, 0.0, 2.0, 0.5)
with ott.assert_raises(TypeError):
    ot.SpecFunc.HyperGeom_2_2(1.0, 1.0, 2.0, -1.0, 0.5)
ott.assert_almost_equal(ot.SpecFunc.HyperGeom_2_1(1.0, 1.0, 2.0, 0.5), 1.3862943611198906, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.HyperGeom_1_1(1.0, 2.0, 100.0), 2.6881171418161352e41, 1e-12, 0.0)
# HyperGeom_2_2 / 2_1 / 1_1 against independent references (mpmath),
# covering negative and larger arguments and unequal parameters; these
# must hold in both MPFR/MPC and scalar fallback builds
for args, ref in [
    ((1.0, 1.0, 2.0, 2.0, -0.5), 0.88768415823549673),
    ((2.0, 3.0, 4.0, 5.0, -1.5), 0.65833833523626387),
    ((0.5, 1.5, 2.5, 3.5, 2.0), 1.22451125635666),
    ((0.7, 1.3, 2.1, 3.4, 0.8), 1.1150405923478691),
    ((0.3, 2.7, 1.9, 4.1, 3.0), 1.5760484099962956),
    ((-0.5, 2.5, 3.5, 1.5, -0.3), 1.0698183520372039),
]:
    ott.assert_almost_equal(ot.SpecFunc.HyperGeom_2_2(*args), ref, 1e-12, 0.0)
for args, ref in [
    ((1.5, 2.0, 3.0, 0.5), 1.9411254969542812),
    ((0.5, 0.5, 1.0, 0.5), 1.1803405990160962),
    ((2.5, 1.5, 4.5, -0.5), 0.7015906407732086),
    ((0.7, 1.3, 2.9, 0.3), 1.1115360872756873),
]:
    ott.assert_almost_equal(ot.SpecFunc.HyperGeom_2_1(*args), ref, 1e-12, 0.0)
for args, ref in [
    ((0.7, 2.3, -3.0), 0.50750140778912976),
    ((2.5, 3.7, 1.3), 2.4982200761867162),
    ((-2.0, 5.0, 4.0), -0.066666666666666667),
    ((0.5, 1.5, -10.0), 0.28024739050664274),
    ((3.5, 1.2, 0.7), 5.2861981176680793),
]:
    ott.assert_almost_equal(ot.SpecFunc.HyperGeom_1_1(*args), ref, 1e-12, 0.0)
for args, ref in [
    ((0.5, 1.5, 1.0 + 2.0j), (0.78203367006893339, 0.88787008674154671)),
    ((1.0, 2.0, -3.0 + 0.5j), (0.31144408724454597, 0.043950950518161845)),
    ((2.5, 3.5, 0.3 - 1.2j), (0.77123013928103784, -0.92380918955335175)),
]:
    value = ot.SpecFunc.HyperGeom_1_1(*args)
    ott.assert_almost_equal(value.real, ref[0], 1e-12, 0.0)
    ott.assert_almost_equal(value.imag, ref[1], 1e-12, 0.0)
# A series that reaches the iteration cap throws instead of returning
# a silently truncated sum
maximumIteration = ot.ResourceMap.GetAsUnsignedInteger("SpecFunc-MaximumIteration")
try:
    ot.ResourceMap.SetAsUnsignedInteger("SpecFunc-MaximumIteration", 2)
    with ott.assert_raises(Exception):
        ot.SpecFunc.HyperGeom_2_2(1.0, 1.0, 2.0, 2.0, 0.5)
    with ott.assert_raises(Exception):
        ot.SpecFunc.HyperGeom_2_1(1.0, 1.0, 2.0, 0.5)
    with ott.assert_raises(Exception):
        ot.SpecFunc.HyperGeom_1_1(1.0, 2.0, 100.0)
finally:
    ot.ResourceMap.SetAsUnsignedInteger("SpecFunc-MaximumIteration", maximumIteration)
# LogBeta/Beta for huge parameters: a + b and first**2 overflow
ott.assert_almost_equal(ot.SpecFunc.LogBeta(1e308, 1e308), -1.3862943611198906e308, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.LogBeta(maxScalar, maxScalar), -ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.Beta(maxScalar, maxScalar), 0.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.LogBeta(1.0, maxScalar), -709.782712893384, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.Beta(1.0, maxScalar), 1.0 / maxScalar, 1e-12, 0.0)
assert ot.SpecFunc.LogBeta(1e306, maxScalar) < 0.0
assert math.isfinite(ot.SpecFunc.LogBeta(1e306, maxScalar))
# Debye for huge x: exp(-x) underflows while x**(n+1) overflows
ott.assert_almost_equal(ot.SpecFunc.Debye(maxScalar, 1), (math.pi**2 / 6.0) / maxScalar, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.Debye(1e10, 1), 1.6449340668482263e-10, 1e-12, 0.0)
ott.assert_almost_equal(ot.SpecFunc.Debye(maxScalar, 20), 0.0, 1e-15, 0.0)
# IncompleteGamma for huge a: regularized value underflows, Gamma overflows
ott.assert_almost_equal(ot.SpecFunc.IncompleteGamma(1e10, 1.0), 3.678794411714423e-11, 1e-9, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IncompleteGamma(1e10, 1.0, True), ot.SpecFunc.Infinity, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.IncompleteGamma(1e10, maxScalar, True), 0.0, 1e-15, 0.0)
# IncompleteGamma upper tail just above a (two-term asymptotic was 69% off)
ott.assert_almost_equal(
    ot.SpecFunc.IncompleteGamma(172.0, 200.0, True),
    2.479851730704798e307,
    1e-12,
    0.0,
)
# IncompleteGamma lower tail overflowing Gamma(a): +inf, not an exception
ott.assert_almost_equal(
    ot.SpecFunc.IncompleteGamma(172.0, 1000.0), ot.SpecFunc.Infinity, 1e-15, 0.0
)

# A series stopped at its degree limit without convergence must not be
# reported as a valid value: the caller has to use its fallback.
lauricellaMaximumDegree = ot.ResourceMap.GetAsUnsignedInteger(
    "SpecFunc-LauricellaMaximumDegree"
)
try:
    ot.ResourceMap.SetAsUnsignedInteger("SpecFunc-LauricellaMaximumDegree", 64)
    lauricella_args = (0.5, [1.0] * 8, [2.0] * 8, [0.99] + [0.0] * 7)
    assert math.isnan(ot.SpecFunc.LauricellaF_A(*lauricella_args))
    assert not ot.SpecFunc.LogLauricellaF_A(*lauricella_args)[0]
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "SpecFunc-LauricellaMaximumDegree", lauricellaMaximumDegree
    )
