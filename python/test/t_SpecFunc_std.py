#!/usr/bin/env python

import math
import struct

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
max_unsigned = 2 ** (8 * struct.calcsize("L")) - 1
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

# A near-pole parameter difference keeps the finite algebraic residue.
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(2.0, 1.0e-20, -100.0),
    0.00021277193389970058,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(2.0, 1.0e-20, -100.0),
    -8.4552896987640550319,
    1e-12,
    0.0,
)
# The Kummer parameter q - p must keep its exact low-order part: rounding
# 1e-16 - 2 to -2 would select the terminating polynomial branch.
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(2.0, 1.0e-16, -49.0),
    0.013023854613879953,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(2.0, 1.0e-16, complex(-49.0, 0.0)),
    0.013023854613879953 + 0.0j,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(2.0, 1.0e-16, -49.0),
    -4.340972632723451451,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(2.0, 1.0e-16, complex(-49.0, 0.0)),
    complex(-4.340972632723451451, 0.0),
    1e-12,
    0.0,
)
# Degenerate cases
ott.assert_almost_equal(ot.SpecFunc.LogHyperGeom_1_1(0.5, 1.5, 0.0), 0.0, 1e-15, 0.0)
ott.assert_almost_equal(ot.SpecFunc.LogHyperGeom_1_1(2.0, 2.0, 3.0), 3.0, 1e-15, 0.0)

# A non-positive integer first parameter terminates the series exactly,
# including when its finite sum vanishes.
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(-1.0, 1.0, 1.0 + 0.0j),
    0.0 + 0.0j,
    0.0,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(-2.0, 1.0, 1.0 + 0.0j),
    -0.5 + 0.0j,
    1e-15,
    0.0,
)
logZeroHyper = ot.SpecFunc.LogHyperGeom_1_1(-1.0, 1.0, 1.0 + 0.0j)
assert math.isinf(logZeroHyper.real) and logZeroHyper.real < 0.0
ott.assert_almost_equal(logZeroHyper.imag, 0.0, 0.0, 0.0)

# HyperGeom_1_1: large negative argument uses the asymptotic expansion
# Reference values from mpmath (60 digits)
for p1, q1, x, ref in [
    (0.5, 0.5, -100.0, 3.72007597602083596e-44),
    (0.5, 0.5, -1000.0, 5.07595889754945677e-435),
    (0.5, 1.5, -1000.0, 0.0280249560819896435),
    (2.0, 3.0, -100.0, 0.0002),
    (5.0, 2.0, -500.0, -3.62219330419968507e-211),
]:
    got = ot.SpecFunc.HyperGeom_1_1(p1, q1, x)
    ott.assert_almost_equal(got, ref, 1e-12, 0.0)
# Complex argument with large modulus
for p1, q1, x, expectedReal, expectedImag in [
    (0.5, 1.5, 50.0j, 0.0859033756475023585, 0.0790021154983373406),
    (2.0, 3.0, 3000.0j, 0.000145687609033015214, 0.000650503508807007612),
    (0.5, 0.5, -100.0 + 0.0j, 3.72007597602083596e-44, 0.0),
]:
    got = ot.SpecFunc.HyperGeom_1_1(p1, q1, x)
    ott.assert_almost_equal(got.real, expectedReal, 1e-10, 1e-300)
    ott.assert_almost_equal(got.imag, expectedImag, 1e-10, 1e-300)

# Complex logarithm of 1F1: log-domain asymptotic combination
for p1, q1, x, expectedReal, expectedImag in [
    (0.5, 1.5, 50.0j, -2.148081403902938212, 0.743572779883586871),
    (2.0, 5.0, 3000.0j, -13.527683453474094634, 3.140910020140909298),
    (2.0, 5.0, -3000.0j, -13.527683453474094634, -3.140910020140909298),
    (10.0, 20.0, 1e100j, -2275.373071344206829, 2.946349731993730439),
]:
    got = ot.SpecFunc.LogHyperGeom_1_1(p1, q1, x)
    assert math.isfinite(got.real) and math.isfinite(got.imag)
    ott.assert_almost_equal(got.real, expectedReal, 1e-10, 1e-12)
    ott.assert_almost_equal(got.imag, expectedImag, 1e-10, 1e-12)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(2.0, 2.0, 3.0 + 4.0j), 3.0 - 2.283185307179586j, 1e-12, 0.0
)
# The exponential phase uses accurate trigonometric reduction for huge imaginary parts
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(2.0, 2.0, 1e20j),
    -0.7013521577153454j,
    1e-12,
    0.0,
)
# Rejected asymptotic expansion on a negative real argument: the exact Kummer
# transform keeps the log magnitude finite and preserves the principal phase.
# The double-precision Kummer polynomial has about eight digits of cancellation,
# hence the 1e-5 tolerance shared by MPC and non-MPC builds.
hyperLog = ot.SpecFunc.LogHyperGeom_1_1(100.0, 1.0, -1000.0 + 0.0j)
assert math.isfinite(hyperLog.real) and math.isfinite(hyperLog.imag)
ott.assert_almost_equal(hyperLog.real, -686.2339697564975, 1e-5, 0.0)
ott.assert_almost_equal(hyperLog.imag, math.pi, 1e-12, 0.0)
hyperValue = ot.SpecFunc.HyperGeom_1_1(100.0, 1.0, -1000.0 + 0.0j)
ott.assert_almost_equal(hyperValue.real, -math.exp(-686.2339697564975), 1e-5, 1e-300)
ott.assert_almost_equal(hyperValue.imag, 0.0, 1e-12, 1e-300)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(10.0, 0.5, -50.0 + 0.0j),
    -22.824092713690057,
    1e-8,
    0.0,
)
# The complex Kummer path also returns the principal phase when it wraps
for p1, q1, x, expectedReal, expectedImag in [
    (10.0, 0.5, -1.0 + 10.0j, 11.427417845838805, 1.2983074963776977),
    (100.0, 1.0, -1000.0 + 100.0j, -685.601794354926, -2.1964913546048743),
]:
    got = ot.SpecFunc.LogHyperGeom_1_1(p1, q1, x)
    ott.assert_almost_equal(got.real, expectedReal, 1e-8, 1e-12)
    ott.assert_almost_equal(got.imag, expectedImag, 1e-8, 1e-12)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(10.0, 0.5, -50.0 + 0.0j),
    1.2235521373208325e-10,
    1e-8,
    1e-300,
)
# Kummer transform stays in the log domain when the transformed value overflows
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(-1.0, 1.0, -710.0 + 0.0j),
    711.0 + 0.0j,
    1e-10,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(-2.0, 1.0, 1e200 + 0.0j),
    math.log(0.5) + 400.0 * math.log(10.0),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(-2.0, 1.0, 1e160 + 0.0j),
    736.1340825775346,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(-2.0, 1.0, 1e250 + 0.0j),
    500.0 * math.log(10.0) - math.log(2.0),
    1e-12,
    0.0,
)
# The value-path Kummer transform combines unit phases separately.
hugePhaseHyper = ot.SpecFunc.HyperGeom_1_1(-1.0, 1.0, -1.0 + 1e20j)
# The finite terminating series keeps its small real component instead of
# exponentiating a phase rounded to -pi/2.
ott.assert_almost_equal(hugePhaseHyper.real, 2.0, 0.0, 1e-12)
ott.assert_almost_equal(hugePhaseHyper.imag, -1e20, 1e-12, 0.0)
# Imaginary-axis asymptotic phases are exact rotations by multiples of pi/2.
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(1.0, 2.0, complex(0.0, 16.0 * math.pi)),
    complex(-37.78343889855838, math.pi),
    1e-12,
    1e-12,
)
hyperAxis = ot.SpecFunc.HyperGeom_1_1(1.0, 2.0, complex(0.0, 16.0 * math.pi))
ott.assert_almost_equal(hyperAxis.real, -3.8981718325193755e-17, 1e-10, 0.0)
assert abs(hyperAxis.imag) < 1e-20
# Off-axis phases reduce the exact quarter turn before scaling by the order.
pureLargeOrderPhase = ot.SpecFunc.LogHyperGeom_1_1(
    2.0**54, 2.0**55, complex(0.0, 1.0e120)
)
perturbedLargeOrderPhase = ot.SpecFunc.LogHyperGeom_1_1(
    2.0**54, 2.0**55, complex(1.0e-20, 1.0e120)
)
assert math.isfinite(pureLargeOrderPhase.imag)
assert math.isfinite(perturbedLargeOrderPhase.imag)
ott.assert_almost_equal(pureLargeOrderPhase.imag, 1.27303984407077, 1e-12, 0.0)
ott.assert_almost_equal(
    perturbedLargeOrderPhase.imag, pureLargeOrderPhase.imag, 0.0, 1e-12
)
# Equal-order asymptotic terms share one stable gamma ratio and combine with
# the balanced phase of 1 + exp(i y); unequal orders keep their magnitudes.
balancedLog = ot.SpecFunc.LogHyperGeom_1_1(1.0e16, 2.0e16, complex(0.0, 1.0e100))
ott.assert_almost_equal(
    balancedLog.real, -1.9303085345037994e18, 1e-12, 0.0
)
ott.assert_almost_equal(
    balancedLog.imag, -0.1952429215960628, 0.0, 1e-12
)
unequalLog = ot.SpecFunc.LogHyperGeom_1_1(1.0e16, 3.0e16, complex(0.0, 1.0e100))
ott.assert_almost_equal(
    unequalLog.real, -1.9250760530661540e18, 1e-12, 0.0
)
ott.assert_almost_equal(unequalLog.imag, 0.0, 0.0, 1e-12)
# The real negative-argument fallback keeps the exponential factor in the
# log domain, including terminating and vanishing polynomials.
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(-1.0, 1.0, -1000.0),
    1001.0,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(0.0, 1.0, -1000.0),
    1.0,
    1e-12,
    0.0,
)
for invalidParameter in [float("-inf"), float("nan")]:
    with ott.assert_raises(Exception):
        ot.SpecFunc.HyperGeom_1_1(invalidParameter, 1.0, 1.0j)
    with ott.assert_raises(Exception):
        ot.SpecFunc.LogHyperGeom_1_1(invalidParameter, 1.0, 1.0j)
# A negative non-integer parameter keeps the bounded algebraic term instead of
# losing it to the Kummer exponent at huge negative argument.
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(-0.5, 1.0, -1e20 + 0.0j),
    23.146633167575704 + 0.0j,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(-0.5, 1.0, -1e20 + 0.0j),
    1.1283791670955147e10 + 0.0j,
    1e-12,
    0.0,
)
# Terminating polynomials keep the exact sum at huge arguments instead of
# cancelling the logarithmic correction in the Kummer transform.
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(-1.0, 1.0, -1e20 + 0.0j),
    1e20 + 0.0j,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(-1.0, 1.0, -1e20 + 0.0j),
    math.log1p(1e20),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(-2.0, 1.0, 1e308 + 0.0j),
    2.0 * math.log(1e308) - math.log(2.0),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(-2.0, 1.0, 1e308),
    2.0 * math.log(1e308) - math.log(2.0),
    1e-12,
    0.0,
)
# Representable subnormal asymptotic terms are kept before summation.
subnormalHyper = ot.SpecFunc.HyperGeom_1_1(1.0, 2.0, complex(0.0, 6e307))
ott.assert_almost_equal(
    subnormalHyper.real, -9.192886453612775e-309, 1e-12, 0.0
)
ott.assert_almost_equal(
    subnormalHyper.imag, 3.056877501140203e-308, 1e-12, 0.0
)
# Values below denorm_min can still round to -denorm_min in std::exp.
tinyHyper = ot.SpecFunc.HyperGeom_1_1(100.0, 1.0, complex(-1065.5, 0.0))
assert tinyHyper.real == -5e-324
assert tinyHyper.imag == 0.0

# Huge orders use the uniform asymptotic expansion and saturate BesselK
assert math.isfinite(ot.SpecFunc.LogBesselK(1e20, 2.0))
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(1e20, 2.0),
    -math.log(2.0) + math.lgamma(1e20) - 1e20 * math.log(1.0),
    1e-12,
    0.0,
)
assert math.isinf(ot.SpecFunc.BesselK(1e20, 2.0))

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
    [1.0, [1.0, 1.0], [2.0, 2.0], [0.49, -0.49], 1.0444427179173575],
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
for logGammaArgument in [0.5, 1.0, 2.0, 10.0]:
    ott.assert_almost_equal(
        ot.SpecFunc.LogGamma1p(logGammaArgument),
        math.lgamma(1.0 + logGammaArgument),
        1e-14,
        0.0,
    )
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
# A tiny denominator parameter keeps its k=1 contribution
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(1.0, 1.0e-20, 1.0),
    2.7182818284590455e20,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(1.0, 1.0e-20, complex(1.0, 0.0)),
    complex(2.7182818284590455e20, 0.0),
    1e-12,
    0.0,
)
# Large positive parameters keep the gamma ratio stable instead of
# subtracting large log-gamma values.
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(1.0, 1.0e12, -1.0e14),
    0.009900990099000195,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(1.0, 1.0e16, -1.0e40),
    1.0e-24,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.HyperGeom_1_1(1.0, 1.0e12, complex(-1.0e14, 0.0)),
    complex(0.009900990099000195, 0.0),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(1.0, 1.0e12, -1.0e14),
    math.log(0.009900990099000195),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.LogHyperGeom_1_1(1.0, 1.0e16, -1.0e40),
    math.log(1.0e-24),
    1e-12,
    0.0,
)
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

# --- Complex LogGamma: continuous branch and reflection formula ---
for value, reference in [
    (complex(1.0, -480.0), complex(-749.976405276394736, -2484.202554425190794)),
    (complex(1.0, 1000.0), complex(-1566.423510622200878, 5908.540593812198389)),
    (complex(-0.5, 1.0), complex(-0.764362419861477793, -2.989451660138271845)),
    (complex(-1.5, 2.0), complex(-3.862406087395576015, -4.622609407486976368)),
]:
    logGamma = ot.SpecFunc.LogGamma(value)
    ott.assert_almost_equal(logGamma, reference, 1e-13, 0.0)
    ott.assert_almost_equal(
        ot.SpecFunc.LogGamma(value.conjugate()), logGamma.conjugate(), 1e-13, 0.0
    )

# --- Complex Ei: branch jump and large purely imaginary arguments ---
for value, reference in [
    (complex(0.0, 40.0), complex(0.019020007896208767, 3.157781446149681126)),
    (complex(0.0, 1000.0), complex(0.000826315511090682, 3.141029448763667837)),
    (complex(0.0, 1e6), complex(-0.000000349994438923, 3.141591716838015701)),
    (complex(0.0, -1000.0), complex(0.000826315511090682, -3.141029448763667837)),
]:
    ott.assert_almost_equal(ot.SpecFunc.Ei(value), reference, 1e-12, 0.0)
# The leading exp(z)/z term stays representable through a scaled division.
ott.assert_almost_equal(
    ot.SpecFunc.Ei(complex(709.7, 1000.0)),
    complex(1.3500226560347e305, 2.6032013926015e303),
    1e-12,
    0.0,
)
# exp(z) overflows before the division, but exp(Re z - log|z|) and the
# asymptotic series still return the finite exponential integral.
ott.assert_almost_equal(
    ot.SpecFunc.Ei(710.0), 3.1509156882062012e305, 1e-12, 0.0
)
ott.assert_almost_equal(
    ot.SpecFunc.Ei(complex(710.0, 1000.0)),
    complex(1.8220750111031217e305, 3.549838728450322e303),
    1e-12,
    0.0,
)
# Genuine overflow in the positive correction series propagates to infinity,
# while the nearby finite argument remains finite.
assert math.isfinite(ot.SpecFunc.Ei(716.355))
assert math.isinf(ot.SpecFunc.Ei(716.356)) and ot.SpecFunc.Ei(716.356) > 0.0
# Each phase component is scaled independently before declaring overflow.
largeComplexEi = ot.SpecFunc.Ei(complex(716.4, 0.8))
ott.assert_almost_equal(
    largeComplexEi.real, 1.310895162822678e308, 1e-12, 0.0
)
ott.assert_almost_equal(
    largeComplexEi.imag, 1.346731650823427e308, 1e-12, 0.0
)
# Huge finite components must not overflow |z| into a finite zero direction.
hugeComplexEi = ot.SpecFunc.Ei(complex(1.7e308, 1.7e308))
assert math.isinf(hugeComplexEi.real) or math.isinf(hugeComplexEi.imag)
assert not math.isnan(hugeComplexEi.real) and not math.isnan(hugeComplexEi.imag)
# A non-finite argument used to leave the asymptotic series looping forever.
for nonFiniteEi in [complex(0.0, math.inf), complex(math.inf, 0.0), complex(math.nan, 0.0)]:
    with ott.assert_raises(TypeError):
        ot.SpecFunc.Ei(nonFiniteEi)


# --- Complex Log1p: preserve subnormal quadratic terms ---
log1pSubnormal = ot.SpecFunc.Log1p(complex(0.0, 2.5e-162))
ott.assert_almost_equal(log1pSubnormal.real, 5e-324, 0.0, 0.0)
ott.assert_almost_equal(log1pSubnormal.imag, 2.5e-162, 1e-12, 0.0)
ott.assert_almost_equal(
    ot.SpecFunc.Log1p(complex(0.0, 3e-162)).real, 5e-324, 0.0, 0.0
)

# --- Complex Expm1: cancellation-free evaluation across real parts ---
for value, reference in [
    (complex(1e-4, 1e-4), complex(9.999999966665e-05, 0.00010001000033333334)),
    (complex(-1e-4, 2e-4), complex(-0.00010001499816669585, 0.00019997999966676666)),
    (complex(1e-8, -1e-8), complex(1e-8, -1.00000001e-08)),
    (complex(0.0, 1e-5), complex(-4.999999999958334e-11, 9.999999999833334e-06)),
    (complex(-0.3, 0.2), complex(-0.273948821654031, 0.14717786014362488)),
    (complex(0.5, 2.0), complex(-1.6861101411498431, 1.4991780090003948)),
    (complex(-1.2, 0.3), complex(-0.7122581790468431, 0.08900897574949328)),
    (complex(-50.0, 0.0), complex(-1.0, 0.0)),
    (complex(-0.49, 10.0), complex(-1.5140373653209116, -0.333281691524355)),
    (complex(710.0, math.pi / 4.0), complex(1.5796728482882015e308, 1.579672848288201e308)),
]:
    expm1 = ot.SpecFunc.Expm1(value)
    if abs(reference.real) > 700.0:
        # The complex magnitude overflows here, so compare the finite
        # components separately to keep the tolerance meaningful.
        ott.assert_almost_equal(expm1.real, reference.real, 1e-13, 0.0)
        ott.assert_almost_equal(expm1.imag, reference.imag, 1e-13, 0.0)
        conjugate = ot.SpecFunc.Expm1(value.conjugate())
        ott.assert_almost_equal(conjugate.real, expm1.real, 1e-13, 0.0)
        ott.assert_almost_equal(conjugate.imag, -expm1.imag, 1e-13, 0.0)
    else:
        ott.assert_almost_equal(expm1, reference, 1e-13, 0.0)
        ott.assert_almost_equal(
            ot.SpecFunc.Expm1(value.conjugate()), expm1.conjugate(), 1e-13, 0.0
        )

# Subnormal imaginary components must not be lost when halving the argument.
subnormal = 5e-324
assert subnormal > 0.0
expm1Subnormal = ot.SpecFunc.Expm1(complex(0.5, subnormal))
ott.assert_almost_equal(expm1Subnormal.imag, 2.0 * subnormal, 0.0, 0.0)
expm1TwiceSubnormal = ot.SpecFunc.Expm1(complex(0.5, 2.0 * subnormal))
ott.assert_almost_equal(expm1TwiceSubnormal.imag, 3.0 * subnormal, 0.0, 0.0)
expm1Two = ot.SpecFunc.Expm1(complex(2.0, subnormal))
ott.assert_almost_equal(expm1Two.imag, 7.0 * subnormal, 0.0, 0.0)
expm1LargeReal = ot.SpecFunc.Expm1(complex(709.0, subnormal))
ott.assert_almost_equal(expm1LargeReal.imag, 4.060432790279677e-16, 1e-12, 0.0)
# Compensated range reduction keeps near-maximum components finite.
expm1NearMax = ot.SpecFunc.Expm1(complex(710.0, 0.63562820298331113))
assert math.isfinite(expm1NearMax.real) and math.isfinite(expm1NearMax.imag)
ott.assert_almost_equal(
    expm1NearMax.real, 1.7976931348623009583e308, 1e-12, 0.0
)
ott.assert_almost_equal(
    expm1NearMax.imag, 1.3262850402937035955e308, 1e-12, 0.0
)
expm1Nearby = ot.SpecFunc.Expm1(complex(710.0, 0.7))
assert math.isfinite(expm1Nearby.real) and math.isfinite(expm1Nearby.imag)

# --- LogBesselK: small-argument series, log-domain recurrence, large-argument asymptotics ---
for nu, x, reference in [
    (0.5, 3.0, -3.3235147916893273),
    (5.0, 1000.0, -1003.215717493615),
    (20.0, 500.0, -502.48221457312474),
    (100.0, 500.0, -492.9244874435236),
    (50.0, 1e-7, 984.4347383416982),
    (1000.0, 701.0, -71.24912924815185),
    (10.0, 1.0, 19.012422299626312),
    (10.0, 1.01, 18.912362600381066),
    (3.7, 20.0, -20.94489345853247),
    (2.0, 1500.0, -1503.4295692574628),
    (60.0, 10.0, 86.85221080424849),
    (50.0, 10.0, 62.89317015263115),
    (20.0, 20.0, -12.102954547710324),
]:
    log_k = ot.SpecFunc.LogBesselK(nu, x)
    assert math.isfinite(log_k)
    ott.assert_almost_equal(log_k, reference, 1e-12, 1e-12)
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(-3.0, 2.0), ot.SpecFunc.LogBesselK(3.0, 2.0), 0.0, 0.0
)
# Reflected order and in-range BesselK agree with exp(LogBesselK)
assert math.isinf(ot.SpecFunc.BesselK(50.0, 1e-7))
# Half-integer BesselK uses log-domain prefactors for tiny arguments
ott.assert_almost_equal(
    ot.SpecFunc.BesselK(2.5, 1e-105),
    1.1889981892817667e263,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.BesselK(1.5, 1e-180),
    1.2533141373155174e270,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.BesselK(20.0, 500.0),
    math.exp(ot.SpecFunc.LogBesselK(20.0, 500.0)),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.SpecFunc.BesselK(1000.0, 701.0),
    math.exp(ot.SpecFunc.LogBesselK(1000.0, 701.0)),
    1e-12,
    0.0,
)
# A subnormal argument keeps its logarithm before halving
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(10.0, 5e-324),
    7463.440871318932,
    1e-12,
    0.0,
)
with ott.assert_raises(TypeError):
    ot.SpecFunc.LogBesselK(1.0, 0.0)
with ott.assert_raises(TypeError):
    ot.SpecFunc.LogBesselK(float("nan"), 1.0)

# --- Complex LogBesselK: regimes, branch convention and exceptions ---
for nu, z, reference in [
    (0.0, complex(1.0, 2.0), complex(-1.2050780715874674, -2.5127526363142967)),
    (0.5, complex(1.0, 1.0), complex(-0.9474954424952589, -1.3926990816987241)),
    (2.5, complex(3.0, 4.0), complex(-3.204731276179361, 1.3977375653129331)),
    (-2.5, complex(3.0, 4.0), complex(-3.204731276179361, 1.3977375653129331)),
    (0.3, complex(0.1, 0.2), complex(0.7360270994823596, -0.6502480166086649)),
    (10.0, complex(0.2, 0.3), complex(29.242644562242212, 2.7350994700607356)),
    (5.0, complex(0.001, 0.001), complex(38.75655099609855, 2.3561943651923447)),
    (1.5, complex(100.0, 50.0), complex(-102.1246035850709, 0.029690419797255393)),
    (0.0, complex(10.0, 10.0), complex(-11.10502399734083, 2.1796251040355905)),
    (3.0, complex(20.0, -10.0), complex(-21.155507390507204, -2.250612419393782)),
    (100.0, complex(80.0, 30.0), complex(-30.542964420793034, -2.6119218778877444)),
    (200.0, complex(100.0, 150.0), complex(-31.151437403666606, 2.3871167228325794)),
    (1000.0, complex(1000.0, 1000.0), complex(-744.8114612609752, -0.9191246409907488)),
    (0.5, complex(2.0, 3.0), complex(-2.415445986720657, 2.791788445555922)),
    (2.5, complex(-1.0, 0.5), complex(0.8430422311128429, -0.3236747007453138)),
    (5.5, complex(3.0, -2.0), complex(-0.2868702709499252, -2.4354932624929333)),
    (3.0, complex(-2.0, 0.5), complex(0.27422051326149743, -2.32733576808409)),
    (3.7, complex(-0.5, 0.5), complex(4.581249740622358, -2.3885202677484942)),
    (0.0, complex(-1.0, 1.0), complex(1.0923979287024665, -2.0901360592337603)),
    (2.5, complex(-3.0, 2.0), complex(1.8250636121399186, 2.4464504850440854)),
    (2.5, complex(-3.0, -2.0), complex(1.8250636121399186, -2.4464504850440854)),
    (5.0, complex(-5.0, -0.5), complex(1.9361794272356068, 2.2535845167954474)),
    (0.1, complex(-0.1, 2.0), complex(-0.03073120379854577, -2.754583970242008)),
    (0.0, complex(0.0, 2.0), complex(-0.13302522410709658, -2.7281935639748327)),
    (0.0, complex(0.0, -2.0), complex(-0.13302522410709658, 2.7281935639748327)),
    (10.0, complex(0.0, 5.0), complex(3.675609645890801, 3.141534243139122)),
    (10.0, complex(0.0, -5.0), complex(3.675609645890801, -3.141534243139122)),
    (0.1, complex(0.1, 15.0), complex(-1.2285625833092204, 3.075468951877699)),
    (0.0, complex(0.1, 20.0), complex(-1.3722677746424436, -1.9271020414782687)),
    (50.0, complex(0.5, 0.2), complex(209.47574326636357, -0.17678331946650772)),
    (100.0, complex(0.5, 0.5), complex(462.41313526487346, 3.140330027327308)),
]:
    ott.assert_almost_equal(
        ot.SpecFunc.LogBesselK(nu, z), reference, 1e-12, 1e-12
    )

# Near the turning point z = i nu for large nu the uniform expansion loses
# a few digits, still well within the requested accuracy.
for nu, z, reference in [
    (1000.0, complex(0.0, 1000.0), complex(-1.9623639629260834, -0.5235976392544507)),
    (1000.0, complex(0.1, 1000.0), complex(-1.9703395967454655, -0.5189489350594543)),
]:
    ott.assert_almost_equal(
        ot.SpecFunc.LogBesselK(nu, z), reference, 1e-10, 1e-10
    )

# Subnormal right-half-plane argument avoids overflow in the half-integer 1/z
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(1.5, 1e-310 + 0.0j),
    1070.9278595948758 + 0.0j,
    1e-12,
    0.0,
)
# Half-integer orders keep finite scalar logarithms for subnormal arguments.
for nu, x, scalar_log_k in [
    (0.5, 1e-310, 357.1264807667218),
    (0.5, 5e-324, 372.44582731333536),
    (1.5, 1e-310, 1070.9278595948759),
    (1.5, 5e-324, 1116.8858992347166),
    (2.5, 1e-310, 1785.8278507116982),
    (2.5, 5e-324, 1862.424583444766),
]:
    scalar_value = ot.SpecFunc.LogBesselK(nu, x)
    assert math.isfinite(scalar_value)
    ott.assert_almost_equal(
        scalar_value, scalar_log_k, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        scalar_value,
        ot.SpecFunc.LogBesselK(nu, complex(x, 0.0)).real,
        1e-12,
        1e-12,
    )
# Tiny arguments keep finite logarithms for integer, half-integer and general
# orders, including the base pair and recurrence quotients.
for nu, tiny_log_k in [
    (0.0, 6.570767143789475),
    (1.0, 713.8013788281542),
    (2.5, 1785.8278507116982),
    (3.5, 2501.2386674522865),
]:
    ott.assert_almost_equal(
        ot.SpecFunc.LogBesselK(nu, 1e-310 + 0.0j),
        complex(tiny_log_k, 0.0),
        1e-12,
        0.0,
    )
# Huge imaginary part keeps the correction phase when the exponential is
# combined with the order-one term.
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(0.5, 1.0 + 1e20j),
    complex(-23.80005957729573, -0.08404600568210285),
    1e-12,
    1e-12,
)
# Analytic continuation keeps the bounded correction phase of I_nu(-z).
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(0.5, complex(-1.0, 1e20)),
    complex(-21.80005957729573, -0.08404600568210285),
    1e-12,
    1e-12,
)
# Near the turning point the leading log stays finite when eta cancels.
# Extended precision is required to resolve eta to the asserted accuracy.
if ot.PlatformInfo.HasFeature("boost"):
    ott.assert_almost_equal(
        ot.SpecFunc.LogBesselK(1e20, 6.627434193491815e19),
        18081.483291600405,
        1e-12,
        0.0,
    )
# Overflowing asymptotic coefficients do not produce NaN.
assert math.isfinite(ot.SpecFunc.LogBesselK(1e155, 1e308))
ott.assert_almost_equal(ot.SpecFunc.BesselK(1e155, 1e308), 0.0, 0.0, 0.0)
# A subnormal complex argument keeps its logarithmic prefactor.
subnormalComplexLogK = ot.SpecFunc.LogBesselK(1e20, complex(5e-324, 0.0))
assert math.isfinite(subnormalComplexLogK.real)
ott.assert_almost_equal(
    subnormalComplexLogK.real,
    ot.SpecFunc.LogBesselK(1e20, 5e-324),
    1e-12,
    0.0,
)
ott.assert_almost_equal(subnormalComplexLogK.imag, 0.0, 0.0, 0.0)
# Taking the logarithm of w before halving keeps a representable half-order
# result when both components are denormal.
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(0.5, complex(-5e-324, 5e-324)),
    complex(372.2725405181954, -1.1780972450961724),
    1e-12,
    1e-12,
)
# Huge order and imaginary part scale the Hankel ratios without overflow.
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(1e153, complex(1.0, 1e308)).imag,
    2.821766829219673,
    1e-12,
    1e-12,
)
# Subnormal components keep their ratio in the small-argument phase.
subnormalPhaseLogK = ot.SpecFunc.LogBesselK(
    10.0, complex(subnormal, 2.0 * subnormal)
)
ott.assert_almost_equal(
    subnormalPhaseLogK,
    complex(7455.393681756763, 1.4948834364182679),
    1e-12,
    1e-12,
)
# Analytic continuation near the imaginary axis uses the recurrence fallback
# when both exponentials of I_nu are comparable.
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(100.0, complex(-1e-30, 400.0)),
    complex(-2.753806883204594, 1.3388305828651566),
    1e-11,
    1e-11,
)
# Integer orders preserve the continuation phase instead of accumulating the
# rounding error of M_PI in nu * pi.
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(1e12, complex(-1.0, 1e29)).imag,
    1.655134079856651,
    1e-12,
    1e-12,
)
# The uniform I expansion remains available near the positive real axis,
# matching an independent high-precision quadrature reference. The double
# precision fallback loses too much of the large-order phase for this check.
if ot.PlatformInfo.HasFeature("boost"):
    nearRealLogK = ot.SpecFunc.LogBesselK(1e6, complex(-662743.4, 1e-20))
    ott.assert_almost_equal(
        nearRealLogK,
        complex(-6.42519142001555, -0.750401437720323),
        1e-12,
        1e-12,
    )
# Large orders reduce the phase of nu*log(z) and the continuation factor
# without losing precision.
if ot.PlatformInfo.HasFeature("boost"):
    assert abs(ot.SpecFunc.LogBesselK(1e20, 0.5 + 0.5j).imag) < 1e-12
    assert abs(ot.SpecFunc.LogBesselK(1e20, 2.0 + 2.0j).imag) < 1e-12
ott.assert_almost_equal(
    ot.SpecFunc.LogBesselK(1e20, -0.5 + 1e-30j).imag,
    2e-10,
    1e-12,
    1e-12,
)

# Complex and scalar overloads agree on the positive real axis
for nu in [-3.0, -0.5, 0.0, 0.3, 1.0, 2.5, 10.0, 100.0]:
    for x in [1e-3, 0.5, 1.0, 2.0, 10.0, 100.0]:
        complex_value = ot.SpecFunc.LogBesselK(nu, complex(x, 0.0))
        scalar_value = ot.SpecFunc.LogBesselK(nu, x)
        ott.assert_almost_equal(complex_value.real, scalar_value, 1e-10, 1e-10)
        ott.assert_almost_equal(complex_value.imag, 0.0, 0.0, 1e-12)

# Reflection and conjugation symmetries
for nu, z in [
    (2.5, complex(3.0, 4.0)),
    (10.0, complex(-1.0, 0.5)),
    (0.3, complex(-0.2, -2.0)),
]:
    ott.assert_almost_equal(
        ot.SpecFunc.LogBesselK(-nu, z),
        ot.SpecFunc.LogBesselK(nu, z),
        0.0,
        0.0,
    )
for nu, z in [
    (2.5, complex(3.0, 4.0)),
    (0.0, complex(-1.0, 1.0)),
    (5.0, complex(-5.0, -0.5)),
    (10.0, complex(0.0, 5.0)),
]:
    value = ot.SpecFunc.LogBesselK(nu, z)
    ott.assert_almost_equal(
        ot.SpecFunc.LogBesselK(nu, z.conjugate()),
        value.conjugate(),
        1e-12,
        1e-12,
    )

# Domain of definition: zero, negative real axis and non-finite arguments
for nu, z in [
    (1.0, complex(0.0, 0.0)),
    (1.0, complex(-1.0, 0.0)),
    (1.0, complex(-1.0, -0.0)),
    (float("nan"), complex(1.0, 0.0)),
    (float("inf"), complex(1.0, 0.0)),
    (1.0, complex(float("inf"), 1.0)),
    (1.0, complex(1.0, float("nan"))),
]:
    with ott.assert_raises(TypeError):
        ot.SpecFunc.LogBesselK(nu, z)

# SinCos returns cos(x) + i*sin(x) for scalar phases and exact products.
ott.assert_almost_equal(
    ot.SpecFunc.SinCos(1.0),
    complex(math.cos(1.0), math.sin(1.0)),
    1e-15,
    0.0,
)
ott.assert_almost_equal(ot.SpecFunc.SinCos(0.0), 1.0 + 0.0j, 0.0, 0.0)
# Huge scalar phases use the binary64 Payne-Hanek reduction.
for x, refCos, refSin in [
    (1e308, -0.8913089376870334, 0.4533964905016491),
    (8e307, -0.9983851342443601, -0.05680777869157559),
    (-1e308, -0.8913089376870334, -0.4533964905016491),
]:
    direction = ot.SpecFunc.SinCos(x)
    ott.assert_almost_equal(direction.real, refCos, 1e-12, 0.0)
    ott.assert_almost_equal(direction.imag, refSin, 1e-12, 0.0)
# Finite exact products keep their scalar phase; overflowing products use the
# same reduction and preserve the product sign.
for first, second, refCos, refSin in [
    (1e308, 1.0, -0.8913089376870334, 0.4533964905016491),
    (1e308, 2.0, 0.5888632448015760, -0.8082326886001080),
    (1e308, -2.0, 0.5888632448015760, 0.8082326886001080),
    (1e200, 1e150, 0.8050646217736560, 0.5931871161517589),
]:
    direction = ot.SpecFunc.SinCos(first, second)
    ott.assert_almost_equal(direction.real, refCos, 1e-12, 0.0)
    ott.assert_almost_equal(direction.imag, refSin, 1e-12, 0.0)
# The fma residual of a product keeps a phase that rounds differently.
direction = ot.SpecFunc.SinCos(1e10, 0.3)
ott.assert_almost_equal(direction.real, -0.16069013304813104, 1e-12, 0.0)
ott.assert_almost_equal(direction.imag, 0.98700490431455, 1e-12, 0.0)
# Double-double (high, low) phases keep the low part of the product.
for firstHigh, firstLow, second, refCos, refSin in [
    (1e308, 1e292, 2.0, -0.9961356041970285, 0.08782857195139255),
    (1e308, 1e292, -2.0, -0.9961356041970285, -0.08782857195139255),
    (1e308, 1e292, 1.5, -0.6589648751772913, 0.7521737121719802),
]:
    direction = ot.SpecFunc.SinCos(firstHigh, firstLow, second)
    ott.assert_almost_equal(direction.real, refCos, 1e-12, 0.0)
    ott.assert_almost_equal(direction.imag, refSin, 1e-12, 0.0)
ott.assert_almost_equal(
    ot.SpecFunc.SinCos(1e308, 0.0, 2.0),
    ot.SpecFunc.SinCos(1e308, 2.0),
    0.0,
    0.0,
)
# Sinc uses the same reduced phases for scalar, exact product and
# double-double arguments.
ott.assert_almost_equal(ot.SpecFunc.Sinc(0.0), 1.0, 0.0, 0.0)
for value, ref in [
    (1e308, 4.533964905016491e-309),
    (8e307, -7.100972336446949e-310),
]:
    ott.assert_almost_equal(ot.SpecFunc.Sinc(value), ref, 1e-9, 0.0)
for first, second, ref in [
    (1e10, 0.3, 3.290016347715167e-10),
    (1e308, 1.0, 4.533964905016491e-309),
    (1e308, 2.0, -4.041163443000540e-309),
    (1e308, -2.0, -4.041163443000540e-309),
    (1e308, 8.0, 7.293285691281633e-310),
]:
    ott.assert_almost_equal(ot.SpecFunc.Sinc(first, second), ref, 1e-9, 0.0)
for firstHigh, firstLow, second, ref in [
    (1e308, 1e292, 2.0, 4.391428597569627e-310),
    (1e308, 1e292, -2.0, 4.391428597569627e-310),
]:
    ott.assert_almost_equal(
        ot.SpecFunc.Sinc(firstHigh, firstLow, second), ref, 1e-9, 0.0
    )
assert ot.SpecFunc.Sinc(1e308, 1e308) == 0.0
