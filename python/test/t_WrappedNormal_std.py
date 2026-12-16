#! /usr/bin/env python

import math
import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()


def wrapped_moments_1d(mu, variance, period=2.0 * math.pi):
    """Mean and variance on the fundamental domain from the Fourier series.

    The series converges like 1/k^2 once its coefficients decay, so the function
    is only used for a wrapping which is not degenerate: for a peak much narrower
    than the period the decay is absent, the truncation error is O(1/k), and the
    analytic limits of a point mass have to be used instead.
    """
    omega = 2.0 * math.pi / period
    mu = math.remainder(mu, period)
    if mu >= 0.5 * period:
        mu -= period
    elif mu < -0.5 * period:
        mu += period
    mean_terms = []
    second_terms = []
    for k in range(1, 2000):
        decay = math.exp(-0.5 * omega * omega * k * k * variance)
        if decay == 0.0:
            break
        sign = -1.0 if (k % 2) else 1.0
        phase = omega * k * mu
        mean_terms.append(-2.0 * decay * sign * math.sin(phase) / (omega * k))
        second_terms.append(
            4.0 * decay * sign * math.cos(phase) / (omega * k) ** 2
        )
    mean = math.fsum(mean_terms)
    second = period**2 / 12.0 + math.fsum(second_terms)
    return mean, second - mean * mean


# Instantiate one distribution object on the circle
mu = [0.0]
sigma = ot.CovarianceMatrix([[0.25]])
distribution = otexp.WrappedNormal(mu, sigma)
print("Distribution ", distribution)

# Is this distribution continuous ?
assert distribution.isContinuous()

# Dimension
assert distribution.getDimension() == 1

# The period is a real number, not truncated to an integer
period = distribution.getPeriod()
ott.assert_almost_equal(period, 2.0 * math.pi, 1e-12, 0.0)

# Mean
ott.assert_almost_equal(distribution.getMean(), [0.0], 0.0, 1e-12)

# Periodicity of the density: f(-pi) == f(+pi)
pdf_lo = distribution.computePDF([-math.pi])
pdf_hi = distribution.computePDF([math.pi])
ott.assert_almost_equal(pdf_lo, pdf_hi, 1e-12, 0.0)

# CDF on the fundamental domain [-pi, pi]
cdf_lo = distribution.computeCDF([-math.pi])
cdf_mid = distribution.computeCDF([0.0])
cdf_hi = distribution.computeCDF([math.pi])
ott.assert_almost_equal(cdf_lo, 0.0, 1e-6, 0.0)
ott.assert_almost_equal(cdf_mid, 0.5, 1e-6, 0.0)
ott.assert_almost_equal(cdf_hi, 1.0, 1e-6, 0.0)

# Realizations stay in the fundamental domain [-pi, pi]
ot.RandomGenerator.SetSeed(0)
realization = distribution.getRealization()
assert -math.pi <= realization[0] <= math.pi

# The wrapped parameter is the projection of mu on the fundamental domain,
# while the mean is its expectation on that domain
dist_wrap = otexp.WrappedNormal([1.5 * math.pi], sigma)
ott.assert_almost_equal(dist_wrap.getMu(), [-0.5 * math.pi], 1e-12, 0.0)
mean_ref, variance_ref = wrapped_moments_1d(-0.5 * math.pi, 0.25)
ott.assert_almost_equal(dist_wrap.getMean(), [mean_ref], 1e-12, 0.0)
ott.assert_almost_equal(
    dist_wrap.getCovariance()[0, 0], variance_ref, 1e-12, 0.0
)
assert abs(dist_wrap.getMean()[0] + 0.5 * math.pi) > 1e-4
# A strong wrapping sends the domain mean to the centre of the domain
strong = otexp.WrappedNormal([1.5 * math.pi], ot.CovarianceMatrix([[100.0]]))
ott.assert_almost_equal(strong.getMean(), [0.0], 0.0, 1e-12)

# Sampling quality: the sample mean is close to the wrapped mean
ot.RandomGenerator.SetSeed(0)
sample = distribution.getSample(5000)
sample_mean = sample.computeMean()
ott.assert_almost_equal(sample_mean, [0.0], 0.0, 1e-2)
for i in range(10):
    assert -math.pi <= sample[i, 0] <= math.pi

# setMu / getMu round-trip
dist_setter = otexp.WrappedNormal(mu, sigma)
dist_setter.setMu([0.3])
ott.assert_almost_equal(dist_setter.getMu(), [0.3], 1e-12, 0.0)
dist_setter.setMu([2.0 * math.pi + 0.3])
ott.assert_almost_equal(dist_setter.getMu(), [0.3], 1e-12, 0.0)

# setSigma / getSigma round-trip
sigma2 = ot.CovarianceMatrix([[1.0]])
dist_setter.setSigma(sigma2)
ott.assert_almost_equal(dist_setter.getSigma()[0, 0], 1.0, 1e-12, 0.0)

# setPeriod / getPeriod round-trip
dist_setter.setPeriod(1.0)
ott.assert_almost_equal(dist_setter.getPeriod(), 1.0, 1e-12, 0.0)
with ott.assert_raises(TypeError):
    dist_setter.setPeriod(-1.0)

# Invalid period in the constructor
with ott.assert_raises(TypeError):
    otexp.WrappedNormal(mu, sigma, 0.0)

# Parameter round-trip: mu (1) + sigma row-major (1) + period (1)
param = distribution.getParameter()
ott.assert_almost_equal(param, [0.0, 0.25, 2.0 * math.pi], 1e-12, 0.0)
new_dist = otexp.WrappedNormal()
new_dist.setParameter(param)
ott.assert_almost_equal(new_dist.getParameter(), param, 1e-12, 0.0)
with ott.assert_raises(TypeError):
    distribution.setParameter([1.0, 2.0])

# getParameterDescription
desc = distribution.getParameterDescription()
assert desc.getSize() == 3

# computePDF with wrong dimension
with ott.assert_raises(TypeError):
    distribution.computePDF([1.0, 2.0])

# CDF of the torus distribution: generic integration gives a value in [0, 1]
torus = otexp.WrappedNormal([0.0, 0.0], ot.CovarianceMatrix(2))
torus_cdf = torus.computeCDF([0.0, 0.0])
assert 0.0 <= torus_cdf <= 1.0

# Large-sigma cases approach the uniform density 1/period^d on the torus
lattice_terms = ot.ResourceMap.GetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms")
ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms", 100)
for d in (1, 2, 4):
    cov = ot.CovarianceMatrix(d)
    for i in range(d):
        cov[i, i] = 625.0
    wide = otexp.WrappedNormal([0.0] * d, cov, 2.0 * math.pi)
    uniform = 1.0 / (2.0 * math.pi) ** d
    ott.assert_almost_equal(wide.computePDF([0.0] * d), uniform, 0.0, 1e-9)
    ott.assert_almost_equal(wide.computeLogPDF([0.0] * d), math.log(uniform), 0.0, 1e-9)
ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms", lattice_terms)

# The direct lattice sum and the dual Fourier series must agree: this sigma
# and period select the Fourier branch for the CDF.
fourier_cdf = otexp.WrappedNormal([0.2], ot.CovarianceMatrix([[1.0]]), 1.0)
for x in [-0.5, -0.1, 0.25, 0.5]:
    cdf_ref = sum(
        ot.DistFunc.pNormal(x - 0.2 + k) - ot.DistFunc.pNormal(-0.5 - 0.2 + k)
        for k in range(-100, 101)
    )
    ott.assert_almost_equal(fourier_cdf.computeCDF([x]), cdf_ref, 1e-12, 0.0)

# A huge sigma / period ratio used to require billions of lattice terms:
# the Fourier CDF is bounded and converges to the uniform CDF.
wide_circle = otexp.WrappedNormal([0.0], ot.CovarianceMatrix([[1.0e18]]), 1.0)
ott.assert_almost_equal(wide_circle.computeCDF([0.25]), 0.75, 1e-12, 0.0)

# A needle-shaped covariance has many partial lattice vectors but few
# complete points: the node budget must stop the recursion instead of looping
# over the long direction. The diagonal covariance factorizes, so the
# concentrated direction keeps its exact density instead of being flattened
# to the uniform limit.
needle = otexp.WrappedNormal(
    [0.0, 0.0],
    ot.CovarianceMatrix([[1.0e-12, 0.0], [0.0, 1.0e12]]),
    1.0,
)
ott.assert_almost_equal(
    needle.computePDF([0.0, 0.4]), 1.0 / (1.0e-6 * math.sqrt(2.0 * math.pi)), 1e-12, 0.0
)
assert needle.computePDF([0.3, 0.4]) < 1e-300
# A huge argument overflows the Fourier phase: the density is period-periodic,
# so the argument must be reduced before summing instead of falling into the
# direct lattice loop with a non-finite sum.
ott.assert_almost_equal(
    needle.computeLogPDF([1.0e308, 0.4]), needle.computeLogPDF([0.0, 0.4]), 1e-12, 0.0
)

# A diagonal covariance with opposite scales selects the factorized density
# once before traversing the quadrature grid: the concentrated direction keeps
# its variance instead of spending the lattice budget at every node
anisotropic = otexp.WrappedNormal(
    [0.0, 0.0],
    ot.CovarianceMatrix([[1.0e12, 0.0], [0.0, 1.0e-12]]),
    2.0 * math.pi,
)
anisotropic_cov = anisotropic.getCovariance()
ott.assert_almost_equal(
    anisotropic_cov[0, 0], math.pi**2 / 3.0, 1e-6, 0.0
)
ott.assert_almost_equal(anisotropic_cov[1, 1], 1.0e-12, 1e-6, 1e-16)
ott.assert_almost_equal(anisotropic_cov[0, 1], 0.0, 0.0, 1e-12)
assert math.isfinite(anisotropic.computeEntropy())

# Without the diagonal factorization the density cannot be recovered when
# both enumerations exceed the budget: report it instead of returning the
# uniform limit.
small, large = 1.0e-6, 1.0e6
rotated_cov = ot.CovarianceMatrix(2)
rotated_cov[0, 0] = 0.5 * (small + large)
rotated_cov[1, 1] = 0.5 * (small + large)
rotated_cov[0, 1] = 0.5 * (small - large)
ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms", 100)
try:
    rotated_needle = otexp.WrappedNormal([0.0, 0.0], rotated_cov, 1.0)
    with ott.assert_raises(RuntimeError):
        try:
            rotated_needle.computePDF([0.3, 0.4])
        except RuntimeError as exc:
            # A Cholesky failure would also raise: check that the intended
            # exception is reached.
            assert "not diagonal" in str(exc)
            raise
finally:
    ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms", lattice_terms)

# Unaffordable quadrature grids throw instead of hanging (2^15 > budget)
big = otexp.WrappedNormal([0.0] * 15, ot.CovarianceMatrix(15))
with ott.assert_raises(RuntimeError):
    big.getCovariance()
with ott.assert_raises(RuntimeError):
    big.computeEntropy()

# The first order of the rule leaves room for its double, so that a convergence
# comparison is always performed when the budget admits two successive orders.
# With the default budget of 2^20 nodes the moments are available up to
# dimension 3, where they converge at the order 64 (64^3 = 262144 nodes): the
# coordinates of a standard wrapped normal on the torus are independent, so the
# diagonal entries are the exact 1D variances and the entropy is the 1D entropy
# three times
three_dim = otexp.WrappedNormal([0.0] * 3, ot.CovarianceMatrix(3))
mean_0, variance_0 = wrapped_moments_1d(0.0, 1.0)
three_cov = three_dim.getCovariance()
ott.assert_almost_equal(three_dim.getMean(), [mean_0] * 3, 1e-12, 1e-14)
for i in range(3):
    ott.assert_almost_equal(three_cov[i, i], variance_0, 1e-10, 0.0)
    for j in range(3):
        if i != j:
            ott.assert_almost_equal(three_cov[i, j], 0.0, 0.0, 1e-10)
one_dim_entropy = otexp.WrappedNormal(
    [0.0], ot.CovarianceMatrix([[1.0]])
).computeEntropy()
ott.assert_almost_equal(three_dim.computeEntropy(), 3.0 * one_dim_entropy, 1e-10, 0.0)

# Dimension 4 needs the same order 64, i.e. 64^4 = 16777216 nodes, above the
# default budget: the failure names the dimension and the key instead of
# returning an unconverged value
four_dim = otexp.WrappedNormal([0.0] * 4, ot.CovarianceMatrix(4))
with ott.assert_raises(RuntimeError):
    try:
        four_dim.getCovariance()
    except RuntimeError as exc:
        assert "WrappedNormal-QuadratureMaximumPoints" in str(exc), str(exc)
        assert "dimension 4" in str(exc), str(exc)
        raise

# A density concentrated in a peak much narrower than the period is integrated
# over the peak: refining the whole period would put every node where the
# density is below the precision, and the mass would be found to be zero
narrow = otexp.WrappedNormal([0.0], ot.CovarianceMatrix([[1.0e-10]]))
# The Fourier series of the moments converges like 1/k^2 only where its
# coefficients decay, which a peak of variance 1e-10 does not do; the limits of
# the point mass are the reference here: the peak is centred on zero, so the mean
# vanishes by symmetry, and the variance is the variance itself up to a wrapping
# tail below exp(-period^2 / (8 variance)) = exp(-1.6e10)
ott.assert_almost_equal(narrow.getMean(), [0.0], 0.0, 1e-12)
ott.assert_almost_equal(narrow.getCovariance()[0, 0], 1.0e-10, 1e-6, 1e-16)
assert math.isfinite(narrow.computeEntropy()), narrow.computeEntropy()

# A peak window which crosses a bound of the fundamental domain is cut at the
# bound, the part beyond it being integrated one period below: moving the whole
# window inside the domain would drop the part of the peak beyond the bound and
# bias the mean of this part by a full period. The case is chosen so that one
# sixth of the mass crosses the bound
straddling_mu = 0.5 * 2.0 * math.pi - 0.1
straddling = otexp.WrappedNormal(
    [straddling_mu], ot.CovarianceMatrix([[1.0e-2]])
)
mean_straddling, variance_straddling = wrapped_moments_1d(straddling_mu, 1.0e-2)
ott.assert_almost_equal(straddling.getMean(), [mean_straddling], 1e-8, 1e-10)
ott.assert_almost_equal(
    straddling.getCovariance()[0, 0], variance_straddling, 1e-8, 1e-12
)
assert math.isfinite(straddling.computeEntropy())
# A peak centred on the bound is the hardest case: the mass is split in two
# half-peaks at -period / 2 and +period / 2, so the mean vanishes and the
# variance is of the order of period^2 / 4, not of sigma^2
centered_on_bound = otexp.WrappedNormal(
    [0.5 * 2.0 * math.pi], ot.CovarianceMatrix([[1.0e-2]])
)
mean_bound, variance_bound = wrapped_moments_1d(0.5 * 2.0 * math.pi, 1.0e-2)
ott.assert_almost_equal(centered_on_bound.getMean(), [mean_bound], 1e-8, 1e-10)
ott.assert_almost_equal(
    centered_on_bound.getCovariance()[0, 0], variance_bound, 1e-8, 1e-10
)

# A tail below the density precision still carries a second-moment contribution
# of order period^2 times its mass when the peak lies close to a bound: with
# period=1e12, mean=period/2-9 and variance=1, the tail beyond +period/2 wraps
# to the other bound and contributes about 1.1e5 to the variance. The window
# must include it; the reference is the exact Gaussian tail moment.
bound_tail_period = 1.0e12
bound_tail = otexp.WrappedNormal(
    [0.5 * bound_tail_period - 9.0],
    ot.CovarianceMatrix([[1.0]]),
    bound_tail_period,
)
tail_q = 0.5 * math.erfc(9.0 / math.sqrt(2.0))
tail_phi = math.exp(-40.5) / math.sqrt(2.0 * math.pi)
tail_mean = 0.5 * bound_tail_period - 9.0 - bound_tail_period * tail_q
tail_variance = (
    1.0
    - 2.0 * bound_tail_period * tail_phi
    + bound_tail_period**2 * (tail_q - tail_q * tail_q)
)
ott.assert_almost_equal(
    bound_tail.getMean(), [tail_mean], 1e-12, 1e-3
)
ott.assert_almost_equal(
    bound_tail.getCovariance()[0, 0], tail_variance, 1e-10, 0.0
)

# The same tail must be integrated for a non-diagonal covariance, where the
# density comes from the ellipsoidal lattice sum rather than the factorized
# marginal: the tail wraps coordinate 1 and couples to coordinate 2 through
# the correlation rho
rho = 0.1
bound_tail_correlated = otexp.WrappedNormal(
    [0.5 * bound_tail_period - 9.0, 0.0],
    ot.CovarianceMatrix([[1.0, rho], [rho, 1.0]]),
    bound_tail_period,
)
bound_tail_covariance = bound_tail_correlated.getCovariance()
ott.assert_almost_equal(
    bound_tail_covariance[0, 0], tail_variance, 1e-10, 0.0
)
ott.assert_almost_equal(
    bound_tail_covariance[0, 1],
    rho * (1.0 - bound_tail_period * tail_phi),
    1e-12,
    1e-12,
)

# The widened tail window respects the node budget: a budget too small to
# resolve it raises instead of returning the truncated covariance
tail_budget = ot.ResourceMap.GetAsUnsignedInteger(
    "WrappedNormal-QuadratureMaximumPoints"
)
try:
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-QuadratureMaximumPoints", 128
    )
    bound_tail_budget = otexp.WrappedNormal(
        [0.5 * bound_tail_period - 9.0],
        ot.CovarianceMatrix([[1.0]]),
        bound_tail_period,
    )
    with ott.assert_raises(RuntimeError):
        bound_tail_budget.getCovariance()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-QuadratureMaximumPoints", tail_budget
    )

# A narrow peak with a huge wrapped mean must be built in coordinates relative
# to the mean: forming mu +/- halfWidth in double precision would round both
# endpoints to mu, give every node a zero weight, and exhaust the grid budget
huge_mean = otexp.WrappedNormal(
    [2.0e17], ot.CovarianceMatrix([[1.0]]), 1.0e18
)
ott.assert_almost_equal(huge_mean.getMean(), [2.0e17], 0.0, 32.0)
ott.assert_almost_equal(huge_mean.getCovariance()[0, 0], 1.0, 1e-8, 0.0)
ott.assert_almost_equal(
    huge_mean.computeEntropy(),
    0.5 * (1.0 + math.log(2.0 * math.pi)),
    1e-8,
    0.0,
)

# A tiny period makes the Fourier frequency overflow: the density is the
# uniform limit 1/period, reached without converting an infinite lattice width
# to an integer
tiny_overflow = otexp.WrappedNormal(
    [0.0], ot.CovarianceMatrix([[1.0]]), 1.0e-308
)
ott.assert_almost_equal(tiny_overflow.computePDF([0.0]), 1.0e308, 1e-12, 0.0)
ott.assert_almost_equal(
    tiny_overflow.computeLogPDF([0.0]), -math.log(1.0e-308), 1e-12, 0.0
)

# The quadrature budget is a genuine resource limit: it must allow the two
# successive orders whose agreement establishes convergence
quadrature_budget = ot.ResourceMap.GetAsUnsignedInteger(
    "WrappedNormal-QuadratureMaximumPoints"
)
try:
    ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-QuadratureMaximumPoints", 8)
    budget_dist = otexp.WrappedNormal(
        [0.0, 0.0], ot.CovarianceMatrix([[1.0, 0.0], [0.0, 1.0]])
    )
    with ott.assert_raises(RuntimeError):
        budget_dist.getCovariance()
    with ott.assert_raises(RuntimeError):
        budget_dist.computeEntropy()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-QuadratureMaximumPoints", quadrature_budget
    )

# A density reduced to its uniform limit by a tiny lattice budget is a budget
# fallback and not the limit of the distribution: the moments and the entropy of
# this limit must not be cached as if they were those of the wrapped variable
lattice_budget = ot.ResourceMap.GetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms")
try:
    ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms", 1)
    fallback_dist = otexp.WrappedNormal(
        [0.3, 0.0], ot.CovarianceMatrix([[1.0, 0.0], [0.0, 1.0]])
    )
    with ott.assert_raises(RuntimeError):
        fallback_dist.getMean()
    with ott.assert_raises(RuntimeError):
        fallback_dist.getCovariance()
    with ott.assert_raises(RuntimeError):
        fallback_dist.computeEntropy()
finally:
    ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-MaxLatticeTerms", lattice_budget)

# A centrally symmetric distribution has an exact zero mean by symmetry, which
# must neither need quadrature nor pass the lattice budget check; the covariance
# still needs the density integral and keeps rejecting the tiny budget
symmetric_dist = otexp.WrappedNormal(
    [0.0, 0.0], ot.CovarianceMatrix([[1.0, 0.0], [0.0, 1.0]]), 2.0 * math.pi
)
symmetric_dist.setMaxLatticeTerms(1)
ott.assert_almost_equal(symmetric_dist.getMean(), [0.0, 0.0], 0.0, 1e-12)
with ott.assert_raises(RuntimeError):
    symmetric_dist.getCovariance()
with ott.assert_raises(RuntimeError):
    symmetric_dist.computeEntropy()

# A wrapped mean on a domain bound is also a symmetry centre: reflection maps
# the wrapped location to itself, so the mean is exact zero without quadrature
bound_symmetric = otexp.WrappedNormal(
    [-math.pi, 0.0],
    ot.CovarianceMatrix([[1.0, 0.0], [0.0, 1.0]]),
    2.0 * math.pi,
)
bound_symmetric.setMaxLatticeTerms(1)
ott.assert_almost_equal(bound_symmetric.getMean(), [0.0, 0.0], 0.0, 0.0)
with ott.assert_raises(RuntimeError):
    bound_symmetric.getCovariance()
with ott.assert_raises(RuntimeError):
    bound_symmetric.computeEntropy()

# Computing the covariance first must leave the exact zero mean of a centered
# distribution unchanged, whichever getter runs first
centered_first = otexp.WrappedNormal(
    [0.0], ot.CovarianceMatrix([[0.25]])
)
centered_first.getCovariance()
assert centered_first.getMean()[0] == 0.0

# The former name of the quadrature budget is kept as a deprecated alias: an
# override of the old key still applies when the new one is left to its default
# value, and the new key wins when both are set
legacy_budget = ot.ResourceMap.GetAsUnsignedInteger(
    "WrappedNormal-GaussHermiteMaximumPoints"
)
try:
    ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-GaussHermiteMaximumPoints", 64)
    legacy_dist = otexp.WrappedNormal(
        [0.0, 0.0], ot.CovarianceMatrix([[1.0, 0.0], [0.0, 1.0]])
    )
    with ott.assert_raises(RuntimeError):
        legacy_dist.getCovariance()
    # The new key is set to a value too small for this distribution and the
    # deprecated one to a value large enough: the new key wins, so the moments
    # are still refused
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-QuadratureMaximumPoints", 64
    )
    ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-GaussHermiteMaximumPoints", 16384)
    with ott.assert_raises(RuntimeError):
        legacy_dist.getCovariance()
    # Conversely, a small deprecated value no longer applies once the new key is
    # set to a value large enough for this distribution
    ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-GaussHermiteMaximumPoints", 64)
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-QuadratureMaximumPoints", 16384
    )
    legacy_dist = otexp.WrappedNormal(
        [0.0, 0.0], ot.CovarianceMatrix([[1.0, 0.0], [0.0, 1.0]])
    )
    legacy_dist.getCovariance()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-GaussHermiteMaximumPoints", legacy_budget
    )
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-QuadratureMaximumPoints", quadrature_budget
    )

# A very small period gives a density far above one, whose exponential
# overflows although the integral of the density converges: the quadrature is
# carried out in the log domain
tiny = otexp.WrappedNormal(
    [0.0, 0.0, 0.0], ot.CovarianceMatrix(3), 1.0e-105
)
tiny_variance = tiny.getCovariance()[0, 0]
assert math.isfinite(tiny_variance), tiny_variance
ott.assert_almost_equal(tiny_variance, 1.0e-210 / 12.0, 1e-3, 0.0)
tiny_entropy = tiny.computeEntropy()
assert math.isfinite(tiny_entropy), tiny_entropy
ott.assert_almost_equal(tiny_entropy, 3.0 * math.log(1.0e-105), 1e-6, 0.0)

# Torus moments: each marginal is a wrapped normal, so the diagonal entries
# agree with the exact 1D Fourier series, and the product case factorizes
diag_cov = ot.CovarianceMatrix(2)
diag_cov[0, 0] = 0.25
diag_cov[1, 1] = 4.0
diag = otexp.WrappedNormal([0.3, -1.0], diag_cov)
mean_0, variance_0 = wrapped_moments_1d(0.3, 0.25)
mean_1, variance_1 = wrapped_moments_1d(-1.0, 4.0)
ott.assert_almost_equal(diag.getMean(), [mean_0, mean_1], 1e-12, 0.0)
diag_covariance = diag.getCovariance()
ott.assert_almost_equal(diag_covariance[0, 0], variance_0, 1e-12, 0.0)
ott.assert_almost_equal(diag_covariance[1, 1], variance_1, 1e-12, 0.0)
ott.assert_almost_equal(diag_covariance[0, 1], 0.0, 0.0, 1e-12)
ott.assert_almost_equal(
    diag.computeEntropy(),
    otexp.WrappedNormal([0.3], ot.CovarianceMatrix([[0.25]])).computeEntropy()
    + otexp.WrappedNormal([-1.0], ot.CovarianceMatrix([[4.0]])).computeEntropy(),
    1e-10,
    0.0,
)
correlated_cov = ot.CovarianceMatrix([[1.0, 0.4], [0.4, 2.0]])
correlated = otexp.WrappedNormal([0.3, -0.7], correlated_cov)
mean_0, variance_0 = wrapped_moments_1d(0.3, 1.0)
mean_1, variance_1 = wrapped_moments_1d(-0.7, 2.0)
ott.assert_almost_equal(correlated.getMean(), [mean_0, mean_1], 1e-12, 0.0)
correlated_covariance = correlated.getCovariance()
ott.assert_almost_equal(correlated_covariance[0, 0], variance_0, 1e-12, 0.0)
ott.assert_almost_equal(correlated_covariance[1, 1], variance_1, 1e-12, 0.0)
assert isinstance(correlated.computeEntropy(), float)
# Monte Carlo cross-check of the correlated covariance
ot.RandomGenerator.SetSeed(0)
correlated_sample = correlated.getSample(20000)
sample_covariance = correlated_sample.computeCovariance()
for i in range(2):
    for j in range(2):
        ott.assert_almost_equal(
            sample_covariance[i, j], correlated_covariance[i, j], 0.06, 0.0
        )

# Default constructor: dimension 2 on the torus
default = otexp.WrappedNormal()
assert default.getDimension() == 2
ott.assert_almost_equal(default.getPeriod(), 2.0 * math.pi, 1e-12, 0.0)

# Entropy: flat case sigma^2 = 9 is close to the uniform entropy log(2 pi)
flat = otexp.WrappedNormal([0.0], ot.CovarianceMatrix([[9.0]]))
ott.assert_almost_equal(flat.computeEntropy(), 1.8377423, 1e-3, 0.0)
# Peaked case sigma^2 = 0.25 matches the unwrapped Gaussian entropy
peaked = otexp.WrappedNormal([0.0], ot.CovarianceMatrix([[0.25]]))
ott.assert_almost_equal(
    peaked.computeEntropy(),
    0.5 * (1.0 + math.log(2.0 * math.pi)) + 0.5 * math.log(0.25),
    1e-6,
    0.0,
)

# Covariance of the wrapped variable against the exact Fourier series:
# it tends to sigma^2 for a weak wrapping and to pi^2/3 in the flat limit
for sigma_value in (0.5, 1.0, 2.0, 5.0, 10.0):
    wrapped = otexp.WrappedNormal(
        [0.0], ot.CovarianceMatrix([[sigma_value**2]])
    )
    _, variance_ref = wrapped_moments_1d(0.0, sigma_value**2)
    ott.assert_almost_equal(
        wrapped.getCovariance()[0, 0], variance_ref, 1e-12, 0.0
    )
ott.assert_almost_equal(peaked.getCovariance()[0, 0], 0.25, 1e-6, 0.0)
ott.assert_almost_equal(flat.getCovariance()[0, 0], math.pi**2 / 3.0, 5e-2, 0.0)
# The result does not depend on the point budget once it is large enough
ot.ResourceMap.SetAsUnsignedInteger("WrappedNormal-QuadratureMaximumPoints", 256)
try:
    wrapped_budget = otexp.WrappedNormal([0.0], ot.CovarianceMatrix([[4.0]]))
    _, variance_ref = wrapped_moments_1d(0.0, 4.0)
    ott.assert_almost_equal(
        wrapped_budget.getCovariance()[0, 0], variance_ref, 1e-12, 0.0
    )
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "WrappedNormal-QuadratureMaximumPoints", quadrature_budget
    )

# High dimension: ellipsoidal lattice sums avoid the premature uniform fallback
d = 8
cov8 = ot.CovarianceMatrix(d)
for i in range(d):
    cov8[i, i] = 9.0
wide8 = otexp.WrappedNormal([0.0] * d, cov8, 2.0 * math.pi)
uniform8 = 1.0 / (2.0 * math.pi) ** d
ott.assert_almost_equal(wide8.computePDF([0.0] * d) / uniform8, 1.19219768, 1e-6, 0.0)

# Persistence through the Study mechanism regenerates the cache
if ot.PlatformInfo.HasFeature("libxml2"):
    file = "study_wrapped_normal.xml"
    study = ot.Study(file)
    study.add("distribution", distribution)
    study.save()
    study = ot.Study(file)
    study.load()
    loaded = otexp.WrappedNormal()
    study.fillObject("distribution", loaded)
    assert loaded == distribution
    ott.assert_almost_equal(
        loaded.computePDF([0.0]), distribution.computePDF([0.0]), 1e-12, 0.0
    )
    assert -math.pi <= loaded.getRealization()[0] <= math.pi
    os.remove(file)

# Clone via Distribution wrapper
dist = ot.Distribution(distribution)
assert dist.getImplementation().getClassName() == "WrappedNormal"

# Distribution validation
ot.RandomGenerator.SetSeed(0)
validation = ott.DistributionValidation(distribution)
validation.skipPDFAtLowerBound()
validation.skipCorrelation()
validation.skipDependenceMeasures()
validation.skipGradient()
validation.skipMoments()
validation.skipDDF()
validation.skipQuantile()
validation.skipProbability()
validation.skipMinimumVolumeLevelSet()
validation.skipMinimumVolumeInterval()
validation.skipConfidenceInterval()
validation.skipInverseSurvival()
validation.skipComplementaryCDF()
validation.skipConditional()
validation.skipTransformation()
validation.skipParameters()
validation.run()

# __repr__ and __str__
assert "WrappedNormal" in repr(distribution)
assert "WrappedNormal" in str(distribution)
