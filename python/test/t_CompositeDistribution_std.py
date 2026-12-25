#! /usr/bin/env python

import math
import pickle

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
f = ot.SymbolicFunction("x", "x^2 + 2 * sin(x)")
distribution = ot.CompositeDistribution(f, ot.Normal())
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", oneRealization)

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
print("oneSample first=", oneSample[0], " last=", oneSample[size - 1])
print("mean=", oneSample.computeMean())
print("covariance=", oneSample.computeCovariance())

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
print("Point= ", point)

# Show PDF and CDF of point
DDF = distribution.computeDDF(point)
print("ddf     =", DDF)
LPDF = distribution.computeLogPDF(point)
print("log pdf= %.12g" % LPDF)
PDF = distribution.computePDF(point)
print("pdf     = %.10g" % PDF)

CDF = distribution.computeCDF(point)
print("cdf= %.12g" % CDF)
CCDF = distribution.computeComplementaryCDF(point)
print("ccdf= %.12g" % CCDF)
Survival = distribution.computeSurvivalFunction(point)
print("survival= %.12g" % Survival)
quantile = distribution.computeQuantile(0.95)
print("quantile=", quantile)
print("cdf(quantile)= %.12g" % distribution.computeCDF(quantile))
quantileTail = distribution.computeQuantile(0.95, True)
print("quantile (tail)=", quantileTail)
CDFTail = distribution.computeComplementaryCDF(quantileTail)
print("cdf (tail)= %.12g" % CDFTail)
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
print("InverseSurvival=", repr(inverseSurvival))
print(
    "Survival(inverseSurvival)=%.6f"
    % distribution.computeSurvivalFunction(inverseSurvival)
)

# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
print("Minimum volume interval=", interval)
print("threshold=", ot.Point(1, threshold))
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
print("Minimum volume level set=", levelSet)
print("beta=", ot.Point(1, beta))
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
print("Bilateral confidence interval=", interval)
print("beta=", ot.Point(1, beta))
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
print("Unilateral confidence interval (lower tail)=", interval)
print("beta=", ot.Point(1, beta))
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
print("Unilateral confidence interval (upper tail)=", interval)
print("beta=", ot.Point(1, beta))

CF = distribution.computeCharacteristicFunction(point[0])
print("characteristic function=(%.6g+%.6gj)" % (CF.real, CF.imag))
LCF = distribution.computeLogCharacteristicFunction(point[0])
print("log characteristic function=(%.6g+%.6gj)" % (LCF.real, LCF.imag))
PDFgr = distribution.computePDFGradient(point)
print("pdf gradient     =", PDFgr)
CDFgr = distribution.computeCDFGradient(point)
print("cdf gradient     =", CDFgr)
mean = distribution.getMean()
print("mean=", mean)
standardDeviation = distribution.getStandardDeviation()
print("standard deviation=", standardDeviation)
skewness = distribution.getSkewness()
print("skewness=", skewness)
kurtosis = distribution.getKurtosis()
print("kurtosis=", kurtosis)
covariance = distribution.getCovariance()
print("covariance=", covariance)
correlation = distribution.getCorrelation()
print("correlation=", correlation)
spearman = distribution.getSpearmanCorrelation()
print("spearman=", spearman)
kendall = distribution.getKendallTau()
print("kendall=", kendall)
parameters = distribution.getParametersCollection()
print("parameters=", parameters)
print("Standard representative=", distribution.getStandardRepresentative())

# Specific to this distribution
antecedent = distribution.getAntecedent()
print("antecedent=", antecedent)
function = distribution.getFunction()
print("function=", function)
newDistribution = ot.CompositeDistribution(function, antecedent)
print("newDistribution=", newDistribution)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipEntropy()  # slow, uses Monte-Carlo
validation.skipRoughness()  # pushforward density has critical-point poles
validation.skipPDFAtLowerBound()  # Testing that the PDF is null at its lower bound if finite is a complex task
validation.setMomentsSamplingSize(100000)
validation.setDomainSamplingSize(100000)
validation.run()

# Check that the PDF is zero where it is given by a fraction with null denominator
pdf = ot.Uniform(-5.0, 5.0).sqr().computePDF(0.0)
assert pdf == 0.0, f"Expected a zero value for the PDF, got PDF={pdf}"

# verify PDF at segment endpoints is correctly computed (not excluded by strict <)
# Increasing function f(x)=x, Uniform(0,1) -> PDF should be 1.0 at both range endpoints
antecedent = ot.Uniform(0.0, 1.0)
f_inc = ot.SymbolicFunction(["x"], ["x"])
d_inc = ot.CompositeDistribution(f_inc, antecedent)
eps = ot.ResourceMap.GetAsScalar("Distribution-DefaultQuantileEpsilon")
lb = antecedent.getRange().getLowerBound()[0] + eps
ub = antecedent.getRange().getUpperBound()[0] - eps
pdf_lb = d_inc.computePDF([f_inc([lb])[0]])
pdf_ub = d_inc.computePDF([f_inc([ub])[0]])
ott.assert_almost_equal(pdf_lb, 1.0)
ott.assert_almost_equal(pdf_ub, 1.0)

# Decreasing function f(x)=1-x, Uniform(0,1) -> PDF should be 1.0 at both range endpoints
f_dec = ot.SymbolicFunction(["x"], ["1-x"])
d_dec = ot.CompositeDistribution(f_dec, antecedent)
pdf_ub2 = d_dec.computePDF([f_dec([lb])[0]])
pdf_lb2 = d_dec.computePDF([f_dec([ub])[0]])
ott.assert_almost_equal(pdf_ub2, 1.0)
ott.assert_almost_equal(pdf_lb2, 1.0)

# Equality tests
d1 = ot.CompositeDistribution(f, ot.Normal())
assert d1 == distribution, "same function and antecedent should be equal"
assert not (d1 != distribution), "same should not be different"
f2 = ot.SymbolicFunction("x", "x^3")
d2 = ot.CompositeDistribution(f2, ot.Normal())
assert not (d1 == d2), "different function should not be equal"
assert d1 != d2, "different function should be different"
d3 = ot.CompositeDistribution(f, ot.Uniform())  # different antecedent
assert not (d1 == d3), "different antecedent should not be equal"

# Nesting composite distributions composes the functions and keeps a
# non-composite antecedent, see issue #1479
g = ot.SymbolicFunction(["x"], ["sin(x) + cos(x)"])
h = ot.SymbolicFunction(["x"], ["x^3"])
distY = ot.CompositeDistribution(g, ot.Normal(1.0, 0.5))
distZ = ot.CompositeDistribution(h, distY)
antecedent_class = distZ.getAntecedent().getImplementation().getClassName()
assert antecedent_class != "CompositeDistribution", "antecedent not composite"
# for increasing h, F_Z(z) = F_Y(h^-1(z))
z = 2.0
hinv = z ** (1.0 / 3.0)
ott.assert_almost_equal(distZ.computeCDF([z]), distY.computeCDF([hinv]))
# same law as the explicitly composed version
expected = ot.CompositeDistribution(
    ot.ComposedFunction(h, distY.getFunction()), distY.getAntecedent()
)
ott.assert_almost_equal(distZ.computeCDF([1.2]), expected.computeCDF([1.2]))
ott.assert_almost_equal(distZ.computePDF([1.2]), expected.computePDF([1.2]))

# solver precision is rescaled to the range of the flattened, non-composite
# antecedent, so that a large-scale inner transformation does not leave a
# solver precision scaled to the outer composite range, see issue #1479
smallAnt = ot.Uniform(0.0, 1e-3)
bigAnt = ot.CompositeDistribution(ot.SymbolicFunction(["x"], ["1e6 * x"]), smallAnt)
assert (
    bigAnt.getRange().getUpperBound()[0] > 10.0
), "a relatively large range was expected"
scaled = ot.CompositeDistribution(ot.SymbolicFunction(["x"], ["x"]), bigAnt)
scale = ot.ResourceMap.GetAsScalar("CompositeDistribution-SolverEpsilon")
anteRange = scaled.getAntecedent().getRange()
offset = scale * (anteRange.getUpperBound()[0] - anteRange.getLowerBound()[0])
ott.assert_almost_equal(scaled.getSolver().getAbsoluteError(), offset, 1e-12, 1e-12)
# the flattened law is Y = 1e6 * U with U uniform on [0, 1e-3]
for y in [250.0, 500.0, 750.0]:
    ott.assert_almost_equal(scaled.computeCDF([y]), y / 1000.0, 1e-8, 1e-4)
# Copy constructor and assignment
d_copy = ot.CompositeDistribution(d1)
assert d_copy == d1, "copy constructor should preserve equality"
d_assign = ot.CompositeDistribution(d_copy)
d_assign.setFunction(f2)
assert d_assign != d1, "setFunction should update the distribution"

# Constructor argument checks
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(
        ot.SymbolicFunction(["x", "y"], ["x+y"]), ot.Normal()
    )  # wrong input dim
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(
        ot.SymbolicFunction("x", ["x", "x^2"]), ot.Normal()
    )  # wrong output dim
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(
        ot.SymbolicFunction("x", "x^2"), ot.Normal(2)
    )  # wrong antecedent dim

# Analytic reference: x^2 with X~N(0,1) is exactly a Chi2(1) distribution
# (up to numerical precision of the truncated antecedent range)
f_sq = ot.SymbolicFunction("x", "x^2")
d_sq = ot.CompositeDistribution(f_sq, ot.Normal())
chi2 = ot.ChiSquare(1.0)
for x_point in [0.1, 0.5, 1.0, 2.0, 4.0]:
    ott.assert_almost_equal(
        d_sq.computePDF(x_point), chi2.computePDF(x_point), 1e-5, 1e-5
    )
    ott.assert_almost_equal(
        d_sq.computeCDF(x_point), chi2.computeCDF(x_point), 1e-5, 1e-5
    )
    ott.assert_almost_equal(
        d_sq.computeSurvivalFunction(x_point),
        chi2.computeSurvivalFunction(x_point),
        1e-5,
        1e-5,
    )
ott.assert_almost_equal(d_sq.getMean()[0], chi2.getMean()[0], 1e-4, 1e-4)
ott.assert_almost_equal(
    d_sq.getStandardDeviation()[0], chi2.getStandardDeviation()[0], 1e-4, 1e-4
)
ott.assert_almost_equal(d_sq.getSkewness()[0], chi2.getSkewness()[0], 1e-4, 1e-4)
ott.assert_almost_equal(d_sq.getKurtosis()[0], chi2.getKurtosis()[0], 1e-4, 1e-4)

# Analytic reference: exp(x) with X~N(0,1) is exactly a LogNormal(0,1)
f_exp = ot.SymbolicFunction("x", "exp(x)")
d_exp = ot.CompositeDistribution(f_exp, ot.Normal())
logn = ot.LogNormal(0.0, 1.0)
ott.assert_almost_equal(d_exp.getMean()[0], logn.getMean()[0], 1e-4, 1e-4)
ott.assert_almost_equal(
    d_exp.getStandardDeviation()[0], logn.getStandardDeviation()[0], 1e-4, 1e-4
)

# Analytic reference: identity with X~N(0,1) is exactly N(0,1)
f_id = ot.SymbolicFunction("x", "x")
d_id = ot.CompositeDistribution(f_id, ot.Normal())
norm = ot.Normal()
for x_point in [-2.0, -1.0, 0.0, 1.0, 2.0]:
    ott.assert_almost_equal(
        d_id.computePDF(x_point), norm.computePDF(x_point), 1e-5, 1e-5
    )
    ott.assert_almost_equal(
        d_id.computeCDF(x_point), norm.computeCDF(x_point), 1e-5, 1e-5
    )
    ott.assert_almost_equal(
        d_id.computeQuantile(0.75)[0], norm.computeQuantile(0.75)[0], 1e-5, 1e-5
    )

# getSingularities: must return images of critical points (where f'=0)
# x^2: f'(x)=2x=0 at x=0, singularity at y=f(0)=0
sing = d_sq.getSingularities()
ott.assert_almost_equal(sing.getSize(), 1)
ott.assert_almost_equal(sing[0], 0.0)

# x^3-3x: f'(x)=3x^2-3=0 at x=+/-1, singularities at y=f(-1)=2, y=f(1)=-2
f_pl = ot.SymbolicFunction("x", "x^3 - 3*x")
d_pl = ot.CompositeDistribution(f_pl, ot.Normal())
sing_pl = d_pl.getSingularities()
ott.assert_almost_equal(sing_pl.getSize(), 2)
ott.assert_almost_equal(sing_pl, [-2.0, 2.0])  # sorted ascending

# sin: f'(x)=cos(x)=0 at pi/2, 3pi/2, singularities at y=...=+/-1
f_sin = ot.SymbolicFunction("x", "sin(x)")
d_sin = ot.CompositeDistribution(f_sin, ot.Uniform(0, 2 * math.pi))
sing_sin = d_sin.getSingularities()
ott.assert_almost_equal(sing_sin.getSize(), 2)
ott.assert_almost_equal(sing_sin, [-1.0, 1.0])

# exp: f'(x)=exp(x)>0 everywhere, no critical points, empty singularities
sing_exp = d_exp.getSingularities()
ott.assert_almost_equal(sing_exp.getSize(), 0)

# identity: f'(x)=1, no critical points, empty singularities
sing_id = d_id.getSingularities()
ott.assert_almost_equal(sing_id.getSize(), 0)

# Explicit partition: a refinement point inside a monotonic region is not a
# singularity. Here identity g(x)=x with an extra bound at 0 (not a critical
# point), so the singularities must stay empty.
d_id_expl = ot.CompositeDistribution(
    f_id, ot.Normal(), [-1.0, 0.0, 1.0], [-1.0, 0.0, 1.0]
)
sing_id_expl = d_id_expl.getSingularities()
ott.assert_almost_equal(sing_id_expl.getSize(), 0)

# Stationary critical point: g(x)=x^3 on [-1,0,1], derivative 3x^2=0 at x=0.
# With antecedent PDF positive near 0, the push-forward PDF diverges at y=0.
f_cube = ot.SymbolicFunction("x", "x^3")
d_cube = ot.CompositeDistribution(
    f_cube, ot.Normal(), [-1.0, 0.0, 1.0], [-1.0, 0.0, 1.0]
)
sing_cube = d_cube.getSingularities()
ott.assert_almost_equal(sing_cube.getSize(), 1)
ott.assert_almost_equal(sing_cube[0], 0.0)

# Explicit partition with a constant segment: g(x)=max(x,0) on Uniform(-1,1)
# maps the half-mass below 0 to the single value 0, creating an atom there.
f_pos = ot.SymbolicFunction("x", "max(x, 0)")
d_pos = ot.CompositeDistribution(
    f_pos, ot.Uniform(-1.0, 1.0), [-1.0, 0.0, 1.0], [0.0, 0.0, 1.0]
)
ott.assert_almost_equal(d_pos.computeProbability(ot.Interval([0.0], [0.0])), 0.5)
ott.assert_almost_equal(d_pos.computeProbability(ot.Interval([-0.1], [0.1])), 0.55)
ott.assert_almost_equal(d_pos.computeProbability(ot.Interval([-1.0], [0.0])), 0.5)
ott.assert_almost_equal(d_pos.computeProbability(ot.Interval([0.5], [1.0])), 0.25)
ott.assert_almost_equal(d_pos.getSingularities(), [0.0])
ott.assert_almost_equal(d_pos.computeCDF(0.0), 0.5)

# Discrete antecedent: atoms at partition boundaries should be counted correctly.
# X takes values -1, 0, 1 with equal probability 1/3. g(x)=x^2.
# Y takes values 0 (from X=0), 1 (from X=-1,1) with probabilities 1/3, 2/3.
disc = ot.UserDefined([[-1.0], [0.0], [1.0]], [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0])
f_sq = ot.SymbolicFunction("x", "x^2")
d_disc = ot.CompositeDistribution(f_sq, disc, [-1.0, 0.0, 1.0], [1.0, 0.0, 1.0])
# P(Y=0) = P(X=0) = 1/3
ott.assert_almost_equal(d_disc.computeProbability(ot.Interval([0.0], [0.0])), 1.0 / 3.0)
# P(Y=1) = P(X=-1) + P(X=1) = 2/3
ott.assert_almost_equal(d_disc.computeProbability(ot.Interval([1.0], [1.0])), 2.0 / 3.0)
# P(0 <= Y <= 1) = 1
ott.assert_almost_equal(d_disc.computeProbability(ot.Interval([0.0], [1.0])), 1.0)
# Singularity at y=0 (from X=0, derivative 2x=0, direction change)
sing_disc = d_disc.getSingularities()
ott.assert_almost_equal(sing_disc.getSize(), 1)
ott.assert_almost_equal(sing_disc[0], 0.0)

# Discrete antecedent with atom at internal partition bound (not endpoint).
# X in {-2, -1, 0, 1, 2} with equal prob 0.2. g(x)=x^3. Partition [-2, -1, 1, 2].
# Y in {-8, -1, 0, 1, 8}. Atom at y=-1 (X=-1), y=0 (X=0), y=1 (X=1).
disc2 = ot.UserDefined([[-2.0], [-1.0], [0.0], [1.0], [2.0]], [0.2] * 5)
f_cube = ot.SymbolicFunction("x", "x^3")
d_disc2 = ot.CompositeDistribution(
    f_cube, disc2, [-2.0, -1.0, 1.0, 2.0], [-8.0, -1.0, 1.0, 8.0]
)
# P(Y=-1) = P(X=-1) = 0.2
ott.assert_almost_equal(d_disc2.computeProbability(ot.Interval([-1.0], [-1.0])), 0.2)
# P(Y=1) = P(X=1) = 0.2
ott.assert_almost_equal(d_disc2.computeProbability(ot.Interval([1.0], [1.0])), 0.2)
# Endpoint atoms must be counted exactly once (review #3311):
# P([-8,-1]) = P(X=-2) + P(X=-1) = 0.4
ott.assert_almost_equal(d_disc2.computeProbability(ot.Interval([-8.0], [-1.0])), 0.4)
# P([-1,0.5]) = P(X=-1) + P(X=0) = 0.4
ott.assert_almost_equal(d_disc2.computeProbability(ot.Interval([-1.0], [0.5])), 0.4)
# P([0,1]) for d_disc is 1.0 from exact segment masses (no Clip01 hiding)
ott.assert_almost_equal(d_disc.computeProbability(ot.Interval([0.0], [1.0])), 1.0)
# Continuous endpoint: identity with explicit partition must not include the
# full left segment when the interval starts at the shared bound
d_id_expl2 = ot.CompositeDistribution(
    f_id, ot.Normal(), [-1.0, 0.0, 1.0], [-1.0, 0.0, 1.0]
)
ott.assert_almost_equal(
    d_id_expl2.computeProbability(ot.Interval([0.0], [0.5])),
    norm.computeProbability(ot.Interval([0.0], [0.5])),
    1e-6,
    1e-8,
)

# computePDF at a singularity must be finite: the singularities are points
# where the PDF is undefined/infinite, but the solver-based summation keeps
# the result finite in double precision
pdf_sing = d_sq.computePDF(0.0)
assert pdf_sing == 0.0, f"x^2 PDF at singularity should vanish, got {pdf_sing}"

# computeProbability: segment-wise summation avoids GK divergence at singular endpoints
# x^2 P[0,1] = P(-1<=X<=1) for X~N(0,1)
p_sq = d_sq.computeProbability(ot.Interval([0.0], [1.0]))
ott.assert_almost_equal(
    p_sq, norm.computeProbability(ot.Interval([-1.0], [1.0])), 1e-6, 1e-8
)

# Full range probability should be 1.0
p_full = d_sin.computeProbability(ot.Interval([-2.0], [2.0]))
ott.assert_almost_equal(p_full, 1.0, 1e-3, 0.0)

# Inverted or degenerate intervals give probability 0
ott.assert_almost_equal(d_sq.computeProbability(ot.Interval([1.0], [0.0])), 0.0)
ott.assert_almost_equal(d_sq.computeProbability(ot.Interval([1.0], [1.0])), 0.0)

# Intervals lying outside the range give probability 0
ott.assert_almost_equal(d_sq.computeProbability(ot.Interval([100.0], [200.0])), 0.0)
ott.assert_almost_equal(d_sq.computeProbability(ot.Interval([-10.0], [-5.0])), 0.0)

# computeProbability must be consistent with the CDF: P(-inf, x] == CDF(x)
for x_point in [-1.0, 0.0, 1.0, 2.0]:
    p_interval = d_sq.computeProbability(ot.Interval([-1e6], [x_point]))
    ott.assert_almost_equal(p_interval, d_sq.computeCDF(x_point), 1e-6, 1e-8)

# Sub-additivity and total mass
p_mid = d_sq.computeProbability(ot.Interval([0.0], [2.0]))
p_tail = d_sq.computeProbability(ot.Interval([2.0], [1e6]))
ott.assert_almost_equal(p_mid + p_tail, 1.0, 1e-6, 1e-8)

# sin P[-1,0] = 0.5 (half the support maps to [-1,0])
p_sin1 = d_sin.computeProbability(ot.Interval([-1.0], [0.0]))
ott.assert_almost_equal(p_sin1, 0.5, 1e-3, 0.0)

# sin P[0.5,1] = 1/3 (arcsine-symmetric)
p_sin2 = d_sin.computeProbability(ot.Interval([0.5], [1.0]))
ott.assert_almost_equal(p_sin2, 1.0 / 3.0, 1e-3, 0.0)

# sin P[-0.99,-0.5] should be finite and strictly below 1 (the old GK bug gave 1.0)
p_sin3 = d_sin.computeProbability(ot.Interval([-0.99], [-0.5]))
assert p_sin3 > 0.0 and p_sin3 < 1.0, f"sin P[-0.99,-0.5]={p_sin3} should be in (0,1)"

# computePDF must sum to 1 when integrated over its full range:
# PDF at 0.5 for sin: 2 preimages, each with |cos(x)|=sqrt(3)/2, pdf=1/(2pi)*(2/|cos|)=4/(2pi sqrt(3))
ott.assert_almost_equal(
    d_sin.computePDF(0.5),
    4.0 / (2.0 * (2.0 * math.pi) * (math.sqrt(3.0) / 2.0)),
    1e-4,
    1e-3,
)

# Entropy of exp(N(0,1)) should be finite and close to the LogNormal analytic value
entropy_analytic = logn.computeEntropy()
e_exp = d_exp.computeEntropy()
assert e_exp < 10.0, f"exp(N(0,1)) entropy={e_exp} should be finite"
ott.assert_almost_equal(e_exp, entropy_analytic, 1e-2, 1e-2)

# Realizations must lie within the range
sample_sq = d_sq.getSample(1000)
lower = sample_sq.getMin()[0]
upper = sample_sq.getMax()[0]
assert lower >= 0.0, f"x^2 realizations must be non-negative, got {lower}"
assert sample_sq.computeMean()[0] > 0.0, "x^2 sample mean should be positive"

# Minimum volume interval must have the requested marginal probability (exactly)
interval_mvi, marginal = d_sq.computeMinimumVolumeIntervalWithMarginalProbability(0.95)
ott.assert_almost_equal(d_sq.computeProbability(interval_mvi), 0.95, 1e-2, 1e-3)

# PDF must be zero outside the range
ott.assert_almost_equal(d_sq.computePDF(-1.0), 0.0)
ott.assert_almost_equal(d_id.computePDF(100.0), 0.0)

# CDF must be 0/1 outside the range
ott.assert_almost_equal(d_id.computeCDF(-100.0), 0.0)
ott.assert_almost_equal(d_id.computeCDF(100.0), 1.0)

# Check the antecedent and function accessors
antecedent = distribution.getAntecedent()
function = distribution.getFunction()
x_ant = antecedent.getMean()[0]
ott.assert_almost_equal(function(ot.Point([x_ant]))[0], f(ot.Point([x_ant]))[0])

# setAntecedent / setFunction must recompute singularities and range
d_mut = ot.CompositeDistribution(f_sq, ot.Normal())
d_mut.setAntecedent(ot.Normal(2.0, 1.0))
ott.assert_almost_equal(d_mut.getMean()[0], chi2.getMean()[0] + 4.0, 1e-2, 1e-2)
d_mut.setFunction(f_id)
ott.assert_almost_equal(d_mut.getMean()[0], 2.0, 1e-3, 1e-3)
# setFunction to a function with no critical points removes singularities
d_mut.setFunction(f_exp)
ott.assert_almost_equal(d_mut.getSingularities().getSize(), 0)

# setSolver changes the solver
d_solv = ot.CompositeDistribution(f_sin, ot.Uniform(0.0, 2 * math.pi))
brent = ot.Brent(1e-4, 1e-6, 1e-6)
d_solv.setSolver(brent)
ott.assert_almost_equal(d_solv.getSolver().getAbsoluteError(), brent.getAbsoluteError())
ott.assert_almost_equal(d_solv.getSolver().getRelativeError(), brent.getRelativeError())
ott.assert_almost_equal(d_solv.computeCDF(0.0), d_sin.computeCDF(0.0), 1e-6, 1e-8)
ott.assert_almost_equal(d_solv.computeCDF(0.0), d_sin.computeCDF(0.0), 1e-6, 1e-8)

# Serialization round trip
d_ser = pickle.loads(pickle.dumps(d_sq))
ott.assert_almost_equal(d_ser.getSingularities(), d_sq.getSingularities())
ott.assert_almost_equal(d_ser.computeCDF(1.0), d_sq.computeCDF(1.0), 1e-8, 1e-8)

# Composite chain: mean of g(U) with U~Uniform(0,1), g(x)=x^3 = integral x^3 = 1/4
d_uni = ot.CompositeDistribution(ot.SymbolicFunction("x", "x^3"), ot.Uniform(0.0, 1.0))
ott.assert_almost_equal(d_uni.getMean()[0], 0.25, 1e-4, 1e-4)

# Support on a negative range: g(x) = x^3 - 3x on x in [-2, 2] has range [-2, 2] and
# its PDF must vanish outside
d_neg = ot.CompositeDistribution(f_pl, ot.Uniform(-2.0, 2.0))
range_neg = d_neg.getRange()
ott.assert_almost_equal(range_neg.getLowerBound()[0], -2.0)
ott.assert_almost_equal(range_neg.getUpperBound()[0], 2.0)
ott.assert_almost_equal(d_neg.computePDF(-3.0), 0.0)
ott.assert_almost_equal(d_neg.computePDF(3.0), 0.0)

# A very wide antecedent range must not degrade the solver absolute tolerance,
# see issue #3517
eps = ot.SpecFunc.ScalarEpsilon
q = ot.TruncatedDistribution(
    ot.Gumbel(1013.0, 558.0), eps, ot.TruncatedDistribution.LOWER
)
k = ot.TruncatedDistribution(
    ot.Normal(30.0, 7.5), eps, ot.TruncatedDistribution.LOWER
)
ratio = q / k
assert ratio.getRange().getUpperBound()[0] > 1.0e10
h_pow = ratio**0.6
h_comp = ot.CompositeDistribution(ot.SymbolicFunction("x", "x^0.6"), ratio)
solver_epsilon = ot.ResourceMap.GetAsScalar("CompositeDistribution-SolverEpsilon")
assert h_comp.getSolver().getAbsoluteError() <= solver_epsilon * (1.0 + 1e-12)
h_ref = (0.6 * (q.log() - k.log())).exp()
for x in [1.0, 10.0, 50.0]:
    ott.assert_almost_equal(
        h_pow.computeCDF(x), h_ref.computeCDF(x), 1e-6, 1e-6
    )
    ott.assert_almost_equal(
        h_pow.computePDF(x), h_ref.computePDF(x), 1e-6, 1e-6
    )

# A function which is not monotone between two consecutive zeros of its
# derivative used to get a single monotonicity interval and was integrated
# silently as if it were monotone over its whole range: the partition is now
# checked and the constructor rejected, see issue #3501
sawtooth = ot.SymbolicFunction("x", "x - floor(x)")
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(sawtooth, ot.Normal())
# A function which decreases between two consecutive zeros of its derivative
# is rejected as well, here through a downward jump at the origin
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(ot.SymbolicFunction("x", "x - 2 * (x > 0)"), ot.Normal())
# The tolerance of the monotonicity check is controlled by a ResourceMap key
ot.ResourceMap.SetAsScalar("CompositeDistribution-MonotonicityEpsilon", 10.0)
try:
    ot.CompositeDistribution(sawtooth, ot.Normal())
finally:
    ot.ResourceMap.SetAsScalar("CompositeDistribution-MonotonicityEpsilon", 1.0e-12)
# A monotone function whose derivative vanishes without changing sign is
# accepted: x + sin(x) has a zero slope at the odd multiples of pi
d_inflection = ot.CompositeDistribution(
    ot.SymbolicFunction("x", "x + sin(x)"), ot.Uniform(0.0, 4.0 * math.pi)
)
inflectionRange = d_inflection.getRange()
ott.assert_almost_equal(inflectionRange.getLowerBound()[0], 0.0, 1e-10, 1e-10)
ott.assert_almost_equal(
    inflectionRange.getUpperBound()[0], 4.0 * math.pi, 1e-10, 1e-10
)
# A non-differentiable extremum such as abs(x) is located as well: the image
# of a normal variable is the folded normal
d_abs = ot.CompositeDistribution(ot.SymbolicFunction("x", "abs(x)"), ot.Normal())
reference = ot.Normal()
for y in [0.5, 1.0, 2.0]:
    expectedCDF = reference.computeCDF(y) - reference.computeCDF(-y)
    expectedPDF = reference.computePDF(y) + reference.computePDF(-y)
    ott.assert_almost_equal(d_abs.computeCDF(y), expectedCDF, 1e-12, 1e-12)
    ott.assert_almost_equal(d_abs.computePDF(y), expectedPDF, 1e-12, 1e-12)

# A function which is constant on a set of positive probability is rejected:
# the image distribution would have an atom, and a CompositeDistribution is
# defined for a continuous image distribution only
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(ot.SymbolicFunction("x", "max(x, 0)"), ot.Normal())

# A function which is piecewise constant with jumps is rejected as well: its
# image distribution would have a gap in its support. Here the derivative
# vanishes everywhere, which no monotone function can do while going from -8 to
# 7 over the range of the antecedent
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(
        ot.SymbolicFunction("x", "floor(x)"), ot.Uniform(-8.0, 8.0)
    )

# The paranoid check is on by default and can be disabled for a function known
# to be nice, which gives the behaviour and the cost of the previous versions
assert ot.ResourceMap.GetAsBool("CompositeDistribution-Paranoid")
ot.ResourceMap.SetAsBool("CompositeDistribution-Paranoid", False)
try:
    d_naive = ot.CompositeDistribution(sawtooth, ot.Normal())
finally:
    ot.ResourceMap.SetAsBool("CompositeDistribution-Paranoid", True)
# Without any check the sawtooth is integrated as if it were monotone over the
# whole range of the antecedent: the result is meaningless, but it is the
# responsibility of the user who disabled the check
ott.assert_almost_equal(d_naive.getRange().getLowerBound()[0], 0.35, 1e-2, 0.0)

# The two modes give the same partition for a function known to be nice: the
# values of the distribution are the same to the solver precision
ot.ResourceMap.SetAsBool("CompositeDistribution-Paranoid", False)
try:
    d_naive = ot.CompositeDistribution(f, ot.Normal())
finally:
    ot.ResourceMap.SetAsBool("CompositeDistribution-Paranoid", True)
for x in [0.0, 1.0, 2.0, 5.0, 10.0]:
    ott.assert_almost_equal(d_naive.computeCDF(x), distribution.computeCDF(x), 1e-12, 1e-12)
    ott.assert_almost_equal(d_naive.computePDF(x), distribution.computePDF(x), 1e-12, 1e-12)

# The resolution of the check is a probability of the antecedent: a flat part of
# smaller probability is ignored, which admits an atom of this magnitude
ot.ResourceMap.SetAsScalar("CompositeDistribution-ParanoidDelta", 0.5)
try:
    ot.CompositeDistribution(ot.SymbolicFunction("x", "max(x, 0)"), ot.Normal())
finally:
    ot.ResourceMap.SetAsScalar("CompositeDistribution-ParanoidDelta", 1.0e-14)

# A tiny resolution does not overflow the computation of the repair budget: a
# function which needs no repair is accepted, and its values are exact
ot.ResourceMap.SetAsScalar("CompositeDistribution-ParanoidDelta", 1.0e-310)
try:
    d_tiny_delta = ot.CompositeDistribution(
        ot.SymbolicFunction("x", "x"), ot.Uniform(0.0, 1.0)
    )
    ott.assert_almost_equal(d_tiny_delta.computeCDF(0.5), 0.5, 1e-12, 1e-12)
finally:
    ot.ResourceMap.SetAsScalar("CompositeDistribution-ParanoidDelta", 1.0e-14)

# The square of a distribution is built by the arithmetic method from the
# partition it knows analytically, without the numerical search of the
# two-argument constructor: with X ~ Uniform(-1, 2), Y = X^2 has the cumulative
# distribution function F_Y(y) = 2 * sqrt(y) / 3 for y in [0, 1] and
# F_Y(y) = (sqrt(y) + 1) / 3 for y in [1, 4]
antecedent_sqr = ot.Uniform(-1.0, 2.0)
d_sqr = antecedent_sqr.sqr()
for y in [0.0, 0.25, 1.0, 2.0, 3.5, 4.0]:
    expected = 2.0 * math.sqrt(y) / 3.0 if y <= 1.0 else (math.sqrt(y) + 1.0) / 3.0
    ott.assert_almost_equal(d_sqr.computeCDF(y), expected, 1e-12, 1e-12)
# The result is the same as the one of the checked two-argument constructor, to
# the precision of its search of the extremum
d_slow = ot.CompositeDistribution(ot.SymbolicFunction("x", "x^2"), antecedent_sqr)
for y in [0.0, 0.25, 0.5, 1.5, 2.0, 3.5]:
    ott.assert_almost_equal(d_sqr.computeCDF(y), d_slow.computeCDF(y), 1e-8, 1e-8)
    ott.assert_almost_equal(d_sqr.computePDF(y), d_slow.computePDF(y), 1e-8, 1e-8)
# At y = 1, the image of the branch [-1, 0] by the checked constructor, the
# slow path excludes the endpoint x = -1 because its partition stops at the
# slightly shrunk lower bound of the range, whereas the analytic partition
# carries it: the exact density is 1 / (3 sqrt(1)) = 1 / 3
ott.assert_almost_equal(d_sqr.computePDF(1.0), 1.0 / 3.0, 1e-12, 1e-12)

# The partition of the arithmetic method starts at the exact lower bound of the
# antecedent, where the branch x -> x^2 of the negative abscissas begins: it is
# part of the saved state, and a save/load round trip does not rebuild it from
# the slightly shrunk numerical range of the antecedent
d_supplied = ot.Uniform(-1.0, 2.0).sqr()
reference_pdf = d_supplied.computePDF(1.0)
ott.assert_almost_equal(reference_pdf, 1.0 / 3.0, 1e-12, 1e-12)
d_round_trip = pickle.loads(pickle.dumps(d_supplied))
ott.assert_almost_equal(d_round_trip.computePDF(1.0), reference_pdf, 1e-12, 1e-12)
ott.assert_almost_equal(d_round_trip.computeCDF(0.5), d_supplied.computeCDF(0.5), 1e-12, 1e-12)

# A change of solver keeps the partition given to the four-argument constructor:
# the solver inverts the function and locates the zeros of its derivative, it
# does not decide where the monotonicity intervals begin
d_four = ot.CompositeDistribution(
    ot.SymbolicFunction("x", "x^2"),
    ot.Uniform(-1.0, 2.0),
    [-1.0, 0.0, 2.0],
    [1.0, 0.0, 4.0],
)
four_pdf = d_four.computePDF(1.0)
ott.assert_almost_equal(four_pdf, 1.0 / 3.0, 1e-12, 1e-12)
d_four.setSolver(ot.Bisection(1e-12, 1e-14, 1e-14))
ott.assert_almost_equal(d_four.computePDF(1.0), four_pdf, 1e-12, 1e-12)
ott.assert_almost_equal(d_four.computeCDF(1.0), 2.0 / 3.0, 1e-12, 1e-12)

# A setter which rejects its input leaves the previous distribution usable: the
# candidate state is only committed once its partition has been built, so a
# second call with the same rejected function is checked again instead of being
# silently accepted
d_guard = ot.CompositeDistribution(ot.SymbolicFunction("x", "x"), ot.Uniform(-1.0, 1.0))
guard_cdf = d_guard.computeCDF(0.0)
guard_range = d_guard.getRange()
with ott.assert_raises(TypeError):
    d_guard.setFunction(ot.SymbolicFunction("x", "max(x, 0)"))
ott.assert_almost_equal(d_guard.computeCDF(0.0), guard_cdf, 0.0, 1e-15)
ott.assert_almost_equal(
    d_guard.getRange().getLowerBound()[0],
    guard_range.getLowerBound()[0],
    0.0,
    1e-15,
)
ott.assert_almost_equal(
    guard_range.getUpperBound()[0],
    d_guard.getRange().getUpperBound()[0],
    0.0,
    1e-15,
)
ott.assert_almost_equal(d_guard.getFunction()([0.5])[0], 0.5, 0.0, 1e-15)
with ott.assert_raises(TypeError):
    d_guard.setFunction(ot.SymbolicFunction("x", "max(x, 0)"))
# The same holds for the antecedent, the parameter setters and the solver
d_guard2 = ot.CompositeDistribution(ot.SymbolicFunction("x", "max(x, 0)"), ot.Uniform(1.0, 2.0))
ott.assert_almost_equal(d_guard2.computeCDF(1.5), 0.5, 1e-9, 1e-9)
with ott.assert_raises(TypeError):
    d_guard2.setAntecedent(ot.Uniform(-1.0, 1.0))
assert d_guard2.getAntecedent() == ot.Uniform(1.0, 2.0)
ott.assert_almost_equal(d_guard2.computeCDF(1.5), 0.5, 1e-9, 1e-9)
with ott.assert_raises(TypeError):
    d_guard2.setParameter(ot.Point([-1.0, 1.0]))
ott.assert_almost_equal(d_guard2.computeCDF(1.5), 0.5, 1e-9, 1e-9)

# An extremum which falls exactly on a split point of the derivative grid is
# kept: on the symmetric range of a uniform antecedent, the midpoint of the
# range is a split point, where the derivative of x^2 vanishes. The two cells
# around it have a zero at one of their bounds and are skipped by the search of
# the zeros, so the extremum has to be retained from the signs of the derivative
# on its two sides. This holds whatever the number of subintervals, the
# midpoint being on the grid for an even one and the extremum being located by
# the search of the zeros otherwise
step_number = ot.ResourceMap.GetAsUnsignedInteger("CompositeDistribution-StepNumber")
try:
    for step in [1, 2, 4]:
        ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", step)
        d_grid = ot.CompositeDistribution(ot.SymbolicFunction("x", "x^2"), ot.Uniform(-1.0, 1.0))
        for y in [0.0, 0.25, 0.5, 1.0]:
            ott.assert_almost_equal(d_grid.computeCDF(y), math.sqrt(y), 1e-10, 1e-10)
finally:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", step_number)

# A root of the derivative within the partition resolution of a grid split
# replaces that split point: here the maximum of -100 (x - x0)^2 lies a
# quarter of the resolution after a grid split. Dropping the root would treat
# the whole range as monotone and return 1 instead of the exact probability
xMin = 1.0e-12
xMax = 1.0 - 1.0e-12
resolution = (
    ot.ResourceMap.GetAsScalar("CompositeDistribution-SolverEpsilon") * (xMax - xMin)
)
gridSplit = xMin + (xMax - xMin) / 11.0
nearSplit = gridSplit + 0.25 * resolution
quadratic = ot.SymbolicFunction("x", f"-100.0 * (x - {nearSplit!r})^2")
try:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", 10)
    d_near_split = ot.CompositeDistribution(quadratic, ot.Uniform(0.0, 1.0))
finally:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", step_number)
for y in [-0.1, -0.01, -0.001]:
    expectedCDF = 1.0 - 2.0 * math.sqrt(-y / 100.0)
    ott.assert_almost_equal(d_near_split.computeCDF(y), expectedCDF, 1e-9, 1e-9)

# A root of the derivative within the partition resolution of an outer bound
# keeps that bound next to it: dropping either would lose the antecedent
# probability of the removed cell
solver_epsilon_default = ot.ResourceMap.GetAsScalar(
    "CompositeDistribution-SolverEpsilon"
)
outer_root = ot.SymbolicFunction("x", "-100.0 * (x - 0.025)^2")
try:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", 0)
    ot.ResourceMap.SetAsScalar("CompositeDistribution-SolverEpsilon", 1.0e-3)
    d_outer_root = ot.CompositeDistribution(outer_root, ot.Uniform(0.0, 100.0))
finally:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", step_number)
    ot.ResourceMap.SetAsScalar(
        "CompositeDistribution-SolverEpsilon", solver_epsilon_default
    )
ott.assert_almost_equal(d_outer_root.computeCDF(0.0), 1.0, 1e-9, 0.0)
ott.assert_almost_equal(d_outer_root.computeCDF(1.0), 1.0, 1e-9, 0.0)
ott.assert_almost_equal(d_outer_root.computeCDF(-0.01), 0.9998, 1e-5, 0.0)

# A smooth peak narrower than the first probe scales is still repaired, not
# taken for a discontinuity: the probes keep refining toward the configured
# probability resolution until the deviations shrink
narrow_peak = ot.SymbolicFunction(
    "x", "1.0 / (1.0 + ((x - 0.4) / 0.0001)^2) + 0.000001 * x"
)
try:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", 0)
    d_narrow_peak = ot.CompositeDistribution(narrow_peak, ot.Uniform(0.0, 1.0))
finally:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", step_number)
ott.assert_almost_equal(d_narrow_peak.computeCDF(0.5), 0.9998, 1e-4, 0.0)

# A smooth even extremum whose two sides have nearly equal values is repaired,
# not taken for a discontinuity: comparing the two sides with each other would
# cancel their common quadratic part and reject this smooth polynomial
smooth_polynomial = ot.SymbolicFunction(
    "x",
    "-(x - 0.3)^2 + 2 * (x - 0.3)^4 + 0.001 * (x - 0.3)^3 - 0.256 * (x - 0.3)^5",
)
try:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", 0)
    d_smooth_polynomial = ot.CompositeDistribution(
        smooth_polynomial, ot.Uniform(0.0, 1.0)
    )
finally:
    ot.ResourceMap.SetAsUnsignedInteger("CompositeDistribution-StepNumber", step_number)
# reference CDF values from a 60-digit quadrature of the polynomial
for y, expectedCDF in [
    (-0.07, 0.40158878788786239),
    (-0.05, 0.52522346504461655),
    (-0.02, 0.71106235995783129),
    (-0.001, 0.93669097881872476),
]:
    ott.assert_almost_equal(
        d_smooth_polynomial.computeCDF(y), expectedCDF, 1e-9, 1e-9
    )
assert d_smooth_polynomial.computePDF(-0.05) > 0.0

# Every subinterval of equal probability of a partition interval is checked, the
# last one included: the samples at 0.2, 0.4 and 0.6 fall outside the narrow
# bump of this function, and so does the upper bound of the range, but the
# sample at 0.8 falls on it. Its value contradicts the monotonicity assumed on
# the interval, where the derivative grid sees only the identity
bump = ot.SymbolicFunction("x", "x + max(0, 1 - 4000000 * (x - 0.8)^2)^2")
with ott.assert_raises(TypeError):
    ot.CompositeDistribution(bump, ot.Uniform(0.0, 1.0))

# A function whose values are scaled far below one is not constant: the
# threshold of the plateau test is proportional to the magnitude of the values,
# not to a fixed unit scale. The derivative is given analytically, as a
# symbolic derivative of such a small function rounds down to zero
tiny_scale = 1.0e-17
d_tiny = ot.CompositeDistribution(
    ot.PythonFunction(1, 1, lambda x: [tiny_scale * x[0]]),
    ot.Uniform(0.0, 1.0),
)
ott.assert_almost_equal(d_tiny.getRange().getUpperBound()[0], tiny_scale, 1e-6, 0.0)
# The probabilities of such a distribution are computed with an absolute
# support resolution which is far above its range: only the construction of the
# partition is checked here, not the values it gives
assert d_tiny.isContinuous()

# The symbolic differentiator reports a slope below its resolution as null, so
# the derivative of 1e-15 * x vanishes everywhere for it: the function is not
# taken for a piecewise constant one, because the sampled values increase at
# every sample, where a piecewise constant function takes the same value on two
# of them
d_symbolic_tiny = ot.CompositeDistribution(
    ot.SymbolicFunction("x", "1e-15 * x"), ot.Uniform(0.0, 1.0)
)
ott.assert_almost_equal(
    d_symbolic_tiny.getRange().getUpperBound()[0], 1.0e-15, 0.0, 1e-26
)
assert d_symbolic_tiny.getRange().getLowerBound()[0] >= 0.0
