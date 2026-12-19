#! /usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

mean = [3.0, 2.0, 1.0]
sigma = [2.0, 3.0, 4.0]

refCovariances = list()
refCovariances.append(
    ot.CovarianceMatrix(3, [4.0, 0.0, 0.0, 0.0, 9.0, 0.0, 0.0, 0.0, 16.0])
)
refCovariances.append(
    ot.CovarianceMatrix(3, [4.0, 1.5, 0.0, 1.5, 9.0, 3.0, 0.0, 3.0, 16.0])
)
refCovariances.append(
    ot.CovarianceMatrix(3, [4.0, 1.125, 0.0, 1.125, 9.0, 2.25, 0.0, 2.25, 16.0])
)
refCovariances.append(
    ot.CovarianceMatrix(
        3,
        [
            4.0,
            2.0696999,
            -4.403889,
            2.0696999,
            9.0,
            4.1393998,
            -4.403889,
            4.1393998,
            16.0,
        ],
    )
)
refCovariances.append(
    ot.CovarianceMatrix(
        3, [0.39606657, 0.0, 0.0, 0.0, 0.891149785, 0.0, 0.0, 0.0, 1.584266284]
    )
)

refStandardDeviation = [
    [2, 3, 4],
    [2, 3, 4],
    [2, 3, 4],
    [1.49595080640498, 2.00948748222124, 2.99190161280996],
    [0.62933820074628, 0.94400730111948, 1.25867640149264],
]
refSkewness = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [-0.213157049688829, 0.0, 0.213157049689032],
    [0.22711106425, 0.22711106425, 0.22711106425],
]
refKurtosis = [
    [3, 3, 3],
    [3, 3, 3],
    [3, 3, 3],
    [3.11664895604121, 3.03472746922749, 3.11664895604127],
    [2.439305739629, 2.439305739629, 2.439305739629],
]

# Create a collection of distribution attente TUI
aCollection = []
try:
    aCollection[10] = ot.Normal()
except Exception:
    pass

dim = len(mean)
# Create a collection of distribution
aCollection = list()
marginal = ot.Normal(mean[0], sigma[0])
marginal.setName("First")
marginal.setDescription(["One"])
aCollection.append(marginal)
marginal = ot.Normal(mean[1], sigma[1])
marginal.setName("Second")
marginal.setDescription(["Two"])
aCollection.append(marginal)
marginal = ot.Normal(mean[2], sigma[2])
marginal.setName("Third")
marginal.setDescription(["Three"])
aCollection.append(marginal)

# Create a copula
aCopula = ot.IndependentCopula(dim)
aCopula.setName("Independent copula")
cores = [aCopula]
# With a Normal copula
correlation = ot.CorrelationMatrix(dim)
for i in range(1, dim):
    correlation[i - 1, i] = 0.25
anotherCopula = ot.NormalCopula(correlation)
anotherCopula.setName("Normal copula")
cores.append(anotherCopula)
# With a copula which is not a copula by type
atoms = [aCopula, anotherCopula]
cores.append(ot.Mixture(atoms, [0.25, 0.75]))
# With a non-copula core
cores.append(ot.UniformOrderStatistics(dim))
# With a core which support is strictly included in the unit cube
cores.append(ot.KernelMixture(ot.Beta(2.0, 3.0, 0.2, 0.8), [1.0] * dim, [[0.0] * dim]))
for nCore in range(len(cores)):
    print("\n\n")
    # Instantiate one distribution object
    distribution = ot.JointDistribution(aCollection, cores[nCore])
    distribution.setName("myDist")
    print("Distribution", repr(distribution))
    print("Distribution")
    print(distribution)
    print("Distribution (Markdown)")
    print(distribution.__repr_markdown__())
    print("Parameters", distribution.getParametersCollection())
    print("nCore=", nCore)

    # too slow for Mixture/KernelMixture
    if "Mixture" not in distribution.getCore().getImplementation().getName():
        print("entropy=%.5e" % distribution.computeEntropy())
        print(
            "entropy (MC)=%.5e"
            % -distribution.computeLogPDF(
                distribution.getSample(1000000)
            ).computeMean()[0]
        )
    print("Mean ", distribution.getMean())
    precision = ot.PlatformInfo.GetNumericalPrecision()
    print("Covariance ")
    if nCore != 3:
        covariance = distribution.getCovariance()
        covariance.checkSymmetry()
        ott.assert_almost_equal(covariance, refCovariances[nCore])
    # Is this distribution an elliptical distribution?
    print("Elliptical distribution= ", distribution.isElliptical())

    # Has this distribution an elliptical copula?
    print("Elliptical copula= ", distribution.hasEllipticalCopula())

    # Has this distribution an independent copula?
    print("Independent copula= ", distribution.hasIndependentCopula())

    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    print("oneRealization=", oneRealization)
    # Test for sampling
    size = 10
    oneSample = distribution.getSample(size)
    print("oneSample=", oneSample)

    # Test for sampling
    size = 10000
    anotherSample = distribution.getSample(size)
    print("anotherSample mean=", anotherSample.computeMean())
    print("anotherSample covariance=", anotherSample.computeCovariance())

    # Define a point
    zero = [0.0] * dim

    # Show PDF and CDF of zero point
    zeroPDF = distribution.computePDF(zero)
    zeroCDF = distribution.computeCDF(zero)
    print("Zero point= ", zero, " pdf=%.5e" % zeroPDF, " cdf=%.5e" % zeroCDF)
    # Get 95% quantile
    quantile = distribution.computeQuantile(0.95)
    print("Quantile=", quantile)
    print("CDF(quantile)=%.5e" % distribution.computeCDF(quantile))

    # Extract the marginals
    for i in range(dim):
        margin = distribution.getMarginal(i)
        print("margin=", margin)
        print("margin PDF=%.5e" % margin.computePDF([0.0]))
        print("margin CDF=%.5e" % margin.computeCDF([0.0]))
        print("margin quantile=", margin.computeQuantile(0.95))
        print("margin realization=", margin.getRealization())

    # Extract a 2-D marginal
    indices = [1, 0]
    print("indices=", indices)
    margins = distribution.getMarginal(indices)
    print("margins=", margins)
    print("margins PDF=%.5e" % margins.computePDF([0.0] * 2))
    print("margins CDF=%.5e" % margins.computeCDF([0.0] * 2))
    quantile = margins.computeQuantile(0.5)
    print("margins quantile=", quantile)
    print("margins CDF(quantile)=%.5e" % margins.computeCDF(quantile))
    print("margins realization=", margins.getRealization())
    x = 0.6
    y = [0.2] * (dim - 1)
    print("conditional PDF=%.5e" % distribution.computeConditionalPDF(x, y))
    print("conditional CDF=%.5e" % distribution.computeConditionalCDF(x, y))
    print("conditional quantile=%.5e" % distribution.computeConditionalQuantile(x, y))
    pt = [i + 1.5 for i in range(dim)]
    print(
        "sequential conditional PDF=", distribution.computeSequentialConditionalPDF(pt)
    )
    resCDF = distribution.computeSequentialConditionalCDF(pt)
    print("sequential conditional CDF(", pt, ")=", resCDF)
    print(
        "sequential conditional quantile(",
        resCDF,
        ")=",
        distribution.computeSequentialConditionalQuantile(resCDF),
    )

    # Confidence regions
    if distribution.getDimension() <= 2:
        (
            levelSet,
            threshold,
        ) = distribution.computeMinimumVolumeIntervalWithMarginalProbability(0.95)
        print("Minimum volume interval=", levelSet)
        print("threshold=%.5e" % threshold)
        levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
        print("Minimum volume level set=", levelSet)
        print("beta=%.5e" % beta)
        (
            interval,
            beta,
        ) = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(0.95)
        print("Bilateral confidence interval=", interval)
        print("beta=%.5e" % beta)
        (
            interval,
            beta,
        ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
            0.95, False
        )
        print("Unilateral confidence interval (lower tail)=", interval)
        print("beta=%.5e" % beta)
        (
            interval,
            beta,
        ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
            0.95, True
        )
        print("Unilateral confidence interval (upper tail)=", interval)
        print("beta=%.5e" % beta)
    # Moments other than mean and covariance
    standardDeviation = distribution.getStandardDeviation()
    ott.assert_almost_equal(standardDeviation, refStandardDeviation[nCore])
    skewness = distribution.getSkewness()
    ott.assert_almost_equal(skewness, refSkewness[nCore])
    kurtosis = distribution.getKurtosis()
    ott.assert_almost_equal(kurtosis, refKurtosis[nCore])
    anotherSample = distribution.getSample(size)
    print("anotherSample mean=", anotherSample.computeMean())
    print("anotherSample covariance=", anotherSample.computeCovariance())

# Create and print a complex distribution
aCollection2 = list()
marginalN = ot.Normal(0.0, 1.0)
marginalN.setName("First")
marginalN.setDescription(["One"])
aCollection2.append(marginalN)
marginalU = ot.Uniform(12345.6, 123456.7)
marginalU.setName("Second")
marginalU.setDescription(["Two"])
aCollection2.append(marginalU)
marginalTN = ot.TruncatedDistribution(ot.Normal(2.0, 1.5), ot.Interval(1.0, 4.0))
marginalTN.setName("Third")
marginalTN.setDescription(["Three"])
aCollection2.append(marginalTN)
distribution2 = ot.JointDistribution(aCollection2)
distribution2.setName("myDist2")
print("Distribution ")
print(distribution2)
print("Distribution (Markdown)")
print(distribution2.__repr_markdown__())

# test transfo
sample = distribution.getSample(10)
print(sample)
sample_iso = distribution.getIsoProbabilisticTransformation()(sample)
print(sample_iso)
sample_inv = distribution.getInverseIsoProbabilisticTransformation()(sample_iso)
print(sample_inv)
x = 0.6
y = [0.2] * (dim - 1)
print("conditional PDF=%.6f" % distribution.computeConditionalPDF(x, y))
print("conditional CDF=%.6f" % distribution.computeConditionalCDF(x, y))
print("conditional quantile=%.6f" % distribution.computeConditionalQuantile(x, y))
pt = [i + 1.5 for i in range(dim)]
print("sequential conditional PDF=", distribution.computeSequentialConditionalPDF(pt))
resCDF = distribution.computeSequentialConditionalCDF(pt)
print("sequential conditional CDF(", pt, ")=", resCDF)
print(
    "sequential conditional quantile(",
    resCDF,
    ")=",
    distribution.computeSequentialConditionalQuantile(resCDF),
)

# comparison
d = ot.JointDistribution([ot.Uniform()] * 2, ot.ClaytonCopula(2.5))
d1 = ot.MaximumDistribution(d)
d2 = ot.MaximumDistribution(d)
assert d1.getDistribution() == d2.getDistribution(), "comp1"
assert d1 == d2, "comp2"

# check for lost description
dist_a = ot.Normal()
dist_a.setDescription(["a"])
dist_b = ot.Normal()
dist_b.setDescription(["b"])
dist_list = [dist_a, dist_b] + [ot.Normal()] * 3
composed = ot.JointDistribution(dist_list)
assert composed.getDescription() == ["a", "b", "X0", "X1", "X2"], "wrong description"
# check setParameter preserves custom description
composed.setDescription(["y0", "y1", "y2", "y3", "y4"])
composed.setParameter(composed.getParameter())
assert composed.getDescription() == [
    "y0",
    "y1",
    "y2",
    "y3",
    "y4",
], "description lost by setParameter"
assert list(composed.getCore().getDescription()) == [
    "y0",
    "y1",
    "y2",
    "y3",
    "y4",
], "core description lost by setParameter"

# Create and print a composed distribution with different
# complexities and print them
aCollection = [
    ot.Uniform(),
    ot.TruncatedDistribution(ot.Normal(2.0, 1.5), ot.Interval(1.0, 4.0)),
    ot.Normal(),
]
distribution = ot.JointDistribution(aCollection)
print("Distribution = ")
print(distribution)
print("Distribution (Markdown) = ")
print(distribution.__repr_markdown__())
print("Distribution (HTML) = ")
print(distribution._repr_html_())

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.setMomentsSamplingSize(100000)
validation.run()

# Check if one can detect if the distribution is elliptical
# Normal marginals, independent copula
distribution = ot.JointDistribution([ot.Normal(1.0, 2.0), ot.Normal(-2.0, 1.0)])
print(
    "Normal marginals, independent copula, isElliptical?", distribution.isElliptical()
)
# Normal marginals, normal copula
R = ot.CorrelationMatrix(2, [1.0, 0.5, 0.5, 1.0])
distribution = ot.JointDistribution(
    [ot.Normal(1.0, 2.0), ot.Normal(-2.0, 1.0)], ot.NormalCopula(R)
)
print("Normal marginals, normal copula, isElliptical?", distribution.isElliptical())
# Normal marginals, non-normal copula
distribution = ot.JointDistribution(
    [ot.Normal(1.0, 2.0), ot.Normal(-2.0, 1.0)], ot.ClaytonCopula(1.0)
)
print("Normal marginals, non-normal copula, isElliptical?", distribution.isElliptical())
# Student marginals, Student copula, all with the same nu
nu = 3.5
distribution = ot.JointDistribution(
    [ot.Student(nu, 1.0, 2.0), ot.Student(nu, -2.0, 1.0)], ot.StudentCopula(nu, R)
)
print(
    "Student marginals, Student copula, same nu, isElliptical?",
    distribution.isElliptical(),
)
distribution = ot.JointDistribution(
    [ot.Student(nu, 1.0, 2.0), ot.Student(nu, -2.0, 1.0)], ot.StudentCopula(nu + 1.0, R)
)
print(
    "Student marginals same nu, Student copula different nu, isElliptical?",
    distribution.isElliptical(),
)
distribution = ot.JointDistribution(
    [ot.Student(nu + 1.0, 1.0, 2.0), ot.Student(nu, -2.0, 1.0)],
    ot.StudentCopula(nu + 1.0, R),
)
print(
    "Student marginals different nu, Student copula same nu as first marginal, isElliptical?",
    distribution.isElliptical(),
)

# Test for computeSequentialConditionalPDF early break
# When marginal PDF is 0 at a point but later conditional PDFs are non-zero,
# the loop should NOT break early.  Use built-in Beta(2,3) which has PDF=0 at 0.
beta_m1 = ot.Beta(2.0, 3.0, 0.0, 1.0)
normal_m1 = ot.Normal(0.0, 1.0)
R_bug1 = ot.CorrelationMatrix(2)
R_bug1[0, 1] = 0.5
nc_bug1 = ot.NormalCopula(R_bug1)
dist_bug1 = ot.JointDistribution([beta_m1, normal_m1], nc_bug1)
x_bug1 = [0.0, 0.0]
seq_pdf_bug1 = dist_bug1.computeSequentialConditionalPDF(x_bug1)
# the second value depends on the qNormal sentinel for p=0, consistently
# with the scalar overload (see #3426). Use a tight absolute tolerance:
# the default atol=1e-8 would also accept 0 and miss the sentinel.
ott.assert_almost_equal(seq_pdf_bug1, [0, 5.89357e-103], 1e-6, 1e-115)

# Fix #3255: getIsoProbabilisticTransformation segfaults with StudentCopula
d2 = ot.JointDistribution(
    [ot.Student(3, 1), ot.Student(3, 1)],
    ot.StudentCopula(3, ot.CorrelationMatrix(2)),
)
T2 = d2.getIsoProbabilisticTransformation()
sample = d2.getSample(5)
sample_iso = T2(sample)
ott.assert_almost_equal(sample_iso.computeMean(), [0.0, 0.0], 1.0, 1.0)

# iso transformations build the marginal block from the marginal accessors
# (getParametersCollection()[0] does not match getParameter() for 1-d
# FiniteDiscrete), followed by the core dependence parameters
fd = ot.FiniteDiscreteDistribution([[0.0], [1.0], [2.0]], [0.2, 0.5, 0.3])
n = ot.Normal(1.0, 2.0)
jd = ot.JointDistribution([fd, n], ot.ClaytonCopula(1.5))
marginalParams = list(fd.getParameter()) + list(n.getParameter())
trans = jd.getIsoProbabilisticTransformation()
ott.assert_almost_equal(list(trans.getParameter())[:-1], marginalParams)
ott.assert_almost_equal([trans.getParameter()[-1]], [1.5])
assert len(trans.getParameterDescription()) == len(trans.getParameter())
trans.setParameter(trans.getParameter())
ott.assert_almost_equal(list(trans.getParameter())[:-1], marginalParams)
transInv = jd.getInverseIsoProbabilisticTransformation()
ott.assert_almost_equal(list(transInv.getParameter())[1:], marginalParams)
ott.assert_almost_equal([transInv.getParameter()[0]], [1.5])
assert len(transInv.getParameterDescription()) == len(transInv.getParameter())
transInv.setParameter(transInv.getParameter())
ott.assert_almost_equal(list(transInv.getParameter())[1:], marginalParams)

# surplus entries are rejected rather than silently ignored
jd2 = ot.JointDistribution([ot.Normal(), ot.Normal()], ot.NormalCopula())
with ott.assert_raises(TypeError):
    jd2.setParametersCollection(
        ot.PointCollection([[0.0, 1.0], [0.0, 1.0], [0.0], [0.0]])
    )
with ott.assert_raises(TypeError):
    jd2.setParametersCollection(ot.PointCollection([[0.0, 1.0], [0.0, 1.0]]))

# Fix #3494: the closed box contains the atom at the lower bound of a discrete
# coordinate, so F(a-) must be used instead of F(a) on that coordinate
mixed = ot.JointDistribution(
    [ot.Normal(), ot.Bernoulli(0.5)], ot.FarlieGumbelMorgensternCopula(0.7)
)
box = ot.Interval([-1.0, 0.0], [1.0, 1.0])
# Y is in {0, 1}, so both atoms belong to [0, 1] and the Y constraint is
# vacuous: the probability is P(-1 <= X <= 1).
ott.assert_almost_equal(
    mixed.computeProbability(box), 2.0 * ot.Normal().computeCDF(1.0) - 1.0
)
# The same with an infinite upper bound contains both atoms
infiniteBox = ot.Interval(
    [-ot.SpecFunc.Infinity, 0.0], [ot.SpecFunc.Infinity, ot.SpecFunc.Infinity]
)
ott.assert_almost_equal(mixed.computeProbability(infiniteBox), 1.0)

# A fully discrete joint distribution has an atom at each support point: its
# PMF is the core probability of the box delimited by the marginal left limits,
# not the core density (which vanishes on the boundary of the unit cube) times
# the marginal masses.
discrete = ot.JointDistribution(
    [ot.Bernoulli(0.5)] * 2, ot.FarlieGumbelMorgensternCopula(0.7)
)
atomicPoint = ot.Point(2, 0.0)
ott.assert_almost_equal(discrete.computePDF(atomicPoint), 0.29375)
ott.assert_almost_equal(
    discrete.computeLogPDF(atomicPoint), math.log(0.29375)
)
for i in range(2):
    for j in range(2):
        point = ot.Point([1.0 * i, 1.0 * j])
        mass = discrete.computePDF(point)
        assert mass > 0.0
        ott.assert_almost_equal(
            mass, discrete.computeProbability(ot.Interval(point, point))
        )
ott.assert_almost_equal(sum(discrete.getProbabilities()), 1.0)
ott.assert_almost_equal(
    discrete.computeProbability(ot.Interval([0.0, 0.0], [1.0, 1.0])), 1.0
)
assert discrete.getSupport(ot.Interval([0.0, 0.0], [1.0, 1.0])).getSize() == 4

# Independent dimensions keep their marginal product and log-PMF shortcuts
tiny = ot.JointDistribution([ot.Bernoulli(1e-20)])
ott.assert_almost_equal(tiny.computePDF([1.0]), 1e-20, 1e-12, 1e-30)
ott.assert_almost_equal(tiny.computeLogPDF([1.0]), math.log(1e-20), 1e-12)
wide = ot.JointDistribution([ot.Bernoulli(0.5)] * 1100)
ott.assert_almost_equal(
    wide.computeLogPDF([1.0] * 1100), 1100.0 * math.log(0.5), 1e-12
)

# A discontinuous core keeps the open lower core boundary required by a
# marginal jump: the core atom at 0.5 maps to X=0, not X=1
diracCore = ot.JointDistribution([ot.Bernoulli(0.5)], ot.Dirac(0.5))
ott.assert_almost_equal(diracCore.computeProbability(ot.Interval([1.0], [1.0])), 0.0)
ott.assert_almost_equal(diracCore.computeProbability(ot.Interval([0.0], [0.0])), 1.0)

# The left limit of a discrete CDF subtracts the atom only when the CDF
# includes it (Poisson identifies x=1-5e-15 with the atom at 1 in its PDF)
poisson = ot.JointDistribution([ot.Poisson(1.0)])
nearOne = 1.0 - 5e-15
ott.assert_almost_equal(
    poisson.computeProbability(ot.Interval([nearOne], [1.0])),
    math.exp(-1.0),
    1e-12,
)
ott.assert_almost_equal(
    poisson.computeProbability(ot.Interval([1.0], [1.0])),
    math.exp(-1.0),
    1e-12,
)

# An independent non-copula core keeps its box mass in the log domain: the
# product of 1100 marginal core probabilities underflows, the log-PMF does not
independentCore = ot.JointDistribution([ot.Uniform(0.0, 0.5)] * 1100)
wideWithCore = ot.JointDistribution([ot.Bernoulli(0.75)] * 1100, independentCore)
ott.assert_almost_equal(
    wideWithCore.computeLogPDF([0.0] * 1100),
    1100.0 * math.log(0.5),
    1e-12,
)

# A continuous transform marginal maps the closed box directly to the core:
# the atom at U=0.5 corresponds to X=5e-21, not to any point above it
nested = ot.JointDistribution([ot.Uniform(0.0, 1e-20)], ot.Dirac(0.5))
ott.assert_almost_equal(
    nested.computeProbability(ot.Interval([5e-21], [5e-21])), 1.0
)
ott.assert_almost_equal(
    nested.computeProbability(ot.Interval([7.5e-21], [7.5e-21])), 0.0
)
ott.assert_almost_equal(
    nested.computeProbability(ot.Interval([5e-21], [1e-20])), 1.0
)

# A high-dimensional discrete core is evaluated through its sparse support
# before any exponential corner expansion
atomCore30 = ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 30, ot.Dirac([0.5] * 30))
ott.assert_almost_equal(
    atomCore30.computeProbability(ot.Interval([0.0] * 30, [1.0] * 30)), 1.0
)
ott.assert_almost_equal(
    atomCore30.computeProbability(ot.Interval([0.6] * 30, [0.7] * 30)), 0.0
)
atomCore3 = ot.JointDistribution([ot.Bernoulli(0.5)] * 3, ot.Dirac([0.5] * 3))
ott.assert_almost_equal(
    atomCore3.computeProbability(ot.Interval([0.0] * 3, [0.0] * 3)), 1.0
)
ott.assert_almost_equal(
    atomCore3.computeProbability(ot.Interval([1.0] * 3, [1.0] * 3)), 0.0
)

# The support-aware left limit does not cross the atom at 1 when x is outside
# the Poisson support tolerance
aboveOne = 1.0 + 1.5e-14
assert ot.Poisson(1.0).computePDF([aboveOne]) == 0.0
ott.assert_almost_equal(
    poisson.computeProbability(ot.Interval([aboveOne], [aboveOne])), 0.0
)

# A continuous marginal with a support gap maps a closed box inside the gap to
# core values starting strictly after F(a): the atom at U=0.5 maps to X=1,
# not to any point of [1.2, 1.8]
gapped = ot.JointDistribution(
    [ot.Mixture([ot.Uniform(0.0, 1.0), ot.Uniform(2.0, 3.0)], [0.5, 0.5])],
    ot.Dirac(0.5),
)
ott.assert_almost_equal(
    gapped.computeProbability(ot.Interval([1.2], [1.8])), 0.0
)
ott.assert_almost_equal(
    gapped.computeProbability(ot.Interval([1.0], [1.0])), 1.0
)
ott.assert_almost_equal(
    gapped.computeProbability(ot.Interval([1.0], [1.8])), 1.0
)
ott.assert_almost_equal(
    gapped.computeProbability(ot.Interval([2.0], [2.5])), 0.0
)
ott.assert_almost_equal(
    gapped.computeProbability(ot.Interval([1.0 + 1e-15], [1.8])), 0.0
)
narrowGapped = ot.JointDistribution(
    [ot.Mixture([ot.Uniform(0.0, 1e-20), ot.Uniform(2e-20, 3e-20)], [0.5, 0.5])],
    ot.Dirac(0.5),
)
ott.assert_almost_equal(
    narrowGapped.computeProbability(ot.Interval([1.2e-20], [1.8e-20])), 0.0
)
ott.assert_almost_equal(
    narrowGapped.computeProbability(ot.Interval([1e-20], [1e-20])), 1.0
)

# A nested discrete distribution reports the core box measure as its PMF, so
# a discrete-core support enumeration accumulates the same atom mass as its CDF
nestedInner = ot.JointDistribution([ot.Bernoulli(0.5)], ot.Dirac(1.0))
nestedOuter = ot.JointDistribution([ot.Bernoulli(0.5)], nestedInner)
ott.assert_almost_equal(nestedInner.computePDF([1.0]), 1.0)
ott.assert_almost_equal(
    nestedOuter.computeProbability(ot.Interval([1.0], [1.0])), 1.0
)
ott.assert_almost_equal(nestedOuter.computeLogPDF([1.0]), 0.0)

# Independent core coordinates are factored before inclusion-exclusion, so a
# mixed 30-dimensional core does not enumerate 2^30 corners
mixedCore = ot.JointDistribution([ot.Bernoulli(0.5)] + [ot.Uniform(0.0, 1.0)] * 29)
mixedOuter = ot.JointDistribution([ot.Bernoulli(0.5)] * 30, mixedCore)
mixedInterval = ot.Interval([0.75] + [-1.0] * 29, [1.0] * 30)
ott.assert_almost_equal(mixedOuter.computeProbability(mixedInterval), 0.5)
ott.assert_almost_equal(mixedOuter.computePDF([1.0] * 30), 0.5**30, 1e-12, 0.0)
ott.assert_almost_equal(
    mixedOuter.computeLogPDF([1.0] * 30), 30.0 * math.log(0.5), 1e-12
)

# A discrete core with a zero-boundary atom keeps its closed face: the core
# value 0 maps back to the included support point 0
zeroCore = ot.JointDistribution([ot.Bernoulli(0.5)], ot.Dirac(0.0))
ott.assert_almost_equal(zeroCore.computeProbability(ot.Interval([0.0], [0.0])), 1.0)
ott.assert_almost_equal(zeroCore.computeProbability(ot.Interval([-1.0], [0.0])), 1.0)
ott.assert_almost_equal(zeroCore.computeProbability(ot.Interval([1.0], [1.0])), 0.0)
ott.assert_almost_equal(zeroCore.computePDF([0.0]), 1.0)
ott.assert_almost_equal(zeroCore.computeLogPDF([0.0]), 0.0)
ott.assert_almost_equal(zeroCore.computePDF([-1.0]), 0.0)
ott.assert_almost_equal(zeroCore.computePDF([1.0]), 0.0)

# Independent blocks of a high-dimensional core are summed in the log domain:
# without factorization the product of 1,098 mass factors underflows
fgmBlock = ot.JointDistribution(
    [ot.Uniform(0.0, 1.0)] * 2, ot.FarlieGumbelMorgensternCopula(0.5)
)
blockCore = ot.BlockIndependentDistribution(
    [fgmBlock] + [ot.Uniform(0.0, 1.0)] * 1098
)
blockOuter = ot.JointDistribution([ot.Bernoulli(0.5)] * 1100, blockCore)
expectedBlockLogPDF = math.log(0.28125) + 1098.0 * math.log(0.5)
ott.assert_almost_equal(
    blockOuter.computeLogPDF([0.0] * 1100), expectedBlockLogPDF, 1e-12
)

# A tiny discrete core atom is summed directly instead of subtracting two
# rounded CDF values, preserving the finite log-PMF
tinyCore = ot.JointDistribution([ot.Bernoulli(1e-20)])
tinyOuter = ot.JointDistribution([ot.Bernoulli(0.5)], tinyCore)
ott.assert_almost_equal(
    tinyOuter.computeProbability(ot.Interval([0.5], [1.0])), 1e-20, 1e-12, 1e-30
)
ott.assert_almost_equal(tinyOuter.computePDF([1.0]), 1e-20, 1e-12, 1e-30)
ott.assert_almost_equal(
    tinyOuter.computeLogPDF([1.0]), math.log(1e-20), 1e-12
)

# A mixed marginal uses its exact left limit F(x-), not a fixed support shift
# that would discard its sub-epsilon continuous component
mixedMarginal = ot.Mixture(
    [ot.Uniform(0.0, 1e-20), ot.Dirac(7.5e-21)], [0.5, 0.5]
)
mixedJoint = ot.JointDistribution([mixedMarginal])
ott.assert_almost_equal(
    mixedJoint.computeProbability(ot.Interval([6e-21], [6e-21])), 0.0
)
ott.assert_almost_equal(
    mixedJoint.computeProbability(ot.Interval([7.5e-21], [7.5e-21])), 0.5
)

# The endpoint tolerance is one support epsilon: a point outside the support
# identification radius is not an atom and its singleton mass is zero
outsideTiny = -2.0**-46
ott.assert_almost_equal(
    zeroCore.computeProbability(ot.Interval([outsideTiny], [outsideTiny])), 0.0, 1e-12, 0.0
)
ott.assert_almost_equal(zeroCore.computePDF([outsideTiny]), 0.0, 1e-12, 0.0)
outsideBernoulli = 1.5e-14
ott.assert_almost_equal(
    zeroCore.computeProbability(ot.Interval([outsideBernoulli], [outsideBernoulli])), 0.0, 1e-12, 0.0
)
ott.assert_almost_equal(zeroCore.computePDF([outsideBernoulli]), 0.0, 1e-12, 0.0)

# A continuous core marginal evaluates its interval mass with its native
# probability to keep relative accuracy near the upper bound
upperEdgeCore = ot.JointDistribution(
    [ot.Uniform(0.0, 1.0)], ot.Uniform(0.0, 0.75)
)
edgeMass = 2.0**-53 / 0.75
ott.assert_almost_equal(
    upperEdgeCore.computeProbability(
        ot.Interval([0.75 - 2.0**-53], [0.75])
    ),
    edgeMass,
    1e-12,
    0.0,
)

# A mixture core is evaluated component by component so its continuous and
# atomic parts each keep their exact box measure
mixtureCore = ot.Mixture(
    [
        ot.JointDistribution([ot.Uniform(0.0, 1e-20), ot.Uniform(0.0, 1.0)]),
        ot.Dirac([7.5e-21, 0.75]),
    ],
    [0.5, 0.5],
)
mixtureJoint = ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 2, mixtureCore)
ott.assert_almost_equal(
    mixtureJoint.computeProbability(ot.Interval([6e-21, 0.5], [6e-21, 1.0])),
    0.0,
    1e-12,
    0.0,
)

# An all-closed box of a mixed core is delegated before corner expansion, so a
# 30-dimensional cube mixture does not allocate 2^30 corners
cubeCore = ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 30)
cubeMixture = ot.Mixture([cubeCore, ot.Dirac([0.5] * 30)], [0.5, 0.5])
cubeJoint = ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 30, cubeMixture)
ott.assert_almost_equal(
    cubeJoint.computeProbability(ot.Interval([0.0] * 30, [1.0] * 30)),
    1.0,
    1e-12,
    0.0,
)

# A scalar joint wrapping a mixed marginal delegates its left limit to the
# transform marginal instead of shifting the evaluation point
wrappedMixed = ot.JointDistribution([ot.JointDistribution([mixedMarginal])])
ott.assert_almost_equal(
    wrappedMixed.computeProbability(ot.Interval([6e-21], [6e-21])),
    0.0,
    1e-12,
    0.0,
)

# Continuous marginal bounds outside a bounded support map to an empty
# core image on the excluded side
ott.assert_almost_equal(
    nested.computeProbability(ot.Interval([2e-20], [3e-20])), 0.0
)
ott.assert_almost_equal(
    nested.computeProbability(ot.Interval([-2e-20], [-1e-20])), 0.0
)

# An independent mixed marginal in the core uses its algebraic probability
mixedInner = ot.JointDistribution([mixedMarginal])
mixedCoreJoint = ot.JointDistribution([ot.Uniform(0.0, 1.0)], mixedInner)
ott.assert_almost_equal(
    mixedCoreJoint.computeProbability(ot.Interval([0.0], [0.5])), 1.0
)
gapMarginal = ot.Mixture(
    [ot.Uniform(0.0, 1.0), ot.Uniform(2.0, 3.0)], [0.5, 0.5]
)
gapMixedJoint = ot.JointDistribution([gapMarginal], mixedInner)
ott.assert_almost_equal(
    gapMixedJoint.computeProbability(ot.Interval([1.2], [2.5])), 0.0
)

# Independent blocks of the core evaluate box probabilities block by block
ott.assert_almost_equal(
    blockOuter.computeProbability(ot.Interval([0.0] * 1100, [1.0] * 1100)), 1.0
)

# A correlated discrete core enumerates its support to evaluate the box
discCore = ot.JointDistribution(
    [ot.Bernoulli(0.5)] * 2, ot.FarlieGumbelMorgensternCopula(0.7)
)
discOuter = ot.JointDistribution([ot.Bernoulli(0.5)] * 2, discCore)
discMass = discOuter.computePDF([1.0, 1.0])
assert discMass > 0.0
ott.assert_almost_equal(
    discOuter.computeProbability(ot.Interval([1.0, 1.0], [1.0, 1.0])), discMass
)
ott.assert_almost_equal(discOuter.computeLogPDF([1.0, 1.0]), math.log(discMass))

# A mixed core with open faces evaluates the inclusion-exclusion over the
# corners of its box
mixedCore = ot.JointDistribution(
    [ot.Uniform(0.0, 1.0), ot.Bernoulli(0.5)],
    ot.FarlieGumbelMorgensternCopula(0.7),
)
gappedMixedOuter = ot.JointDistribution(
    [gapMarginal, ot.Uniform(0.0, 1.0)], mixedCore
)
gappedMixedProb = gappedMixedOuter.computeProbability(
    ot.Interval([1.2, 0.0], [2.5, 0.4])
)
assert 0.0 <= gappedMixedProb <= 1.0

# The log-PMF path of a mixed core delegates to its box probability
mixedLogOuter = ot.JointDistribution([ot.Bernoulli(0.5)] * 2, mixedCore)
mixedLogPdf = mixedLogOuter.computePDF([0.0, 0.0])
assert mixedLogPdf > 0.0
ott.assert_almost_equal(
    mixedLogOuter.computeLogPDF([0.0, 0.0]), math.log(mixedLogPdf)
)

# A mixture core accumulates the component log-probabilities, skipping
# components whose box mass vanishes
mixtureLogCore = ot.Mixture(
    [
        ot.JointDistribution([ot.Uniform(0.0, 1e-20), ot.Uniform(0.0, 1.0)]),
        ot.Dirac([7.5e-21, 0.75]),
    ],
    [0.5, 0.5],
)
mixtureLogOuter = ot.JointDistribution(
    [ot.Bernoulli(0.5)] * 2, mixtureLogCore
)
mixtureLogPdf = mixtureLogOuter.computePDF([0.0, 0.0])
ott.assert_almost_equal(
    mixtureLogOuter.computeLogPDF([0.0, 0.0]), math.log(mixtureLogPdf), 1e-12
)

# A mixed core beyond the inclusion-exclusion shift capacity is rejected
# before allocating the corner expansion
wideCorr = ot.CorrelationMatrix(64)
wideCorr[0, 1] = 0.1
wideMixedCore = ot.JointDistribution(
    [ot.Uniform(0.0, 1.0)] + [ot.Bernoulli(0.5)] * 63,
    ot.NormalCopula(wideCorr),
)
wideMixedOuter = ot.JointDistribution(
    [gapMarginal] + [ot.Uniform(0.0, 1.0)] * 63, wideMixedCore
)
with ott.assert_raises(RuntimeError):
    wideMixedOuter.computeProbability(
        ot.Interval([1.2] + [0.0] * 63, [2.5] + [0.5] * 63)
    )
