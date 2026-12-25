#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
dimension = 3
meanPoint = ot.Point([0.5, -0.5, 1])
sigma = [2, 3, 1]

sample = ot.Sample(0, dimension)
# Create a collection of distribution
aCollection = ot.DistributionCollection()

aCollection.add(ot.Normal(meanPoint, sigma, ot.IdentityMatrix(dimension)))
sample.add(meanPoint)
meanPoint += [1.0] * dimension
aCollection.add(ot.Normal(meanPoint, sigma, ot.IdentityMatrix(dimension)))
sample.add(meanPoint)
meanPoint += [1.0] * dimension
aCollection.add(ot.Normal(meanPoint, sigma, ot.IdentityMatrix(dimension)))
sample.add(meanPoint)

# Instantiate one distribution object
distribution = ot.KernelMixture(ot.Normal(), sigma, sample)
print("Distribution ", repr(distribution))
print("Distribution ", distribution)
distributionRef = ot.Mixture(aCollection)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", repr(oneRealization))

# Test for sampling
size = 100
oneSample = distribution.getSample(size)
print("oneSample first=", repr(oneSample[0]), " last=", repr(oneSample[size - 1]))
print("mean=", repr(oneSample.computeMean()))
print("covariance=", repr(oneSample.computeCovariance()))

# Define a point
point = [1.0] * distribution.getDimension()
print("Point= ", repr(point))

# Show PDF and CDF of point
eps = 1e-5

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
print("ddf     =", repr(DDF))
print("ddf (ref)=", repr(distributionRef.computeDDF(point)))

# PDF value
LPDF = distribution.computeLogPDF(point)
print("log pdf=%.6f" % LPDF)
PDF = distribution.computePDF(point)
print("pdf     =%.6f" % PDF)
print("pdf (ref)=%.6f" % distributionRef.computePDF(point))

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
print("cdf=%.6f" % CDF)
CCDF = distribution.computeComplementaryCDF(point)
print("ccdf=%.6f" % CCDF)
print("cdf (ref)=%.6f" % distributionRef.computeCDF(point))

# quantile
quantile = distribution.computeQuantile(0.95)
print("quantile=", repr(quantile))
print("quantile (ref)=", repr(distributionRef.computeQuantile(0.95)))
print("cdf(quantile)=%.6f" % distribution.computeCDF(quantile))
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
print("InverseSurvival=", repr(inverseSurvival))
print(
    "Survival(inverseSurvival)=%.6f"
    % distribution.computeSurvivalFunction(inverseSurvival)
)
# Takes too much time
# print("entropy=%.6f" % distribution.computeEntropy())
# Confidence regions
if distribution.getDimension() <= 2:
    threshold = ot.Point()
    print(
        "Minimum volume interval=",
        distribution.computeMinimumVolumeInterval(0.95, threshold),
    )
    print("threshold=", threshold)
    beta = ot.Point()
    levelSet = distribution.computeMinimumVolumeLevelSet(0.95, beta)
    print("Minimum volume level set=", levelSet)
    print("beta=", beta)
    print(
        "Bilateral confidence interval=",
        distribution.computeBilateralConfidenceInterval(0.95, beta),
    )
    print("beta=", beta)
    print(
        "Unilateral confidence interval (lower tail)=",
        distribution.computeUnilateralConfidenceInterval(0.95, False, beta),
    )
    print("beta=", beta)
    print(
        "Unilateral confidence interval (upper tail)=",
        distribution.computeUnilateralConfidenceInterval(0.95, True, beta),
    )
    print("beta=", beta)

x = [1.1, 1.6, 2.2]
q = [0.1, 0.3, 0.7]
y = [[-0.5], [0.5], [1.5]]

condCDF = distribution.computeConditionalCDF(x[0], y[0])
print("cond. cdf=%.6f" % condCDF)
condCDFs = distribution.computeConditionalCDF(x, y)
print("cond. cdf (vect)=", condCDFs)
condPDF = distribution.computeConditionalPDF(x[0], y[0])
print("cond. pdf=%.6f" % condPDF)
condPDFs = distribution.computeConditionalPDF(x, y)
print("cond. pdf (vect)=", condPDFs)
condQuantile = distribution.computeConditionalQuantile(q[0], y[0])
print("cond. quantile=%.5f" % condQuantile)
condQuantiles = distribution.computeConditionalQuantile(q, y)
print("cond. quantile (vect)=", condQuantiles)
print(
    "cond. cdf(cond. quantile)=", distribution.computeConditionalCDF(condQuantiles, y)
)
pt = ot.Point([i + 1.5 for i in range(dimension)])
print(
    "sequential conditional PDF=", distribution.computeSequentialConditionalPDF(point)
)
resCDF = distribution.computeSequentialConditionalCDF(pt)
print("sequential conditional CDF(", pt, ")=", resCDF)
print(
    "sequential conditional quantile(",
    resCDF,
    ")=",
    distribution.computeSequentialConditionalQuantile(resCDF),
)

mean = distribution.getMean()
print("mean=", repr(mean))
print("mean (ref)=", repr(distributionRef.getMean()))
covariance = distribution.getCovariance()
print("covariance=", repr(covariance))
print("covariance (ref)=", repr(distributionRef.getCovariance()))
parameters = distribution.getParameter()
print("parameters=", parameters)
print("parametersDesc=", distribution.getParameterDescription())
distribution.setParameter(parameters)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipDependenceMeasures()  # slow
validation.run()

# Instantiate a distribution and test EnableInterpolation
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", True)
for i in range(20):
    meanPoint += [1.0] * dimension
    sample.add(meanPoint)
distribution2 = ot.KernelMixture(ot.Normal(), sigma, sample)
ott.assert_almost_equal(distribution2.computePDF(point), 0.000709, 0.01, 0.0)

# Test survival function with bounded kernel
uniformKernel = ot.Uniform(0.0, 1.0)
boundedSample = ot.Sample([[0.5, 0.5]])
boundedBandwidth = [1.0, 1.0]
boundedDist = ot.KernelMixture(uniformKernel, boundedBandwidth, boundedSample)
ott.assert_almost_equal(boundedDist.computeSurvivalFunction([0.0, 1.0]), 0.5)
ott.assert_almost_equal(boundedDist.computeSurvivalFunction([0.0, 0.0]), 1.0)
ott.assert_almost_equal(boundedDist.computeSurvivalFunction([2.0, 2.0]), 0.0)

# Test computeProbability with infinite bounds in 1D with interpolation
sample1D = ot.Sample([[0.5], [1.5], [2.5]])
dist1D = ot.KernelMixture(ot.Normal(), [0.3], sample1D)
ott.assert_almost_equal(
    dist1D.computeProbability(ot.Interval([0.0], [0.0], [False], [True])),
    dist1D.computeCDF([0.0]),
)
ott.assert_almost_equal(
    dist1D.computeProbability(ot.Interval([1.0], [0.0], [True], [False])),
    dist1D.computeComplementaryCDF([1.0]),
)
ott.assert_almost_equal(
    dist1D.computeProbability(ot.Interval([0.0], [0.0], [False], [False])), 1.0
)

# --- KernelMixture: the log-PDF stays finite when every kernel PDF underflows ---
tail_kernel = ot.KernelMixture(ot.Exponential(1.0), [1.0, 1.0], ot.Sample([[0.0, 0.0]]))
tail_point = [800.0, 0.0]
assert tail_kernel.computePDF(tail_point) == 0.0
ott.assert_almost_equal(tail_kernel.computeLogPDF(tail_point), -800.0, 1e-12, 0.0)

# --- KernelMixture: the normalization factor underflows to zero for a huge
# bandwidth, the log-PDF must still be computed in the log domain ---
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", False)
huge_bandwidth = ot.KernelMixture(ot.Normal(), [1.0e308], ot.Sample([[0.0], [1.0]]))
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", True)
ott.assert_almost_equal(
    huge_bandwidth.computeLogPDF([0.5]),
    ot.Normal().computeLogPDF([0.0]) - math.log(1.0e308),
    1.0e-12,
    0.0,
)

# --- KernelMixture: changing the bandwidth refreshes the PDF/CDF interpolation ---
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", True)
ot.RandomGenerator.SetSeed(0)
interpolationSample = ot.Normal().getSample(50)
bandwidthMixture = ot.KernelMixture(ot.Normal(), [1.0], interpolationSample)
bandwidthMixture.setBandwidth([2.0])
freshBandwidthMixture = ot.KernelMixture(ot.Normal(), [2.0], interpolationSample)
for x in [-1.0, 0.5, 2.0]:
    ott.assert_almost_equal(
        bandwidthMixture.computePDF([x]),
        freshBandwidthMixture.computePDF([x]),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        bandwidthMixture.computeCDF([x]),
        freshBandwidthMixture.computeCDF([x]),
        1e-12,
        1e-12,
    )
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", False)

# --- KernelMixture: the cached inverse bandwidth overflows for a tiny
# bandwidth; the multivariate log-PDF at a sample center must remain finite ---
tiny_bandwidth = ot.KernelMixture(
    ot.Normal(), [1.0e-320, 1.0e-320], ot.Sample([[0.0, 0.0]])
)
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", True)
tiny_log_pdf = tiny_bandwidth.computeLogPDF([0.0, 0.0])
assert math.isfinite(tiny_log_pdf)
ott.assert_almost_equal(
    tiny_log_pdf,
    2.0 * (ot.Normal().computeLogPDF([0.0]) - math.log(1.0e-320)),
    1.0e-12,
    0.0,
)

# --- KernelMixture: direct logarithmic characteristic function ---
kernel_mixture = ot.KernelMixture(ot.Normal(), [0.5], ot.Sample([[1.0], [3.0]]))
assert kernel_mixture.computeLogCharacteristicFunction(0.0) == 0.0
for x in [1.0e-6, 0.5, -2.0]:
    log_cf = kernel_mixture.computeLogCharacteristicFunction(x)
    cf = kernel_mixture.computeCharacteristicFunction(x)
    expected_cf = cmath.exp(-0.5 * (0.5 * x) ** 2) * 0.5 * (
        cmath.exp(1j * 1.0 * x) + cmath.exp(1j * 3.0 * x)
    )
    ott.assert_almost_equal(cf, expected_cf, 1e-12, 1e-12)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(
        kernel_mixture.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-12,
        1e-14,
    )
# The kernel factor underflows at a large argument while its logarithm stays
# finite.  With a single atom the law is exactly a shifted normal distribution.
single_mixture = ot.KernelMixture(ot.Normal(), [0.5], ot.Sample([[2.0]]))
large_x = 1000.0
large_logcf = single_mixture.computeLogCharacteristicFunction(large_x)
assert math.isfinite(large_logcf.real) and math.isfinite(large_logcf.imag)
ott.assert_almost_equal(large_logcf.real, -0.5 * (0.5 * large_x) ** 2, 1e-12, 1e-10)
phase_diff = (large_logcf.imag - 2.0 * large_x + math.pi) % (
    2.0 * math.pi
) - math.pi
ott.assert_almost_equal(phase_diff, 0.0, 0.0, 1e-10)
assert abs(cmath.exp(large_logcf)) == 0.0
assert abs(single_mixture.computeCharacteristicFunction(large_x)) == 0.0
# A large kernel phase must not erase the sample phase in the log-CF.
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", False)
large_location_kernel = ot.KernelMixture(
    ot.Normal(1.0e16, 1.0), [1.0], ot.Sample([[1.0]])
)
ot.ResourceMap.SetAsBool("KernelMixture-EnableInterpolation", True)
large_location_cf = large_location_kernel.computeCharacteristicFunction(1.0)
large_location_logcf = large_location_kernel.computeLogCharacteristicFunction(1.0)
expected_cf = math.exp(-0.5) * cmath.exp(1j * 1.0e16) * cmath.exp(1j * 1.0)
ott.assert_almost_equal(large_location_cf, expected_cf, 1e-12, 1e-15)
ott.assert_almost_equal(large_location_logcf.real, -0.5, 1e-12, 0.0)
ott.assert_almost_equal(
    large_location_logcf.imag,
    cmath.phase(cmath.exp(1j * 1.0e16) * cmath.exp(1j * 1.0)),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    cmath.exp(large_location_logcf), large_location_cf, 1e-12, 1e-15
)
