//                                               -*- C++ -*-
/**
 *  @brief The test file of class Student for standard methods
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include "openturns/OT.hxx"
#include "openturns/OTtestcode.hxx"

#include <limits>

using namespace OT;
using namespace OT::Test;

namespace
{

// Log-density of the Student distribution, written from its definition in
// terms of the mean, the scale and the correlation matrix of the distribution:
//
//   p(x) = Gamma((nu + d) / 2) / (Gamma(nu / 2) (nu pi)^(d / 2) sqrt(|Sigma|))
//          (1 + q / nu)^(-(nu + d) / 2),   q = (x - mu)^T Sigma^-1 (x - mu)
//
// with Sigma = diag(sigma) R diag(sigma).  This expression shares no code with
// the elliptical machinery of the library, so it is an independent reference
// for the PDF, the log-PDF and the density generator.
Scalar studentLogDensity(const Student & distribution, const Point & point)
{
  const UnsignedInteger dimension = distribution.getDimension();
  const Scalar nu = distribution.getNu();
  const Point mean(distribution.getMu());
  const Point scale(distribution.getSigma());
  const Matrix correlation(distribution.getR());
  SquareMatrix covariance(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    for (UnsignedInteger j = 0; j < dimension; ++j)
      covariance(i, j) = correlation(i, j) * scale[i] * scale[j];
  const Point delta(point - mean);
  const Scalar quadraticForm = delta.dot(covariance.solveLinearSystem(delta));
  return SpecFunc::LogGamma(0.5 * (nu + dimension)) - SpecFunc::LogGamma(0.5 * nu)
         - 0.5 * dimension * std::log(nu * M_PI)
         - 0.5 * std::log(covariance.computeDeterminant())
         - 0.5 * (nu + dimension) * std::log1p(quadraticForm / nu);
}

// The assertions of OTtestcode compare two numbers; the Frechet bound below is
// an inequality, which they cannot express
void assertLessOrEqual(const Scalar value, const Scalar bound, const String & message)
{
  if (!(value <= bound)) throw TestFailed(OSS() << message << ": " << value << " > " << bound);
}

class TestObject : public Student
{
public:
  TestObject() : Student(5.0, -0.5, 2.0) {}
  virtual ~TestObject() {}
};

}

int main(int, char *[])
{
  TESTPREAMBLE;

  try
  {
    // Basic functionalities
    checkClassWithClassName<TestObject>();

    // The prefactor Gamma((nu + d) / 2) / Gamma(nu / 2) / (nu pi)^(d / 2) is a
    // difference of two log Gammas of size nu log(nu) / 2, so evaluating it as
    // such cancels at large nu: the relative error of the factor reached 7.3e-8
    // at nu = 1e8 and 8.6e-4 at nu = 1e12 in dimension two.  In an even
    // dimension the ratio Gamma((nu + d) / 2) / Gamma(nu / 2) is the exact
    // product of the d / 2 terms nu / 2, nu / 2 + 1, ..., nu / 2 + d / 2 - 1, so
    // the reference below involves no gamma function at all.  Against it the
    // measured deviations of the prefactor are 8.7e-16 in dimension two and at
    // most 5.8e-15 in dimension four, where the reference itself carries a few
    // ulp of the power and of the division, so these tolerances are an order of
    // magnitude above them and still four hundred times below the 2.3e-11
    // that the direct evaluation of the ratio loses at nu = 1e6.
    for (const UnsignedInteger dimension : {2, 4})
    {
      for (const Scalar nu : {1.0e3, 1.0e6, 1.0e8, 1.0e12})
      {
        const Student distribution(nu, Point(dimension, 0.0), Point(dimension, 1.0), CorrelationMatrix(dimension));
        Scalar product = 1.0;
        for (UnsignedInteger k = 0; k < dimension / 2; ++k) product *= 0.5 * nu + k;
        const Scalar reference = product / std::pow(nu * M_PI, 0.5 * dimension);
        assert_almost_equal(distribution.computeDensityGenerator(0.0), reference, 5.0e-14, 0.0);
      }
    }

    // A univariate distribution, whose density, CDF and gradients are
    // closed-form, and a correlated bivariate one, whose CDF goes through the
    // probability computation
    Collection<Student> allDistributions;
    allDistributions.add(Student(6.5, -0.5, 5.0));
    {
      const UnsignedInteger dim = 2;
      CorrelationMatrix R(dim);
      Point mu(dim);
      Point sigma(dim);
      for (UnsignedInteger i = 0; i < dim; ++i)
      {
        mu[i] = i;
        sigma[i] = (1.0 + i) / dim;
        for (UnsignedInteger j = 0; j < i; ++j)
          R(i, j) = 1.0 / (1.0 + dim + i + j);
      }
      allDistributions.add(Student(4.5, mu, sigma, R));
    }

    for (UnsignedInteger iDist = 0; iDist < allDistributions.getSize(); ++iDist)
    {
      const Student distribution(allDistributions[iDist]);
      const UnsignedInteger dimension = distribution.getDimension();
      const Scalar nu = distribution.getNu();
      const Point mean(distribution.getMu());
      const Point scale(distribution.getSigma());
      const CorrelationMatrix correlation(distribution.getR());

      assert_equal(dimension, 1 + iDist);
      assert_equal(distribution.getClassName(), String("Student"));
      assert_equal(distribution.isContinuous(), true);
      assert_equal(distribution.isElliptical(), true);

      // Moments, all closed-form: E[X] = mu, the variance is nu / (nu - 2)
      // times the square of the scale, the skewness is zero, the kurtosis is
      // 3 + 6 / (nu - 4), and the Kendall tau of an elliptical copula is
      // (2 / pi) asin(rho)
      const Scalar covarianceScaling = nu / (nu - 2.0);
      Point expectedStandardDeviation(dimension);
      CovarianceMatrix expectedCovariance(dimension);
      CovarianceMatrix expectedKendall(dimension);
      for (UnsignedInteger i = 0; i < dimension; ++i)
      {
        expectedStandardDeviation[i] = scale[i] * std::sqrt(covarianceScaling);
        for (UnsignedInteger j = 0; j < dimension; ++j)
        {
          expectedCovariance(i, j) = correlation(i, j) * expectedStandardDeviation[i] * expectedStandardDeviation[j];
          expectedKendall(i, j) = (i == j) ? 1.0 : 2.0 / M_PI * std::asin(correlation(i, j));
        }
      }
      assert_almost_equal(distribution.getMean(), mean, 1e-12, 0.0);
      assert_almost_equal(distribution.getStandardDeviation(), expectedStandardDeviation, 1e-12, 0.0);
      assert_almost_equal(distribution.getSkewness(), Point(dimension, 0.0), 0.0, 0.0);
      assert_almost_equal(distribution.getKurtosis(), Point(dimension, 3.0 + 6.0 / (nu - 4.0)), 1e-12, 0.0);
      assert_almost_equal(distribution.getCovariance(), expectedCovariance, 1e-12, 0.0);
      assert_almost_equal(distribution.getR(), correlation, 1e-12, 0.0);
      assert_almost_equal(distribution.getKendallTau(), expectedKendall, 1e-12, 0.0);

      // Sampling: the sample mean is checked against five standard errors and
      // the sample variance against five standard deviations of the sample
      // variance, sqrt((kappa - 1) / n) relative with kappa the kurtosis of the
      // distribution.  Both bounds are loose on purpose, a Student sample has
      // heavy tails, and they still reject a wrong random generator
      const UnsignedInteger sampleSize = 10000;
      const Sample sample(distribution.getSample(sampleSize));
      assert_equal(sample.getSize(), sampleSize);
      assert_equal(sample.getDimension(), dimension);
      const Point sampleMean(sample.computeMean());
      const CovarianceMatrix sampleCovariance(sample.computeCovariance());
      const Point kurtosis(distribution.getKurtosis());
      for (UnsignedInteger i = 0; i < dimension; ++i)
      {
        assert_almost_equal(sampleMean[i], mean[i], 0.0,
                            5.0 * expectedStandardDeviation[i] / std::sqrt(1.0 * sampleSize));
        assert_almost_equal(sampleCovariance(i, i), expectedCovariance(i, i), 0.0,
                            5.0 * expectedCovariance(i, i) * std::sqrt((kurtosis[i] - 1.0) / sampleSize));
      }
      if (dimension > 1)
      {
        // The sample correlation has standard deviation
        // (1 - rho^2) / sqrt(n) times the Student factor
        // sqrt((nu - 2) / (nu - 4))
        const Scalar sampleCorrelation = sampleCovariance(0, 1) / std::sqrt(sampleCovariance(0, 0) * sampleCovariance(1, 1));
        assert_almost_equal(sampleCorrelation, correlation(0, 1), 0.0,
                            5.0 * (1.0 - correlation(0, 1) * correlation(0, 1))
                            * std::sqrt((nu - 2.0) / (nu - 4.0)) / std::sqrt(1.0 * sampleSize));
      }
      const Point realization(distribution.getRealization());
      assert_equal(realization.getDimension(), dimension);
      for (UnsignedInteger i = 0; i < dimension; ++i)
        assert_equal(std::isfinite(realization[i]), true);
      if (dimension == 1)
        for (const UnsignedInteger testSize : {UnsignedInteger(100), UnsignedInteger(1000)})
          assert_equal(FittingTest::Kolmogorov(distribution.getSample(testSize), distribution).getBinaryQualityMeasure(), true);

      // PDF and log-PDF against the closed-form reference, and the density
      // generator with its two derivatives against the same expression and
      // its central differences
      const Point point(dimension, 1.0);
      const Scalar referenceLogDensity = studentLogDensity(distribution, point);
      const Scalar referenceDensity = std::exp(referenceLogDensity);
      assert_almost_equal(distribution.computePDF(point), referenceDensity, 1e-12, 0.0);
      assert_almost_equal(distribution.computeLogPDF(point), referenceLogDensity, 1e-12, 0.0);
      // The elliptical implementation is the base class of this distribution,
      // and it must return the same density
      assert_almost_equal(distribution.EllipticalDistribution::computePDF(point), referenceDensity, 1e-12, 0.0);
      const Scalar generatorArgument = point.normSquare();
      const Scalar generator = distribution.computeDensityGenerator(generatorArgument);
      assert_almost_equal(generator,
                          std::exp(SpecFunc::LogGamma(0.5 * (nu + dimension)) - SpecFunc::LogGamma(0.5 * nu)
                                   - 0.5 * dimension * std::log(nu * M_PI)
                                   - 0.5 * (nu + dimension) * std::log1p(generatorArgument / nu)), 1e-12, 0.0);
      const Scalar eps = 1e-5;
      assert_almost_equal(distribution.computeDensityGeneratorDerivative(generatorArgument),
                          (distribution.computeDensityGenerator(generatorArgument + eps) - distribution.computeDensityGenerator(generatorArgument - eps)) / (2.0 * eps),
                          1e-7, 1e-10);
      assert_almost_equal(distribution.computeDensityGeneratorSecondDerivative(generatorArgument),
                          (distribution.computeDensityGeneratorDerivative(generatorArgument + eps) - distribution.computeDensityGeneratorDerivative(generatorArgument - eps)) / (2.0 * eps),
                          1e-7, 1e-10);

      // The gradient of the density, against the central differences of the
      // closed-form reference
      Point referenceDDF(dimension);
      for (UnsignedInteger i = 0; i < dimension; ++i)
      {
        Point upper(point);
        upper[i] += eps;
        Point lower(point);
        lower[i] -= eps;
        referenceDDF[i] = (std::exp(studentLogDensity(distribution, upper)) - std::exp(studentLogDensity(distribution, lower))) / (2.0 * eps);
      }
      assert_almost_equal(distribution.computeDDF(point), referenceDDF, 1e-7, 1e-10);

      // In dimension one the density and the CDF depend on the three
      // parameters nu, mu and sigma, and their gradients are checked against
      // central differences of the density and of the CDF
      if (dimension == 1)
      {
        const Point spread(1, eps);
        const Point pdfGradient(distribution.computePDFGradient(point));
        const Point cdfGradient(distribution.computeCDFGradient(point));
        const Student nuAbove(nu + eps, mean, scale, correlation);
        const Student nuBelow(nu - eps, mean, scale, correlation);
        const Student meanAbove(nu, mean + spread, scale, correlation);
        const Student meanBelow(nu, mean - spread, scale, correlation);
        const Student scaleAbove(nu, mean, scale + spread, correlation);
        const Student scaleBelow(nu, mean, scale - spread, correlation);
        const Point pdfGradientFD{(nuAbove.computePDF(point) - nuBelow.computePDF(point)) / (2.0 * eps),
                                  (meanAbove.computePDF(point) - meanBelow.computePDF(point)) / (2.0 * eps),
                                  (scaleAbove.computePDF(point) - scaleBelow.computePDF(point)) / (2.0 * eps)};
        const Point cdfGradientFD{(nuAbove.computeCDF(point) - nuBelow.computeCDF(point)) / (2.0 * eps),
                                  (meanAbove.computeCDF(point) - meanBelow.computeCDF(point)) / (2.0 * eps),
                                  (scaleAbove.computeCDF(point) - scaleBelow.computeCDF(point)) / (2.0 * eps)};
        assert_almost_equal(pdfGradient, pdfGradientFD, 1e-5, 1e-9);
        assert_almost_equal(cdfGradient, cdfGradientFD, 1e-5, 1e-9);
      }

      // The CDF is bounded above by every marginal CDF (Frechet), the
      // complementary CDF is one minus the CDF, and the survival function is
      // the probability of the complementary box: 1 - F in dimension one,
      // 1 - F_1 - F_2 + F in dimension two
      const Scalar cdf = distribution.computeCDF(point);
      Point marginalCDF(dimension);
      for (UnsignedInteger i = 0; i < dimension; ++i)
      {
        marginalCDF[i] = distribution.getMarginal(i).computeCDF(Point(1, point[i]));
        assertLessOrEqual(cdf, marginalCDF[i], "the CDF exceeds the marginal CDF of a coordinate");
      }
      assert_almost_equal(distribution.computeComplementaryCDF(point), 1.0 - cdf, 1e-12, 0.0);
      if (dimension == 1)
        assert_almost_equal(distribution.computeSurvivalFunction(point), 1.0 - cdf, 1e-12, 0.0);
      else
        assert_almost_equal(distribution.computeSurvivalFunction(point), 1.0 - marginalCDF[0] - marginalCDF[1] + cdf, 1e-12, 0.0);

      // A quantile is mapped back to its level by the CDF, and so is an
      // inverse survival value by the survival function
      const Scalar level = 0.95;
      const Point quantile(distribution.computeQuantile(level));
      assert_almost_equal(distribution.computeCDF(quantile), level, 1e-10, 0.0);
      const Point inverseSurvival(distribution.computeInverseSurvivalFunction(level));
      assert_almost_equal(distribution.computeSurvivalFunction(inverseSurvival), level, 1e-10, 0.0);
      if (dimension == 1)
      {
        // A symmetric distribution reads the same distance from the mean in
        // both tails
        assert_almost_equal(quantile[0] - mean[0], mean[0] - inverseSurvival[0], 1e-10, 0.0);
        assert_almost_equal(distribution.computeCDF(inverseSurvival), 1.0 - level, 1e-10, 0.0);
      }

      // The level set of a minimum volume region is the set where the density
      // exceeds the value it reports, and the marginal probability reported
      // with a confidence interval is the common marginal probability of its
      // box
      Scalar levelSetValue = 0.0;
      const LevelSet levelSet(distribution.computeMinimumVolumeLevelSetWithThreshold(level, levelSetValue));
      assert_equal(levelSet.getDimension(), dimension);
      assert_almost_equal(levelSet.getLevel(), -std::log(levelSetValue), 1e-12, 0.0);
      assert_equal(levelSet.contains(mean), true);
      Scalar minimumVolumeThreshold = 0.0;
      const Interval minimumVolumeInterval(distribution.computeMinimumVolumeIntervalWithMarginalProbability(level, minimumVolumeThreshold));
      assert_equal(minimumVolumeInterval.getDimension(), dimension);
      Scalar bilateralThreshold = 0.0;
      const Interval bilateralInterval(distribution.computeBilateralConfidenceIntervalWithMarginalProbability(level, bilateralThreshold));
      Scalar lowerTailThreshold = 0.0;
      const Interval lowerTailInterval(distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(level, false, lowerTailThreshold));
      Scalar upperTailThreshold = 0.0;
      const Interval upperTailInterval(distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(level, true, upperTailThreshold));
      assert_almost_equal(bilateralInterval.getLowerBound(), minimumVolumeInterval.getLowerBound(), 1e-10, 0.0);
      assert_almost_equal(bilateralInterval.getUpperBound(), minimumVolumeInterval.getUpperBound(), 1e-10, 0.0);
      for (const Interval & interval : {minimumVolumeInterval, bilateralInterval, lowerTailInterval, upperTailInterval})
      {
        const Point lowerBound(interval.getLowerBound());
        const Point upperBound(interval.getUpperBound());
        for (UnsignedInteger i = 0; i < dimension; ++i)
          assertLessOrEqual(lowerBound[i], upperBound[i], "the lower bound of a confidence interval exceeds its upper bound");
      }

      // The conditional law of the last coordinate given the first ones, so
      // the conditional density is the joint density divided by the marginal
      // density of the conditioning coordinates, and the conditional quantile
      // inverts the conditional CDF
      const Scalar conditionalPoint = 0.6;
      const Point givenPoint(dimension - 1, 0.2);
      const Scalar conditionalPDF = distribution.computeConditionalPDF(conditionalPoint, givenPoint);
      const Scalar conditionalCDF = distribution.computeConditionalCDF(conditionalPoint, givenPoint);
      assert_almost_equal(distribution.computeConditionalQuantile(conditionalCDF, givenPoint), conditionalPoint, 1e-12, 0.0);
      if (dimension == 1)
        assert_almost_equal(conditionalPDF, distribution.computePDF(Point(1, conditionalPoint)), 1e-12, 0.0);
      else
      {
        Point fullPoint(dimension);
        Indices conditioningIndices(dimension - 1);
        for (UnsignedInteger i = 0; i + 1 < dimension; ++i)
        {
          fullPoint[i] = givenPoint[i];
          conditioningIndices[i] = i;
        }
        fullPoint[dimension - 1] = conditionalPoint;
        assert_almost_equal(conditionalPDF, distribution.computePDF(fullPoint) / distribution.getMarginal(conditioningIndices).computePDF(givenPoint), 1e-12, 0.0);
      }

      // The sequential conditional decomposition starts with the marginal law
      // of the first coordinate, and the sequential conditional quantile
      // inverts the sequential conditional CDF
      Point sequentialPoint(dimension);
      for (UnsignedInteger i = 0; i < dimension; ++i) sequentialPoint[i] = 1.0 * i + 1.5;
      const Point sequentialPDF(distribution.computeSequentialConditionalPDF(sequentialPoint));
      const Point sequentialCDF(distribution.computeSequentialConditionalCDF(sequentialPoint));
      assert_almost_equal(distribution.computeSequentialConditionalQuantile(sequentialCDF), sequentialPoint, 1e-12, 0.0);
      assert_almost_equal(sequentialPDF[0], distribution.getMarginal(0).computePDF(Point(1, sequentialPoint[0])), 1e-12, 0.0);

      // The parameter collection describes the distribution in terms of its
      // natural parameters, and setting it back leaves the distribution
      // unchanged
      // One block per coordinate for the scale and the location, plus the
      // off-diagonal entries of the correlation matrix when there are any
      const Student::PointWithDescriptionCollection parameters(distribution.getParametersCollection());
      assert_equal(parameters.getSize(), dimension + (dimension > 1 ? 1 : 0));
      for (UnsignedInteger i = 0; i < dimension; ++i)
      {
        assert_equal(parameters[i].getDescription()[0], String("nu"));
        OSS meanName;
        meanName << "mu_" << i;
        assert_equal(parameters[i].getDescription()[1], meanName.str());
        OSS scaleName;
        scaleName << "sigma_" << i;
        assert_equal(parameters[i].getDescription()[2], scaleName.str());
      }
      Student roundTrip(distribution);
      roundTrip.setParametersCollection(parameters);
      assert_almost_equal(roundTrip.getNu(), nu, 0.0, 0.0);
      assert_almost_equal(roundTrip.getMu(), mean, 0.0, 0.0);
      assert_almost_equal(roundTrip.getSigma(), scale, 0.0, 0.0);
      assert_almost_equal(roundTrip.getR(), correlation, 0.0, 0.0);

      // The standard representative has a zero mean and a unit scale
      const Distribution standardRepresentative(distribution.getStandardRepresentative());
      assert_equal(standardRepresentative.getDimension(), dimension);
      assert_almost_equal(standardRepresentative.getMean(), Point(dimension, 0.0), 1e-12, 0.0);
      assert_almost_equal(standardRepresentative.getStandardDeviation(), Point(dimension, std::sqrt(covarianceScaling)), 1e-12, 0.0);

      // Regression pins, read from this implementation: the checks above
      // establish the mathematical content, the pins detect a change of route
      // or of accuracy.  The tolerance is the reproducibility of the evaluation
      // in double precision, closed-form quantities to 1e-12 and root-found
      // limits to 1e-10, far below the six digits of the expected-output
      // comparison this test used before
      Scalar expectedCDF = 0.0;
      Scalar expectedEntropy = 0.0;
      Point expectedSequentialCDF;
      Scalar expectedIntervalThreshold = level;
      Scalar expectedTailThreshold = level;
      Point expectedMinimumVolumeLower;
      Point expectedMinimumVolumeUpper;
      Point expectedBilateralLower;
      Point expectedBilateralUpper;
      Point expectedLowerTailLower;
      Point expectedLowerTailUpper;
      Point expectedUpperTailLower;
      Point expectedUpperTailUpper;
      if (dimension == 1)
      {
        expectedCDF = 0.61322894717422283;
        expectedEntropy = 3.1874895871134683;
        expectedSequentialCDF = Point{0.64901340113241412};
        expectedMinimumVolumeLower = Point{-12.510010039551382};
        expectedMinimumVolumeUpper = Point{11.510010039551382};
        // The minimum volume interval of a symmetric distribution is the pair
        // of level / 2 and 1 - level / 2 quantiles
        assert_almost_equal(expectedMinimumVolumeLower[0], distribution.computeQuantile(0.5 * (1.0 - level))[0], 1e-10, 0.0);
        assert_almost_equal(expectedMinimumVolumeUpper[0], distribution.computeQuantile(0.5 * (1.0 + level))[0], 1e-10, 0.0);
        expectedBilateralLower = expectedMinimumVolumeLower;
        expectedBilateralUpper = expectedMinimumVolumeUpper;
        expectedLowerTailLower = Point{-1358.0810699106019};
        expectedLowerTailUpper = Point{9.083679457624632};
        expectedUpperTailLower = Point{-10.083679457624632};
        expectedUpperTailUpper = Point{1357.0810699106019};
      }
      else
      {
        expectedCDF = 0.48233423736675141;
        expectedEntropy = 2.556905069725059;
        expectedSequentialCDF = Point{0.9828095660556202, 0.67993320957026959};
        expectedMinimumVolumeLower = Point{-1.6000725007219367, -2.2001450014438735};
        expectedMinimumVolumeUpper = Point{1.6000725007219367, 4.2001450014438735};
        expectedIntervalThreshold = 0.97215951141595358;
        expectedTailThreshold = 0.97249792505107235;
        expectedBilateralLower = expectedMinimumVolumeLower;
        expectedBilateralUpper = expectedMinimumVolumeUpper;
        expectedLowerTailLower = Point{-933.4724005576369, -1865.9448011152738};
        expectedLowerTailUpper = Point{1.2873137632596119, 3.5746275265192238};
        expectedUpperTailLower = Point{-1.2873137632596119, -1.5746275265192238};
        expectedUpperTailUpper = Point{933.4724005576369, 1867.9448011152738};
      }
      assert_almost_equal(cdf, expectedCDF, 1e-12, 0.0);
      assert_almost_equal(distribution.computeEntropy(), expectedEntropy, 1e-12, 0.0);
      assert_almost_equal(sequentialCDF, expectedSequentialCDF, 1e-12, 0.0);
      assert_almost_equal(minimumVolumeThreshold, expectedIntervalThreshold, 1e-12, 0.0);
      assert_almost_equal(bilateralThreshold, expectedIntervalThreshold, 1e-12, 0.0);
      assert_almost_equal(lowerTailThreshold, expectedTailThreshold, 1e-12, 0.0);
      assert_almost_equal(upperTailThreshold, expectedTailThreshold, 1e-12, 0.0);
      assert_almost_equal(minimumVolumeInterval.getLowerBound(), expectedMinimumVolumeLower, 1e-10, 0.0);
      assert_almost_equal(minimumVolumeInterval.getUpperBound(), expectedMinimumVolumeUpper, 1e-10, 0.0);
      assert_almost_equal(bilateralInterval.getLowerBound(), expectedBilateralLower, 1e-10, 0.0);
      assert_almost_equal(bilateralInterval.getUpperBound(), expectedBilateralUpper, 1e-10, 0.0);
      assert_almost_equal(lowerTailInterval.getLowerBound(), expectedLowerTailLower, 1e-10, 0.0);
      assert_almost_equal(lowerTailInterval.getUpperBound(), expectedLowerTailUpper, 1e-10, 0.0);
      assert_almost_equal(upperTailInterval.getLowerBound(), expectedUpperTailLower, 1e-10, 0.0);
      assert_almost_equal(upperTailInterval.getUpperBound(), expectedUpperTailUpper, 1e-10, 0.0);

      // The probability of a confidence interval along one of its coordinates
      // is the marginal probability it reports
      const Point intervalThresholds{minimumVolumeThreshold, bilateralThreshold, lowerTailThreshold, upperTailThreshold};
      UnsignedInteger iInterval = 0;
      for (const Interval & interval : {minimumVolumeInterval, bilateralInterval, lowerTailInterval, upperTailInterval})
      {
        for (UnsignedInteger i = 0; i < dimension; ++i)
          assert_almost_equal(distribution.getMarginal(i).computeCDF(Point(1, interval.getUpperBound()[i]))
                              - distribution.getMarginal(i).computeCDF(Point(1, interval.getLowerBound()[i])),
                              intervalThresholds[iInterval], 1e-10, 0.0);
        ++iInterval;
      }

      // The entropy is minus the mean log-density
      assert_almost_equal(-distribution.computeLogPDF(distribution.getSample(1000000)).computeMean()[0],
                          distribution.computeEntropy(), 1e-2, 0.0);
    }
    // The sign of an infinite CDF coordinate is tested on that coordinate
    // only: a positive infinite coordinate leaves the marginal CDF of the
    // finite one, which may be negative, whereas a negative infinite one
    // makes the event empty whatever the other coordinate
    const Student student2D(2.5, 2);
    const Scalar marginalCDF = DistFunc::pStudent(2.5, -1.0);
    const Scalar infinity = std::numeric_limits<Scalar>::infinity();
    assert_almost_equal(student2D.computeCDF(Point({infinity, -1.0})), marginalCDF, 1e-15, 0.0);
    assert_almost_equal(student2D.computeCDF(Point({-1.0, infinity})), marginalCDF, 1e-15, 0.0);
    assert_almost_equal(student2D.computeCDF(Point({-infinity, -1.0})), 0.0, 0.0, 0.0);
    assert_almost_equal(student2D.computeCDF(Point({-1.0, -infinity})), 0.0, 0.0, 0.0);
    assert_almost_equal(student2D.computeCDF(Point({infinity, infinity})), 1.0, 0.0, 0.0);
    assert_almost_equal(student2D.computeCDF(Point({-infinity, infinity})), 0.0, 0.0, 0.0);
    assert_almost_equal(DistFunc::pStudent2D(2.5, infinity, -1.0, 0.0), marginalCDF, 1e-15, 0.0);
    assert_almost_equal(DistFunc::pStudent2D(2.5, -infinity, -1.0, 0.0), 0.0, 0.0, 0.0);
    // An empty sample of the right dimension is an empty answer, and one of the
    // wrong dimension must be rejected: the base routine checks the dimension
    // before dispatching, but this override selects the sequential routine
    // above Student-SmallDimension and for the Ridgway estimator, and that
    // routine leaves the dimension unchecked, so without the guard a 0-size
    // sample of any dimension would be silently accepted
    const Student sequentialStudent(5.0, Point(7, 0.0), Point(7, 1.0), CorrelationMatrix(7));
    assert_equal(sequentialStudent.computeCDF(Sample(0, 7)).getSize(), UnsignedInteger(0));
    try
    {
      sequentialStudent.computeCDF(Sample(0, 3));
      std::cerr << "An empty sample of the wrong dimension was accepted" << std::endl;
      return ExitCode::Error;
    }
    catch (const InvalidArgumentException &) {}
  }
  catch (const TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }
  catch (const Exception & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
