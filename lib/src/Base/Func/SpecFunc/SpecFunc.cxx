//                                               -*- C++ -*-
/**
 *  @brief OpenTURNS wrapper to a library of special functions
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
#include <algorithm>
#include <cmath>
#include <limits>
#include <iostream>

#include "openturns/SpecFunc.hxx"
#include "openturns/Sample.hxx"
#include "openturns/BetaFunctions.hxx"
#include "openturns/ExponentialIntegralFunctions.hxx"
#include "openturns/Debye.hxx"
#include "Faddeeva.hh"
#include "openturns/GammaFunctions.hxx"
#include "openturns/Exception.hxx"

#ifdef OPENTURNS_HAVE_BOOST

#ifdef OPENTURNS_HAVE_MPC
#include <boost/multiprecision/mpc.hpp>
#endif

#ifdef OPENTURNS_HAVE_MPFR
#include <boost/multiprecision/mpfr.hpp>
#endif

#endif

BEGIN_NAMESPACE_OPENTURNS

namespace
{
// Some C libraries flush subnormal arguments to zero in logarithms.  Scale
// positive subnormal values into the normal range before calling the
// library, preserving the exact scaling in the result.
Scalar logSubnormalPositiveScalar(const Scalar value)
{
  if ((value > 0.0) && (value < std::numeric_limits<Scalar>::min()))
    return std::log(value * 18446744073709551616.0) - 64.0 * M_LN2;
  return std::log(value);
}
} // anonymous namespace

// LogBeta function: LogBeta(a, b) = \log(Beta(a, b))
Scalar SpecFunc::LogBeta(const Scalar a,
                         const Scalar b)
{
  const Scalar first = std::min(a, b);
  if (!(first > 0.0)) throw InvalidArgumentException(HERE) << "Error: cannot compute the LogBeta function when a or b is nonpositive, a=" << a << ", b=" << b;
  const Scalar second = std::max(a, b);
  const Scalar sum = a + b;
  // Common case: a and b small
  if (second < 7.75) return LogGamma(first) - LogGamma(sum) + LogGamma(second);
  const Scalar correctionSecond = GammaCorrection(second);
  const Scalar correctionSum = GammaCorrection(sum);
  // Case a and b large
  if (first >= 7.75)
  {
    // b not very large wrt a
    if (second < 103.25 * first)
    {
      if (!std::isfinite(sum))
      {
        // sum = a + b overflows: use the ratio r = second / first,
        // (sum - 0.5) * log(first / sum) = -(first * (1 + r) - 0.5) * log1p(r)
        const Scalar r = second / first;
        return correctionSecond - correctionSum + GammaCorrection(first) - 0.5 * std::log(second) + first * (r * std::log(r) - (1.0 + r) * log1p(r)) + 0.5 * log1p(r) + LOGSQRT2PI;
      }
      return correctionSecond - correctionSum + GammaCorrection(first) - 0.5 * std::log(second) + second * std::log(second / first) + (sum - 0.5) * log1p(-second / sum) + LOGSQRT2PI;
    }
    else
    {
      const Scalar epsilon = 1.0 / second;
      Scalar value = std::log(epsilon);
      // Here we use an expansion of (log(Gamma(b)) - log(Gamma(a+b))) / a - log(b) pour a << b
      // The expansion is in double Padé form wrt a and b
      const Scalar c1 = -1.0 + first;
      const Scalar c2 = c1 * (2 * first - 1);
      const Scalar c3 = c1 * c1;
      const Scalar c4 = -6.0 + 3.0 * first;
      const Scalar c5 = first * first;
      value += epsilon * (-0.5 * c1 + epsilon * (c2 / 12.0 + epsilon * (-(c3 * first) / 12.0 + epsilon * (((-1.0 + 3.0 * first * c1) * c2) / 120.0 + epsilon * (-(c3 * (-1.0 + 2.0 * first * c1) * first) / 60.0 + epsilon * (((1.0 + first * (3.0 + c5 * c4)) * c2) / 252.0 + epsilon * (-(c3 * (2.0 + first * (4.0 + first * (-1.0 + first * c4))) * first) / 168.0 + ((-3.0 + (-9.0 + (-1.0 + (15.0 + (5.0 + (-15.0 + 5.0 * first) * first) * first) * first) * first) * first) * epsilon * c2) / 720.0)))))));
      // Huge first makes value * first underflow to -inf while
      // LogGamma(first) overflows to inf, and the Pade coefficients
      // above overflow as well: use a Stirling ratio form with
      // r = first / second, free of a + b and first**2.
      const Scalar logGammaFirst = LogGamma(first);
      const Scalar scaled = value * first + logGammaFirst;
      if (!std::isfinite(scaled))
      {
        const Scalar r = first / second;
        return (first - 0.5) * std::log(r) - second * ((1.0 + r) * log1p(r)) + 0.5 * log1p(r) + LOGSQRT2PI + GammaCorrection(first) + correctionSecond - correctionSum;
      }
      return scaled;
    }
  }
  // Case one of a,b large, the other small
  if (std::isfinite(sum)) return LogGamma(first) + correctionSecond - correctionSum + first * (1.0 - std::log(sum)) + (second - 0.5) * log1p(-first / sum);
  // sum = a + b overflows (second near MaxScalar): factor second out,
  // log(sum) = log(second) + log1p(first / second) and
  // log1p(-first / sum) = -log1p(first / second)
  const Scalar e = first / second;
  const Scalar logSum = std::log(second) + log1p(e);
  return LogGamma(first) + correctionSecond - correctionSum + first * (1.0 - logSum) - (second - 0.5) * log1p(e);
}

// Beta function: Beta(a, b) = \int_0^1 t^{a-1}(1-t)^{b-1} dt
Scalar SpecFunc::Beta(const Scalar a,
                      const Scalar b)
{
  return std::exp(LogBeta(a, b));
}

// Incomplete Beta function: BetaInc(a, b, x) = \int_0^x t^{a-1}(1-t)^{b-1} dt
Scalar SpecFunc::IncompleteBeta(const Scalar a,
                                const Scalar b,
                                const Scalar x,
                                const Bool tail)
{
  return BetaFunctions::IncompleteBeta(a, b, x, tail);
}

// Incomplete Beta function inverse
Scalar SpecFunc::IncompleteBetaInverse(const Scalar a,
                                       const Scalar b,
                                       const Scalar x,
                                       const Bool tail)
{
  return RegularizedIncompleteBetaInverse(a, b, x / Beta(a, b), tail);
}

// Regularized Incomplete Beta function: RegularizedIncompleteBeta(a, b, x) = 1/beta(a, b) * \int_0^x t^{a-1}(1-t)^{b-1} dt
Scalar SpecFunc::RegularizedIncompleteBeta(const Scalar a,
    const Scalar b,
    const Scalar x,
    const Bool tail)
{
  return BetaFunctions::RegularizedIncompleteBeta(a, b, x, tail);
}

// Regularized incomplete Beta Function inverse
Scalar SpecFunc::RegularizedIncompleteBetaInverse(const Scalar a,
    const Scalar b,
    const Scalar x,
    const Bool tail)
{
  return BetaFunctions::RegularizedIncompleteBetaInverse(a, b, x, tail);
}

// Dawson function: Dawson(x) = \exp(-x^2) * \int_0^x \exp(t^2) dt
Scalar SpecFunc::Dawson(const Scalar x)
{
  return Faddeeva::Dawson(x);
}

Complex SpecFunc::Dawson(const Complex & z)
{
  return Faddeeva::Dawson(z);
}

// Debye function of order n: DebyeN(x, n) = n / x^n \int_0^x t^n/(\exp(t)-1) dt
Scalar SpecFunc::Debye(const Scalar x,
                       const UnsignedInteger n)
{
  if (!(n > 0 && n <= 20)) throw InvalidArgumentException(HERE) << "Error: cannot compute Debye function of order outside of {1,...,20}, here order=" << n;
  if (x < 0.0) return Debye(-x, n) - n * x / (n + 1.0);
  // The threshold is such that the overall error is less than 1.0e-16
  if (x < 1.0e-8) return 1.0 - n * x / (2.0 * (n + 1.0));
  return debyen(x, static_cast<int>(n)) * n / pow(x, static_cast<int>(n));
}

// DiLog function: DiLog(x) = -\int_0^x \log(1-t)/t dt
Scalar SpecFunc::DiLog(const Scalar x)
{
  // Special case for 0
  if (x == 0.0) return 0.0;
  // Special case for 1
  if (x == 1.0) return PI2_6;
  // No real value on (1, \infty)
  if (!(x <= 1.0)) throw InvalidArgumentException(HERE) << "Error: the DiLog function does not take real values for arguments greater than 1, here argument=" << x;
  // Special case for x close to 1
  if (x >= 0.999997)
  {
    const Scalar z = 1.0 - x;
    const Scalar logZ = std::log(z);
    return PI2_6 + z * (logZ - 1.0 + z * (logZ - 0.5) * 0.5);
  }
  // Use DiLog(x) = -DiLog(1 / x) - \pi^2 / 6 - \log^2(-x) / 2
  // to map (-\infty, -1) into (-1, 0) for the argument
  if (x < -1.0) return -DiLog(1.0 / x) - PI2_6  - 0.5 * pow(log(-x), 2);
  // Use DiLog(x) = DiLog(x^2) / 2 - DiLog(-x)
  // to map [-1, 0) into (0, 1]
  if (x < 0.0) return 0.5 * DiLog(x * x) - DiLog(-x);
  // Use DiLog(x) = \pi^2 / 6 - DiLog(1 - x) - \log(x)\log(1-x)
  // to map (1/2, 1] into [0, 1/2)
  if (x > 0.5) return PI2_6 - DiLog(1.0 - x) - std::log(x) * log1p(-x);
  // Use the definition of DiLog in terms of series
  // DiLog(x)=\sum_{k=1}^{\infty} x^k/k^2
  // for (0, 1/2)
  // This upper bound is an easy-to compute tight upper bound of the number of iterations
  const UnsignedInteger nMax = static_cast<UnsignedInteger>(round(8 + 68 * x));
  Scalar value = 0.0;
  Scalar powerX = 1.0;
  for (UnsignedInteger n = 1; n <= nMax; ++n)
  {
    powerX *= x;
    value += powerX / (n * n);
  }
  return value;
}

// Exponential integral function: Ei(x) = -\int_{-x}^{\infty}exp(-t)/t dt
Scalar SpecFunc::Ei(const Scalar x)
{
  return ExponentialIntegralFunctions::Ei(x);
}

// Complex exponential integral function: Ei(z) = -\int_{-z}^{\infty}exp(-t)/t dt
Complex SpecFunc::Ei(const Complex & z)
{
  return ExponentialIntegralFunctions::Ei(z);
}

// Complex Faddeeva function: faddeeva(z) = \exp(-z^2)\erfc(-I*z)
Complex SpecFunc::Faddeeva(const Complex & z)
{
  return Faddeeva::w(z);
}

Scalar SpecFunc::FaddeevaIm(const Scalar x)
{
  return Faddeeva::w_im(x);
}

// Factorial function
Scalar SpecFunc::LogFactorial(const UnsignedInteger n)
{
  static Scalar A[128] = {0.0, 0.0, 0.69314718055994531, 1.7917594692280550, 3.1780538303479456, 4.7874917427820460, 6.5792512120101010, 8.5251613610654143, 10.604602902745250, 12.801827480081470, 15.104412573075515, 17.502307845873886, 19.987214495661886, 22.552163853123423, 25.191221182738682, 27.899271383840892, 30.671860106080673, 33.505073450136889, 36.395445208033054, 39.339884187199494, 42.335616460753485, 45.380138898476908, 48.471181351835224, 51.606675567764374, 54.784729398112319, 58.003605222980520, 61.261701761002002, 64.557538627006331, 67.889743137181535, 71.257038967168009, 74.658236348830164, 78.092223553315311, 81.557959456115037, 85.054467017581517, 88.580827542197679, 92.136175603687092, 95.719694542143202, 99.330612454787427, 102.96819861451381, 106.63176026064346, 110.32063971475740, 114.03421178146170, 117.77188139974507, 121.53308151543863, 125.31727114935690, 129.12393363912721, 132.95257503561631, 136.80272263732637, 140.67392364823426, 144.56574394634489, 148.47776695177303, 152.40959258449736, 156.36083630307879, 160.33112821663091, 164.32011226319518, 168.32744544842765, 172.35279713916280, 176.39584840699735, 180.45629141754377, 184.53382886144949, 188.62817342367159, 192.73904728784490, 196.86618167288999, 201.00931639928153, 205.16819948264120, 209.34258675253684, 213.53224149456326, 217.73693411395423, 221.95644181913033, 226.19054832372759, 230.43904356577695, 234.70172344281827, 238.97838956183432, 243.26884900298271, 247.57291409618688, 251.89040220972319, 256.22113555000953, 260.56494097186321, 264.92164979855280, 269.29109765101982, 273.67312428569370, 278.06757344036614, 282.47429268763040, 286.89313329542699, 291.32395009427031, 295.76660135076062, 300.22094864701413, 304.68685676566872, 309.16419358014692, 313.65282994987906, 318.15263962020933, 322.66349912672618, 327.18528770377522, 331.71788719692847, 336.26118197919848, 340.81505887079902, 345.37940706226685, 349.95411804077024, 354.53908551944081, 359.13420536957540, 363.73937555556349, 368.35449607240475, 372.97946888568902, 377.61419787391866, 382.25858877306003, 386.91254912321755, 391.57598821732962, 396.24881705179153, 400.93094827891575, 405.62229616114489, 410.32277652693731, 415.03230672824964, 419.75080559954473, 424.47819341825707, 429.21439186665157, 433.95932399501482, 438.71291418612118, 443.47508812091894, 448.24577274538461, 453.02489623849614, 457.81238798127818, 462.60817852687492, 467.41219957160818, 472.22438392698060, 477.04466549258563, 481.87297922988793, 486.70926113683941, 491.55344822329800};
  if (n < 128) return A[n];
  /* Stieltjes approximation, see https://www.luschny.de/math/factorial/approx/SimpleCases.html */
  static Scalar a0 = 1.0 / 12.0;
  static Scalar a1 = 1.0 / 30.0;
  static Scalar a2 = 53.0 / 210.0;
  static Scalar a3 = 195.0 / 371.0;
  static Scalar a4 = 22999.0 / 22737.0;
  static Scalar a5 = 29944523.0 / 19733142.0;
  static Scalar a6 = 109535241009.0 / 48264275462.0;
  const Scalar z = n + 1.0;
  return LOGSQRT2PI + (z - 0.5) * std::log(z) - z + a0 / (z + a1 / (z + a2 / (z + a3 / (z + a4 / (z + a5 / (z + a6 / z))))));
}

Scalar SpecFunc::Factorial(const UnsignedInteger n)
{
  if (n < LogMaxScalar) return std::exp(LogFactorial(n));
  throw InternalException(HERE) << "Error: n=" << n << " is too large for n! to fit into the return type";
  return Infinity;
}

// Gamma function: Gamma(a) = \int_0^{\infty} t^{a-1}\exp(-t) dt
Scalar SpecFunc::Gamma(const Scalar a)
{
  return tgamma(a);
}

// igamma1pm1(a) = 1 / Gamma(1 + a) - 1
Scalar SpecFunc::IGamma1pm1(const Scalar a)
{
  // For large positive a, 1/Gamma(1+a) underflows to 0, and the
  // result rounds to -1. The deep recursion below would also
  // overflow the stack (up to a calls), so exit early.
  if (a > 20.0) return -1.0;
  // For large negative a, avoid the deep recursion the same way;
  // tgamma handles the poles at negative integers (returns nan).
  if (a < -20.0)
  {
    // At negative integers 1/Gamma(1+a) is 0 by continuity (pole of Gamma)
    if (a == std::floor(a)) return -1.0;
    return 1.0 / tgamma(1.0 + a) - 1.0;
  }
  // Shift identities of g(a) = 1/Gamma(1+a) - 1:
  // g(a) = (1+a) * (g(a+1) + 1) - 1 = a + (1+a) * g(a+1)
  if (a < -0.5) return a + (1.0 + a) * IGamma1pm1(a + 1.0);
  // g(a-1) = a * g(a) + a - 1, i.e. g(a) = (g(a-1) + 1 - a) / a
  if (a > 0.5) return (IGamma1pm1(a - 1.0) + 1.0 - a) / a;
  return a * (0.55840397973848040460 +    (-0.28693519326375203685 +
              (-0.28661639813928077048 +     (0.56469202267873782108e-2 +
                  (0.12419086997568707715e-1 + (-0.28455238049924868708e-2 +
                      (-0.11632361891621759586e-3 +   0.43452535150473018757e-4 * a) * a) * a) * a) * a) * a) * a) /
         (0.967409607349687017271 +    (0.602145048219053169110 +
                                        (0.258051013832915714221 +    (0.677000815494264186575e-1 +
                                            (0.142113296913915958898e-1 + (0.183821175266489590252e-2 +
                                                0.192078142776918599109e-3 * a) * a) * a) * a) * a) * a);
}

// GammaCorrection(a) = LogGamma(a) - log(sqrt(2.Pi)) + a - (a - 1/2) log(a)
Scalar SpecFunc::GammaCorrection(const Scalar a)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: cannot compute GammaCorrection for nonpositive a, here a=" << a;
  // Use an asymptotic series for large argument
  if (a > 7.7490453948312251620)
  {
    const Scalar ia2 = 1.0 / (a * a);
    return (0.83333333333333333333e-1 + (-0.27777777777777777778e-2 +
                                         (0.79365079365079365079e-3 + (-0.59523809523809523810e-3 +
                                             (0.84175084175084175084e-3 + (-0.19175269175269175269e-2 +
                                                 (0.64102564102564102564e-2 + (-0.29550653594771241830e-1 +
                                                     (0.17964437236883057316e0 - 0.13924322169059011164e1 * ia2) * ia2) * ia2) * ia2) * ia2) * ia2) * ia2) * ia2) * ia2) / a;
  }
  return LogGamma(a) + a - (a - 0.5) * std::log(a) - LOGSQRT2PI;
}

// Complex gamma function: Gamma(a) = \int_0^{\infty} t^{a-1}\exp(-t) dt,
// evaluated as exp(LogGamma(a)) so that real and complex arguments share
// the same analytic branch convention.
Complex SpecFunc::Gamma(const Complex & a)
{
  if (a.imag() == 0.0) return Gamma(a.real());
  return std::exp(LogGamma(a));
}

// Complex log-Gamma function using the recurrence Gamma(z + 1) = z Gamma(z)
// to shift the argument into Re(z) >= 15, where the Stirling asymptotic
// expansion with Bernoulli terms through B_16 reaches double precision.
// For Re(z) < 0 the reflection formula is used together with a
// branch-consistent logarithm of sin(pi z), which keeps the analytic
// continuation of LogGamma free of the 2*pi*i jumps produced by taking the
// principal logarithm of the Gamma value itself.  Reference: NIST Digital
// Library of Mathematical Functions, https://dlmf.nist.gov/5.11 (log-Gamma
// Stirling expansion and reflection formula).
namespace
{
Complex computeLogGammaPositiveRealPart(const Complex & value)
{
  Complex shifted(value);
  Complex correction(0.0);
  const Scalar stirlingThreshold = 15.0;
  while (shifted.real() < stirlingThreshold)
  {
    correction -= std::log(shifted);
    shifted += 1.0;
  }
  // Coefficients B_{2n} / (2n (2n - 1)) for n = 1..8
  const UnsignedInteger coefficientsCount = 8;
  static const Scalar stirlingCoefficients[coefficientsCount] =
  {
    1.0 / 12.0, -1.0 / 360.0, 1.0 / 1260.0, -1.0 / 1680.0,
    1.0 / 1188.0, -691.0 / 360360.0, 1.0 / 156.0, -3617.0 / 122400.0
  };
  const Complex inverse(1.0 / shifted);
  const Complex inverseSquare(inverse * inverse);
  Complex power(inverse);
  Complex series(0.0);
  for (UnsignedInteger k = 0; k < coefficientsCount; ++k)
  {
    series += stirlingCoefficients[k] * power;
    power *= inverseSquare;
  }
  return (shifted - 0.5) * std::log(shifted) - shifted + Complex(SpecFunc::LOGSQRT2PI, 0.0) + series + correction;
}
} // anonymous namespace

Complex SpecFunc::LogGamma(const Complex & a)
{
  if (a.imag() == 0.0) return LogGamma(a.real());
  // Positive real part: recurrence followed by the Stirling expansion.
  if (a.real() >= 0.0) return computeLogGammaPositiveRealPart(a);
  // Negative real part: reflection formula Gamma(a) Gamma(1 - a) = pi / sin(pi a).
  // Factor the dominant exponential of sin(pi a) according to the sign of
  // Im(a) so that its analytic logarithm is continuous in each half-plane.
  const Complex exponential(0.0, (a.imag() > 0.0 ? 2.0 : -2.0) * M_PI);
  const Complex logSin = (a.imag() > 0.0)
                         ? std::log(Complex(0.0, 0.5)) - Complex(0.0, M_PI) * a + std::log(-SpecFunc::Expm1(exponential * a))
                         : std::log(Complex(0.0, -0.5)) + Complex(0.0, M_PI) * a + std::log(-SpecFunc::Expm1(exponential * a));
  // logSin is the analytic logarithm of sin(pi a) in the half-plane of a.
  return Complex(std::log(M_PI), 0.0) - logSin - computeLogGammaPositiveRealPart(Complex(1.0) - a);
}

// Natural logarithm of the Gamma function
Scalar SpecFunc::LogGamma(const Scalar a)
{
  // For subnormal a, lgamma(a) = -log(a) + O(a) and the correction is far
  // below the rounding of the logarithm.
  if ((a > 0.0) && (a < std::numeric_limits<Scalar>::min()))
    return -logSubnormalPositiveScalar(a);
  return lgamma(a);
}

Scalar SpecFunc::LogGamma1p(const Scalar a)
{
  return (std::abs(a) < 0.5 ? -a * (0.34229051727072805652 +
                                    (0.75305954018877769214 +
                                     (0.25594427350421023219 +
                                      (-0.54867134418632830931 +
                                       (-0.57006260085649768851 +
                                        (-0.20361938002564003637 +
                                         (-0.27922966566918143201e-1 -
                                          0.10180389882069314488e-2 * a) * a) * a) * a) * a) * a) * a) /
          (0.59300282040876235168 +
           (0.21496034951064079616e1 +
            (0.30947091018029240660e1 +
             (0.22448538584537209829e1 +
              (0.85741167089803858333 +
               (0.16321946228463159159 +
                (0.12893353820029086191e-1 +
                 0.24787923059095734273e-3 * a) * a) * a) * a) * a) * a) * a) : LogGamma(a + 1.0));
}

// Incomplete Gamma function: IncompleteGamma(a, x) = \int_0^x t^{a-1}\exp(-t) dt
Scalar SpecFunc::IncompleteGamma(const Scalar a,
                                 const Scalar x,
                                 const Bool tail)
{
  return GammaFunctions::IncompleteGamma(a, x, tail);
}

// Incomplete Gamma function inverse with respect to x
Scalar SpecFunc::IncompleteGammaInverse(const Scalar a,
                                        const Scalar x,
                                        const Bool tail)
{
  return GammaFunctions::IncompleteGammaInverse(a, x, tail);
}

// Regularized incomplete Gamma function: RegularizedIncompleteGamma(a, x) = \int_0^x t^{a-1}\exp(-t) dt / \Gamma(a)
Scalar SpecFunc::RegularizedIncompleteGamma(const Scalar a,
    const Scalar x,
    const Bool tail)
{
  return GammaFunctions::RegularizedIncompleteGamma(a, x, tail);
}

// Regularized incomplete Gamma function inverse with respect to x
Scalar SpecFunc::RegularizedIncompleteGammaInverse(const Scalar a,
    const Scalar x,
    const Bool tail)
{
  return GammaFunctions::RegularizedIncompleteGammaInverse(a, x, tail);
}

// Digamma function: Psi(x) = ((dgamma/dx) / gamma)(x)
// Derivative of a Lanczos approximation of log(Gamma)
Scalar SpecFunc::DiGamma(const Scalar x)
{
  // Check that the argument is not non positive, i.e. not in {0, -1, -2, ...}
  if ((x <= 0.0) && (x == round(x))) throw InvalidArgumentException(HERE) << "Error: the argument of the DiGamma function cannot be a non positive integer.";
  // Approximation for small arguments
  // Here, 0.025 is a bound that insure Scalar precision approximation
  if ( std::abs(x) <= 0.025 ) return -1.0 / x - 0.57721566490153286 + (1.6449340668482264 + (-1.2020569031595943 + (1.0823232337111381 + (-1.0369277551433699 + (1.0173430619844491 + (-1.0083492773819228 + (1.0040773561979442 + (-1.0020083928260822 + 1.0009945751278180 * x) * x) * x) * x) * x) * x) * x) * x) * x;
  // If the argument is negative, use the reflexion formula
  if (x < 0.0) return -M_PI / tan(M_PI * x) + DiGamma(1.0 - x);
  // Shift the argument until it reaches the asymptotic expansion region
  // Here, 7.69 is a bound that insure Scalar precision of the approximation
  Scalar z = x;
  Scalar value = 0.0;
  while ( z < 7.33 )
  {
    value -= 1.0 / z;
    z += 1.0;
  }
  // Use the asymptotic expansion in Horner form
  const Scalar y = 1.0 / (z * z);
  return value + std::log(z) - 0.5 / z + (-0.83333333333333333e-1 + (0.83333333333333333e-2 + (-0.39682539682539683e-2 + (0.41666666666666667e-2 + (-0.75757575757575758e-2 + (0.21092796092796093e-1 + (-0.83333333333333333e-1 + (.44325980392156863 - 3.0539543302701197 * y) * y) * y) * y) * y) * y) * y) * y) * y;
}

Complex SpecFunc::DiGamma(const Complex & a)
{
  if (a.imag() == 0.0) return DiGamma(a.real());
  // Approximation for small arguments
  // Here, 0.025 is a bound that insure Scalar precision approximation
  if ( std::abs(a) <= 0.025 ) return -1.0 / a - 0.57721566490153286 + (1.6449340668482264 + (-1.2020569031595943 + (1.0823232337111381 + (-1.0369277551433699 + (1.0173430619844491 + (-1.0083492773819228 + (1.0040773561979442 + (-1.0020083928260822 + 1.0009945751278180 * a) * a) * a) * a) * a) * a) * a) * a) * a;
  // If the argument is negative, use the reflexion formula
  if (a.real() < 0.0)
  {
    const Complex I(0.0, 1.0);
    if (a.imag() > 1.0)
    {
      const Complex exp2IPi(std::exp(2.0 * M_PI * a * I));
      return DiGamma(1.0 - a) - M_PI * I * (2.0 * exp2IPi / (exp2IPi - 1.0) - 1.0);
    }
    else
    {
      const Complex expM2IPi(std::exp(-2.0 * M_PI * a * I));
      return DiGamma(1.0 - a) + M_PI * I * (2.0 * expM2IPi / (expM2IPi - 1.0) - 1.0);
    }
  } // (a.real() < 0.0
  // Shift the argument until it reaches the asymptotic expansion region
  // Here, 7.69 is a bound that insure Scalar precision of the approximation
  Complex z = a;
  Complex value = 0.0;
  while ( z.real() < 7.33 )
  {
    value -= 1.0 / z;
    z += 1.0;
  }
  // Use the asymptotic expansion in Horner form
  const Complex y = 1.0 / (z * z);
  return value + std::log(z) - 0.5 / z + (-0.83333333333333333e-1 + (0.83333333333333333e-2 + (-0.39682539682539683e-2 + (0.41666666666666667e-2 + (-0.75757575757575758e-2 + (0.21092796092796093e-1 + (-0.83333333333333333e-1 + (.44325980392156863 - 3.0539543302701197 * y) * y) * y) * y) * y) * y) * y) * y) * y;
}

Scalar SpecFunc::Psi(const Scalar x)
{
  return DiGamma(x);
}

Complex SpecFunc::Psi(const Complex & a)
{
  return DiGamma(a);
}

// Inverse of the DiGamma function
Scalar SpecFunc::DiGammaInv(const Scalar a)
{
  // DiGamma(x) ~ log(x): the inverse overflows for a > log(MaxScalar)
  if (a > LogMaxScalar) return Infinity;
  // DiGamma(x) -> -inf as x -> 0+: the Newton iteration below divides
  // by TriGamma which overflows to inf there, giving nan. The closed
  // form initialization is already exact to machine precision here.
  if (a < -1.0e308) return -1.0 / (a - EulerConstant);
  // Initialization using an asymptotic approximation of the DiGamma function
  Scalar x = a < -2.22 ? -1.0 / (a - EulerConstant) : std::exp(a) + 0.5;
  // Use a Newton scheme
  Scalar d = 0.0;
  for (UnsignedInteger k = 0; k < 6; ++k)
  {
    d = (DiGamma(x) - a) / TriGamma(x);
    if (d == 0.0) break;
    x -= d;
  }
  return x;
}

// Trigamma function: TriGamma(x) = ((d^2gamma/dx^2) / gamma)(x)
Scalar SpecFunc::TriGamma(const Scalar x)
{
  // Check that the argument is not non positive, i.e. not in {0, -1, -2, ...}
  if ((x <= 0.0) && (x == round(x))) throw InvalidArgumentException(HERE) << "Error: the argument of the TriGamma function cannot be a non positive integer.";
  // Approximation for small arguments
  // Here, 0.02 is a bound that insure Scalar precision approximation
  if ( std::abs(x) <= 0.02 ) return 1.0 / (x * x) + 1.6449340668482264 + (-2.4041138063191886 + (3.2469697011334144 + (-4.1477110205734796 + (5.0867153099222453 + (-6.0500956642915368 + (7.0285414933856097 + (-8.0160671426086576 + (9.0089511761503616 - 10.004941886041195 * x) * x) * x) * x) * x) * x) * x) * x) * x;
  // If the argument is negative, use the reflexion formula
  if (x < 0.0) return pow(M_PI / sin(M_PI * x), 2.0) - TriGamma(1.0 - x);
  // Shift the argument until it reaches the asymptotic expansion region
  // Here, 7.69 is a bound that insure Scalar precision of the approximation
  Scalar z = x;
  Scalar value = 0.0;
  while ( z < 7.69 )
  {
    value += 1.0 / (z * z);
    z += 1.0;
  }
  // Use the asymptotic expansion in Horner form
  const Scalar y = 1.0 / (z * z);
  return value + 0.5 * y + (1. + (.16666666666666667 + (-0.33333333333333333e-1 + (0.23809523809523810e-1 + (-0.33333333333333333e-1 + (0.75757575757575758e-1 + (-.25311355311355311 + (1.1666666666666667 + (-7.0921568627450980 + 54.971177944862155 * y) * y) * y) * y) * y) * y) * y) * y) * y) / z;
}

/* Stirlerr(n) = log(n!) - log( sqrt(2*pi*n)*(n/e)^n )
*     = log Gamma(n+1) - 1/2 * [log(2*pi) + log(n)] - n*[log(n) - 1]
*     = log Gamma(n+1) - (n + 1/2) * log(n) + n - log(2*pi)/2 */
Scalar SpecFunc::Stirlerr(const UnsignedInteger n)
{
  static const Scalar stirlerrTable[26] =
  {
    0.000000000000000000000, 8.10614667953272582e-02, 4.13406959554092941e-02,
    2.76779256849983391e-02, 2.07906721037650931e-02, 1.66446911898211922e-02,
    1.38761288230707480e-02, 1.18967099458917701e-02, 1.04112652619720965e-02,
    9.25546218271273292e-03, 8.33056343336287126e-03, 7.57367548795184079e-03,
    6.94284010720952987e-03, 6.40899418800420707e-03, 5.95137011275884774e-03,
    5.55473355196280137e-03, 5.20765591960964044e-03, 4.90139594843473786e-03,
    4.62915374933402859e-03, 4.38556024923232427e-03, 4.16631969199692246e-03,
    3.96795421864085962e-03, 3.78761806844443458e-03, 3.62296022468309471e-03,
    3.47202138297876696e-03, 3.33315563672809288e-03
  };
  if (n < 26) return stirlerrTable[n];
  static Scalar S0 = 8.33333333333333333e-02;
  static Scalar S1 = 2.77777777777777778e-03;
  static Scalar S2 = 7.93650793650793651e-04;
  static Scalar S3 = 5.95238095238095238e-04;
  static Scalar S4 = 8.41750841750841751e-04;
  const Scalar nn = (1.0 * n) * n;
  if (n > 2559) return (S0 - S1 / nn) / n;
  if (n > 82)  return (S0 - (S1 - S2 / nn) / nn) / n;
  if (n > 50)  return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
  return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
}

// Hypergeometric functions have been moved to HyperGeomFunctions.cxx

// Erf function Erf(x) = 2 / sqrt(Pi) . \int_0^x \exp(-t^2) dt
Scalar SpecFunc::Erf(const Scalar x)
{
  return Faddeeva::erf(x);
}

Complex SpecFunc::Erf(const Complex & z)
{
  return Faddeeva::erf(z);
}

// Erf function ErfI(x) = -i.erf(ix)
Scalar SpecFunc::ErfI(const Scalar x)
{
  return Faddeeva::erfi(x);
}

Complex SpecFunc::ErfI(const Complex & z)
{
  return Faddeeva::erfi(z);
}

// Erf function ErfC(x) = 1 - Erf(x)
Scalar SpecFunc::ErfC(const Scalar x)
{
  return Faddeeva::erfc(x);
}

Complex SpecFunc::ErfC(const Complex & z)
{
  return Faddeeva::erfc(z);
}

// Erf function ErfCX(x) = exp(x^2).erfC(x)
Scalar SpecFunc::ErfCX(const Scalar x)
{
  return Faddeeva::erfcx(x);
}

Complex SpecFunc::ErfCX(const Complex & z)
{
  return Faddeeva::erfcx(z);
}

// Inverse of the Erf function
// We use a rational approximation followed by one Halley's iteration (higher order Newton iteration)
Scalar SpecFunc::ErfInverse(const Scalar x)
{
  if (x == 1.0) return Infinity;
  if (x == -1.0) return -Infinity;
  // Linear regime: the 0.5 * (x + 1) shift below rounds to 0.5 for
  // tiny |x| and the approximation underflows to 0. The linear term
  // erfinv(x) = sqrt(pi)/2 * x + O(x^3) is accurate to machine
  // precision for |x| < 1e-10.
  if (std::abs(x) < 1.0e-10) return 0.5 * std::sqrt(M_PI) * x;
  Scalar p = 0.5 * (x + 1.0);
  static const Scalar a[6] =
  {
    -3.969683028665376e+01,  2.209460984245205e+02,
      -2.759285104469687e+02,  1.383577518672690e+02,
      -3.066479806614716e+01,  2.506628277459239e+00
    };
  static const Scalar b[5] =
  {
    -5.447609879822406e+01,  1.615858368580409e+02,
      -1.556989798598866e+02,  6.680131188771972e+01,
      -1.328068155288572e+01
    };
  static const Scalar c[6] =
  {
    -7.784894002430293e-03, -3.223964580411365e-01,
      -2.400758277161838e+00, -2.549732539343734e+00,
      4.374664141464968e+00,  2.938163982698783e+00
    };
  static const Scalar d[4] =
  {
    7.784695709041462e-03,  3.224671290700398e-01,
    2.445134137142996e+00,  3.754408661907416e+00
  };
  Scalar q = -1.0;
  Scalar t = -1.0;
  Scalar u = -1.0;
  q = std::min(p, 1.0 - p);
  if (q > 0.02425)
  {
    /* Rational approximation for central region. */
    u = q - 0.5;
    t = u * u;
    u = u * (((((a[0] * t + a[1]) * t + a[2]) * t + a[3]) * t + a[4]) * t + a[5])
        / (((((b[0] * t + b[1]) * t + b[2]) * t + b[3]) * t + b[4]) * t + 1.0);
  }
  else
  {
    /* Rational approximation for tail region. */
    t = sqrt(-2.0 * std::log(q));
    u = (((((c[0] * t + c[1]) * t + c[2]) * t + c[3]) * t + c[4]) * t + c[5])
        / ((((d[0] * t + d[1]) * t + d[2]) * t + d[3]) * t + 1.0);
  }
  /* The relative error of the approximation has absolute value less
     than 1.15e-9.  One iteration of Halley's rational method (third
     order) gives full machine precision... */
  t = 0.5 + 0.5 * Erf(u * M_SQRT1_2) - q;    /* f(u) = error */
  // 2.50662827463100050241576528481 = sqrt(2.pi)
  t = t * 2.50662827463100050241576528481 * std::exp(0.5 * u * u);   /* f(u)/df(u) */
  u = u - t / (1.0 + 0.5 * u * t);     /* Halley's method */
  return (p > 0.5 ? -M_SQRT1_2 * u : M_SQRT1_2 * u);
}

/* Evaluation of the principal branch of Lambert W function.
   Based on formulas exposed in:
   Robert M. Corless, G. H. Gonnet, D. E. G. Hare, D. J. Jeffrey, and D. E. Knuth, "On the Lambert W Function", Advances in Computational Mathematics, volume 5, 1996, pp. 329--359, https://doi.org/10.1007/BF02124750
*/
Scalar SpecFunc::LambertW(const Scalar x,
                          const Bool principal)
{
  Scalar w = -1.0;
  // -0.36787944117144232159552377016146086 = -1 / exp(1)
  if (x <= -0.3678794411714423215955238) return w;
  // Principal branch, defined over [-1/e,+inf], LambertW >= -1
  if (principal)
  {
    if (x == 0) return 0.0;
    if(x < 6.46) w = x * (3.0 + 4.0 * x) / (3.0 + x * (7.0 + 2.5 * x));
    // Large argument, use the asymptotic expansion (Corless et al. 1996, eq. 4.19)
    else
    {
      const Scalar t1 = std::log(x);
      w = t1 - std::log(t1);
    }
  }
  // Second real branch, defined over [-1/e, 0[, LambertW <= -1
  else
  {
    if (x >= 0.0) return - std::numeric_limits<Scalar>::infinity();
    if (x < -0.1) w = -2.0;
    else
    {
      const Scalar t1 = std::log(-x);
      w = t1 - std::log(-t1);
    }
  }
  // Halley's iteration
  for (UnsignedInteger i = 0; i < 3; ++i)
  {
    const Scalar expW = std::exp(w);
    const Scalar numerator = w * expW - x;
    const Scalar dw = numerator / (expW * (w + 1.0) - 0.5 * (w + 2.0) * numerator / (w + 1.0));
    w -= dw;
  }
  return w;
}

// Accurate evaluation of log(1+z) for |z|<<1
Complex SpecFunc::Log1p(const Complex & z)
{
  const Scalar modulus = std::abs(z);
  if (modulus < 1.0e-150)
  {
    // log(1+z) = z - z^2/2 + O(|z|^3).  Form the quadratic term from
    // pre-scaled squares so that a subnormal y^2/2 survives the rounding of
    // y^2 before halving.
    const Scalar realPart = z.real();
    const Scalar imaginaryPart = z.imag();
    const Scalar halfImaginarySquare = (0.5 * imaginaryPart) * imaginaryPart;
    const Scalar halfRealSquare = (0.5 * realPart) * realPart;
    const Scalar logModulus = realPart + (halfImaginarySquare - halfRealSquare);
    return Complex(logModulus, std::atan2(imaginaryPart, 1.0 + realPart));
  }
  if (modulus < 0.5)
  {
    // |1+z|^2 = 1 + 2 Re(z) + |z|^2, and log1p keeps the small real part
    // accurate even when it is far below the scale of 1.
    const Scalar logModulus = 0.5 * std::log1p(2.0 * z.real() + std::norm(z));
    return Complex(logModulus, std::atan2(z.imag(), 1.0 + z.real()));
  }
  return std::log(1.0 + z);
}

// Accurate evaluation of exp(z)-1 for all complex z
Complex SpecFunc::Expm1(const Complex & z)
{
  // exp(z) - 1 = 2 exp(z/2) sinh(z/2) has no cancellation near zero.
  // For Re(z) < -1/2, exp(z) is bounded by exp(-1/2) and the direct
  // difference is accurate; this also avoids underflow of exp(z/2) and
  // sinh(z/2) when Re(z) is very negative.
  // For tiny arguments the hyperbolic form loses subnormal components when
  // z is halved; the quadratic expansion is exact to double precision there.
  // For Re(z) > 1, exp(z) - 1 loses at most one bit to cancellation, while
  // the hyperbolic product can overflow intermediate factors and its
  // components even when the result components are representable.
  if (std::abs(z) < 1.0e-8) return z + 0.5 * z * z;
  if ((z.real() >= -0.5) && (z.real() <= 1.0))
  {
    // exp(x + i y) - 1 = (exp(x) cos(y) - 1) + i exp(x) sin(y).  The real part
    // is written with expm1 and the half-angle identity to avoid cancellation;
    // the imaginary part uses y directly so subnormal imaginary components
    // are not lost when halving z.
    const Scalar exponential = std::exp(z.real());
    const Scalar halfSine = std::sin(0.5 * z.imag());
    const Scalar realPart = std::expm1(z.real()) - 2.0 * exponential * halfSine * halfSine;
    const Scalar imaginaryPart = exponential * std::sin(z.imag());
    return Complex(realPart, imaginaryPart);
  }
  if ((z.real() > 1.0) && (z.real() <= SpecFunc::LogMaxScalar))
  {
    // When exp(Re(z)) is finite, multiply each trigonometric component
    // directly so tiny components are rounded only once.
    const Scalar exponential = std::exp(z.real());
    return Complex(exponential * std::cos(z.imag()) - 1.0,
                   exponential * std::sin(z.imag()));
  }
  if ((z.real() > SpecFunc::LogMaxScalar) && (z.real() < 1000.0))
  {
    // std::exp(z) can overflow an intermediate exp(Re(z)) even when both
    // components exp(Re(z)) cos(Im(z)) and exp(Re(z)) sin(Im(z)) are
    // representable.  Split Re(z) = k log(2) + r and apply the power-of-two
    // scaling after forming the bounded trigonometric product.
    const SignedInteger exponent = static_cast<SignedInteger>(std::floor(z.real() / M_LN2));
    const Scalar exponentValue = 1.0 * exponent;
    const Scalar product = exponentValue * M_LN2;
    const Scalar productError = std::fma(exponentValue, M_LN2, -product);
    const Scalar negatedProduct = -product;
    const Scalar remainderHigh = z.real() + negatedProduct;
    const Scalar virtualNegatedProduct = remainderHigh - z.real();
    const Scalar virtualReal = remainderHigh - virtualNegatedProduct;
    const Scalar remainderRounding = (z.real() - virtualReal)
                                     + (negatedProduct - virtualNegatedProduct);
    // Split log(2) so the large product does not lose the low bits of the
    // reduced argument near the upper double range.
    const Scalar logTwoLow = 2.3190468138462996e-17;
    const Scalar remainderLow = remainderRounding - productError
                                - exponentValue * logTwoLow;
    const Scalar exponential = std::exp(remainderHigh) * (1.0 + remainderLow);
    const Scalar realPart = exponential * std::cos(z.imag());
    const Scalar imaginaryPart = exponential * std::sin(z.imag());
    // std::ldexp requires an int exponent.
    return Complex(std::ldexp(realPart, static_cast<int>(exponent)) - 1.0,
                   std::ldexp(imaginaryPart, static_cast<int>(exponent)));
  }
  return std::exp(z) - 1.0;
}

// Accurate evaluation of log(1-exp(-x)) for all x > 0
Complex SpecFunc::Log1MExp(const Scalar x)
{
  if (!(x > 0.0)) throw InvalidArgumentException(HERE) << "Error: x must be positive";
  if (x <= M_LN2) return std::log(-expm1(-x));
  return log1p(-std::exp(-x));
}

// Integer log2
UnsignedInteger SpecFunc::Log2(const Unsigned64BitsInteger n)
{
  if (!(n > 0)) throw InvalidArgumentException(HERE) << "Error: n must be positive";

  // De Bruijn sequence
  const UnsignedInteger tab64[64] =
  {
    63,  0, 58,  1, 59, 47, 53,  2,
    60, 39, 48, 27, 54, 33, 42,  3,
    61, 51, 37, 40, 49, 18, 28, 20,
    55, 30, 34, 11, 43, 14, 22,  4,
    62, 57, 46, 52, 38, 26, 32, 41,
    50, 36, 17, 19, 29, 10, 13, 21,
    56, 45, 25, 31, 35, 16,  9, 12,
    44, 24, 15,  8, 23,  7,  6,  5
  };

  // Bit-twiddling trick (isolating the highest set bit and using a De Bruijn
  // lookup table), adapted from Henry S. Warren Jr., Hacker's Delight,
  // 2nd ed., Addison-Wesley, 2012.
  Unsigned64BitsInteger value = n;
  value |= value >> 1;
  value |= value >> 2;
  value |= value >> 4;
  value |= value >> 8;
  value |= value >> 16;
  value |= value >> 32;

  return tab64[((Unsigned64BitsInteger)((value - (value >> 1)) * 0x07EDD5E59A4E28C2)) >> 58];
}

// Compute the smallest power of two greater or equal to the given n
UnsignedInteger SpecFunc::NextPowerOfTwo(const UnsignedInteger n)
{
  UnsignedInteger powerOfTwo = 1;
  while (powerOfTwo < n) powerOfTwo <<= 1;
  return powerOfTwo;
}

// Integer power
Scalar SpecFunc::IPow(const Scalar x, const SignedInteger n)
{
  if (n == 0) return 1.0;
  if (x == 0) return 0.0;
  if (x < 0.0)
  {
    if (n % 2) return -std::pow(-x, 1.0 * n);
    return std::pow(-x, 1.0 * n);
  }
  return std::pow(x, 1.0 * n);
}

UnsignedInteger SpecFunc::IPow(const UnsignedInteger m, const UnsignedInteger n)
{
  if (n == 0) return 1;
  if (m == 0) return 0;
  // Saturate at the largest representable value instead of wrapping around: a
  // power which does not fit in an UnsignedInteger is used as a budget, and a
  // wrapped value would silently cancel the effort it is meant to bound (the
  // iteration budget 10000^dimension of the CDF of a unimodal distribution
  // becomes 0 from dimension 5 on). Squaring the factor is protected as well.
  const UnsignedInteger maxValue = std::numeric_limits<UnsignedInteger>::max();
  UnsignedInteger value = 1;
  UnsignedInteger exponent = n;
  UnsignedInteger factor = m;
  while (exponent)
  {
    if (exponent & 1)
    {
      if (value > maxValue / factor) return maxValue;
      value *= factor;
    }
    exponent >>= 1;
    if (exponent)
    {
      if (factor > maxValue / factor) factor = maxValue;
      else factor *= factor;
    }
  }
  return value;
}

// Integer root
Scalar SpecFunc::IRoot(const Scalar x, const SignedInteger n)
{
  if (n == 0) throw InvalidArgumentException(HERE) << "Cannot take the zeroth root of anything!";
  if (x == 0) return 0.0;
  if (x < 0.0)
  {
    if (n % 2 == 0) throw InvalidArgumentException(HERE) << "Cannot take an even root of a negative number";
    return -std::pow(-x, 1.0 / n);
  }
  return std::pow(x, 1.0 / n);
}


// Compute the number of bits sets to 1 in n
// Best known algorithm for 64 bits n and fast multiply
UnsignedInteger SpecFunc::BitCount(const Unsigned64BitsInteger n)
{
  // types and constants used in the functions below

  const Unsigned64BitsInteger m1 = 0x5555555555555555; //binary: 0101...
  const Unsigned64BitsInteger m2 = 0x3333333333333333; //binary: 00110011..
  const Unsigned64BitsInteger m4 = 0x0f0f0f0f0f0f0f0f; //binary:  4 zeros,  4 ones ...
  const Unsigned64BitsInteger h01 = 0x0101010101010101; //the sum of 256 to the power of 0,1,2,3...

  // This uses fewer arithmetic operations than any other known
  // implementation on machines with fast multiplication.
  // It uses 12 arithmetic operations, one of which is a multiply.
  Unsigned64BitsInteger x = n;
  x -= (x >> 1) & m1;             // put count of each 2 bits into those 2 bits
  x = (x & m2) + ((x >> 2) & m2); // put count of each 4 bits into those 4 bits
  x = (x + (x >> 4)) & m4;        // put count of each 8 bits into those 8 bits
  return (x * h01) >> 56;         // returns left 8 bits of x + (x << 8) + (x << 16) + (x << 24) + ...
}

UnsignedInteger SpecFunc::BinomialCoefficient(const UnsignedInteger n,
    const UnsignedInteger k)
{
  if (k > n) return 0; // by convention
  const UnsignedInteger maxUInt = SpecFunc::MaxUnsignedInteger;
  UnsignedInteger value = 1;
  for (UnsignedInteger i = 0; i < std::min(k, n - k); ++ i)
  {
    if (value > maxUInt / (n - i))
      throw InvalidArgumentException(HERE) << "Binomial coefficient would overflow integer limit " << maxUInt;
    value *= n - i;
    value /= i + 1;
  }
  return value;
}

Scalar SpecFunc::LogBinomialCoefficient(const UnsignedInteger n,
                                        const UnsignedInteger k)
{
  if (k > n) return LowestScalar; // by convention
  if ((k == n) || (k == 0)) return 0.0;
  return -LogBeta(k + 1.0, n - k + 1.0) - std::log1p(n);
}

// Log-sum-exp of two logarithms: log(exp(logA) + exp(logB))
Scalar SpecFunc::LogSumExp(const Scalar logA, const Scalar logB)
{
  // NaN must propagate
  if (logA != logA) return logA;
  if (logB != logB) return logB;
  if (logA == LowestScalar) return logB;
  if (logB == LowestScalar) return logA;
  const Scalar maximum = std::max(logA, logB);
  if (maximum == Infinity) return Infinity;
  return maximum + std::log1p(std::exp(-std::abs(logA - logB)));
}

// Log-sum-exp of a collection of logarithms
Scalar SpecFunc::LogSumExp(const Point & logValues)
{
  const UnsignedInteger size = logValues.getSize();
  if (size == 0) return LowestScalar;
  Scalar maximum = LowestScalar;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    // NaN must propagate
    if (logValues[i] != logValues[i]) return logValues[i];
    if (logValues[i] > maximum) maximum = logValues[i];
  }
  if (maximum == LowestScalar) return LowestScalar;
  if (maximum == Infinity) return Infinity;
  // Kahan compensated summation of the shifted exponentials. The terms are
  // nonnegative and lie in [0, 1], so their sum is O(1) and the largest term
  // is 1: the sum cannot underflow. Kahan compensation keeps the summation
  // error at the level of one ulp of the Scalar result, which is the precision
  // of the input and output values.
  const Scalar logMaximum = maximum;
  Scalar sum = 0.0;
  Scalar error = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar y = std::exp(logValues[i] - logMaximum) - error;
    const Scalar t = sum + y;
    error = (t - sum) - y;
    sum = t;
  }
  return logMaximum + std::log(sum);
}

Scalar SpecFunc::AccurateSum(const Point & v)
{
#ifdef OPENTURNS_HAVE_MPFR
  boost::multiprecision::mpfr_float_500 sum(0.0);
  for (UnsignedInteger i = 0; i < v.getSize(); ++i)
    sum += v[i];
  return sum.convert_to<Scalar>();
#else
  // Here we use Kahan's compensated summation
  Scalar sum = 0.0;
  Scalar error = 0.0;
  for (UnsignedInteger i = 0; i < v.getSize(); ++i)
  {
    const Scalar y = v[i] - error;
    const Scalar t = sum + y;
    error = (t - sum) - y;
    sum = t;
  }
  return sum;
#endif
}

Scalar SpecFunc::Clip01(const Scalar proba, const Bool tail)
{
  const Scalar prob = std::clamp(proba, 0.0, 1.0);
  return tail ? 0.5 + (0.5 - prob) : prob;
}

Scalar SpecFunc::Clip(const Scalar x, const Scalar a, const Scalar b)
{
  if (!(a < b)) throw InvalidArgumentException(HERE) << "Expected a=" << a << " to be strictly less than b=" << b;
  return std::clamp(x, a, b);
}

// Whether the point contains a NaN component. Infinite components are not NaN.
Bool SpecFunc::HasNaN(const Point & point)
{
  const UnsignedInteger size = point.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
    if (std::isnan(point[i])) return true;
  return false;
}

// Whether the sample contains a NaN component. Infinite components are not NaN.
Bool SpecFunc::HasNaN(const Sample & sample)
{
  const UnsignedInteger size = sample.getSize();
  const UnsignedInteger dimension = sample.getDimension();
  for (UnsignedInteger i = 0; i < size; ++i)
    for (UnsignedInteger j = 0; j < dimension; ++j)
      if (std::isnan(sample(i, j))) return true;
  return false;
}

namespace
{
// A double-double value high + low used to carry the rounding residual of an
// argument reduction.
struct CompensatedScalar
{
  Scalar high;
  Scalar low;
};

CompensatedScalar addCompensated(const CompensatedScalar & first,
                                 const CompensatedScalar & second)
{
  const Scalar highSum = first.high + second.high;
  const Scalar secondVirtual = highSum - first.high;
  const Scalar firstVirtual = highSum - secondVirtual;
  const Scalar secondRounding = second.high - secondVirtual;
  const Scalar firstRounding = first.high - firstVirtual;
  const Scalar lowSum = firstRounding + secondRounding + first.low + second.low;
  const Scalar high = highSum + lowSum;
  const Scalar lowVirtual = high - highSum;
  const Scalar highVirtual = high - lowVirtual;
  const Scalar low = (highSum - highVirtual) + (lowSum - lowVirtual);
  return {high, low};
}

CompensatedScalar multiplyCompensated(const CompensatedScalar & first,
                                      const CompensatedScalar & second)
{
  const Scalar product = first.high * second.high;
  const Scalar productError = std::fma(first.high, second.high, -product);
  const Scalar lowSum = productError + first.high * second.low
                        + first.low * second.high;
  const Scalar high = product + lowSum;
  const Scalar lowVirtual = high - product;
  const Scalar highVirtual = high - lowVirtual;
  const Scalar low = (product - highVirtual) + (lowSum - lowVirtual);
  return {high, low};
}

// Binary digits of 1/(2*pi) after the binary point, stored most significant
// word first. 2304 bits cover the largest product of two binary64 values: a
// 106-bit significand shifted by at most 1942 bits, plus the 192-bit window
// extracted by the Payne-Hanek reduction below. The reduction follows M. Payne
// and R. Hanek, "Radian reduction for trigonometric functions", SIGNUM
// Newsletter, 18(1), 19-24, 1983, and the fdlibm __kernel_rem_pio2 layout.
const Unsigned64BitsInteger InvTwoPiWords[36] = {
  0x28be60db9391054aULL, 0x7f09d5f47d4d3770ULL, 0x36d8a5664f10e410ULL,
  0x7f9458eaf7aef158ULL, 0x6dc91b8e909374b8ULL, 0x01924bba82746487ULL,
  0x3f877ac72c4a69cfULL, 0xba208d7d4baed121ULL, 0x3a671c09ad17df90ULL,
  0x4e64758e60d4ce7dULL, 0x272117e2ef7e4a0eULL, 0xc7fe25fff7816603ULL,
  0xfbcbc462d6829b47ULL, 0xdb4d9fb3c9f2c26dULL, 0xd3d18fd9a797fa8bULL,
  0x5d49eeb1faf97c5eULL, 0xcf41ce7de294a4baULL, 0x9afed7ec47e35742ULL,
  0x1580cc11bf1edaeaULL, 0xfc33ef0826bd0d87ULL, 0x6a78e45857b986c2ULL,
  0x19666157c5281a10ULL, 0x237ff620135cc9ccULL, 0x41818555b29cea32ULL,
  0x58389ef0231ad1f1ULL, 0x0670d9f3773a024aULL, 0xa0d6711da2e58729ULL,
  0xb76bd13455c6414fULL, 0xa97fc1c14fdf8cfaULL, 0x0cb0b793e60c9f6eULL,
  0xf0cf49bbdac797beULL, 0x27ce87cd72bc9fc7ULL, 0x61fc48641f1f091aULL,
  0xbe9bb55dcb4c10ceULL, 0xc571852d674670f0ULL, 0xb12b50534b174003ULL,
};

// Reduce a nonnegative exact value M * 2^shift modulo 2*pi, where M is given
// by four little-endian 32-bit limbs and shift is nonnegative. The low 192
// bits of M times the Payne-Hanek window of 1/(2*pi) give the fractional part
// of M * 2^shift / (2*pi), which is scaled back to a phase in [0, 2*pi).
CompensatedScalar reduceBinaryMantissaModuloTwoPi(const Unsigned64BitsInteger * mantissaLimbs,
                                                   const UnsignedInteger shift)
{
  const UnsignedInteger wordIndex = shift / 64;
  const UnsignedInteger bitOffset = shift % 64;
  Unsigned64BitsInteger reductionWindow[3] = {0, 0, 0};
  if (bitOffset == 0)
  {
    reductionWindow[0] = InvTwoPiWords[wordIndex];
    reductionWindow[1] = InvTwoPiWords[wordIndex + 1];
    reductionWindow[2] = InvTwoPiWords[wordIndex + 2];
  }
  else
  {
    const UnsignedInteger inverseOffset = 64 - bitOffset;
    reductionWindow[0] = (InvTwoPiWords[wordIndex] << bitOffset)
                         | (InvTwoPiWords[wordIndex + 1] >> inverseOffset);
    reductionWindow[1] = (InvTwoPiWords[wordIndex + 1] << bitOffset)
                         | (InvTwoPiWords[wordIndex + 2] >> inverseOffset);
    reductionWindow[2] = (InvTwoPiWords[wordIndex + 2] << bitOffset)
                         | (InvTwoPiWords[wordIndex + 3] >> inverseOffset);
  }
  const Unsigned64BitsInteger lowWordMask = 0xffffffffULL;
  const Unsigned64BitsInteger windowLimbs[6] = {
    reductionWindow[2] & lowWordMask, reductionWindow[2] >> 32,
    reductionWindow[1] & lowWordMask, reductionWindow[1] >> 32,
    reductionWindow[0] & lowWordMask, reductionWindow[0] >> 32
  };
  Unsigned64BitsInteger fractionLimbs[6] = {0, 0, 0, 0, 0, 0};
  for (UnsignedInteger mantissaIndex = 0; mantissaIndex < 4; ++mantissaIndex)
  {
    Unsigned64BitsInteger productCarry = 0;
    for (UnsignedInteger windowIndex = 0; mantissaIndex + windowIndex < 6; ++windowIndex)
    {
      const Unsigned64BitsInteger total = productCarry
                                          + mantissaLimbs[mantissaIndex] * windowLimbs[windowIndex]
                                          + fractionLimbs[mantissaIndex + windowIndex];
      fractionLimbs[mantissaIndex + windowIndex] = total & lowWordMask;
      productCarry = total >> 32;
    }
  }
  CompensatedScalar fraction{0.0, 0.0};
  for (UnsignedInteger reverseIndex = 0; reverseIndex < 6; ++reverseIndex)
  {
    const UnsignedInteger limbIndex = 5 - reverseIndex;
    const SignedInteger scale = 32 * static_cast<SignedInteger>(limbIndex) - 192;
    // The int exponent is required by std::ldexp.
    const Scalar term = std::ldexp(1.0 * fractionLimbs[limbIndex], static_cast<int>(scale));
    fraction = addCompensated(fraction, CompensatedScalar{term, 0.0});
  }
  const CompensatedScalar twoPi{6.283185307179586, 2.4492935982947064e-16};
  return multiplyCompensated(fraction, twoPi);
}

// Reduce |first * second| modulo 2*pi when the product overflows the scalar
// range, without requiring a wider exponent range. The exact product is
// written as M * 2^productShift with a 106-bit integer M; a Payne-Hanek bit
// window of 1/(2*pi) starting at productShift gives its phase in [0, 2*pi).
// On return magnitudeMantissa * 2^magnitudeExponent is |first * second|.
CompensatedScalar reduceOverflowingProduct(const Scalar first,
                                           const Scalar second,
                                           Scalar & magnitudeMantissa,
                                           SignedInteger & magnitudeExponent)
{
  // The int exponents are required by std::frexp.
  int firstExponent = 0;
  int secondExponent = 0;
  const Scalar firstMantissa = std::frexp(std::abs(first), &firstExponent);
  const Scalar secondMantissa = std::frexp(std::abs(second), &secondExponent);
  const Scalar mantissaProduct = firstMantissa * secondMantissa;
  magnitudeMantissa = mantissaProduct + std::fma(firstMantissa, secondMantissa, -mantissaProduct);
  const SignedInteger totalExponent = static_cast<SignedInteger>(firstExponent)
                                      + static_cast<SignedInteger>(secondExponent);
  magnitudeExponent = totalExponent;
  // Both factors exceed one when their product overflows, so their shifted
  // 53-bit significands form a 106-bit integer product.
  const Unsigned64BitsInteger firstSignificand =
      static_cast<Unsigned64BitsInteger>(std::ldexp(firstMantissa, 53));
  const Unsigned64BitsInteger secondSignificand =
      static_cast<Unsigned64BitsInteger>(std::ldexp(secondMantissa, 53));
  const Unsigned64BitsInteger lowWordMask = 0xffffffffULL;
  const Unsigned64BitsInteger firstLow = firstSignificand & lowWordMask;
  const Unsigned64BitsInteger firstHigh = firstSignificand >> 32;
  const Unsigned64BitsInteger secondLow = secondSignificand & lowWordMask;
  const Unsigned64BitsInteger secondHigh = secondSignificand >> 32;
  const Unsigned64BitsInteger lowProduct = firstLow * secondLow;
  const Unsigned64BitsInteger middleProduct = firstHigh * secondLow + firstLow * secondHigh;
  const Unsigned64BitsInteger highProduct = firstHigh * secondHigh;
  Unsigned64BitsInteger mantissaLimbs[4] = {0, 0, 0, 0};
  mantissaLimbs[0] = lowProduct & lowWordMask;
  Unsigned64BitsInteger carry = lowProduct >> 32;
  Unsigned64BitsInteger currentLimb = middleProduct + carry;
  mantissaLimbs[1] = currentLimb & lowWordMask;
  carry = currentLimb >> 32;
  currentLimb = highProduct + carry;
  mantissaLimbs[2] = currentLimb & lowWordMask;
  mantissaLimbs[3] = currentLimb >> 32;
  const SignedInteger productShift = totalExponent - 106;
  return reduceBinaryMantissaModuloTwoPi(mantissaLimbs,
                                         static_cast<UnsignedInteger>(productShift));
}

Complex computeSinCosOfPhase(const CompensatedScalar & phase)
{
  const Scalar sineHigh = std::sin(phase.high);
  const Scalar cosineHigh = std::cos(phase.high);
  if (phase.low == 0.0)
    return Complex(cosineHigh, sineHigh);
  const Scalar sineLow = std::sin(phase.low);
  const Scalar cosineLow = std::cos(phase.low);
  return Complex(cosineHigh * cosineLow - sineHigh * sineLow,
                 sineHigh * cosineLow + cosineHigh * sineLow);
}
} // anonymous namespace

Complex SpecFunc::SinCos(const Scalar x)
{
  const Scalar magnitude = std::abs(x);
  if (!std::isfinite(x) || (magnitude < std::ldexp(1.0, 52)))
    return Complex(std::cos(x), std::sin(x));
  // The int exponent is required by std::frexp.
  int binaryExponent = 0;
  const Scalar binaryMantissa = std::frexp(magnitude, &binaryExponent);
  const Unsigned64BitsInteger significand =
      static_cast<Unsigned64BitsInteger>(std::ldexp(binaryMantissa, 53));
  const Unsigned64BitsInteger lowWordMask = 0xffffffffULL;
  Unsigned64BitsInteger mantissaLimbs[4] = {
    significand & lowWordMask, significand >> 32, 0, 0
  };
  const UnsignedInteger shift = static_cast<UnsignedInteger>(binaryExponent - 53);
  const CompensatedScalar phase = reduceBinaryMantissaModuloTwoPi(mantissaLimbs, shift);
  const Complex direction = computeSinCosOfPhase(phase);
  return (x < 0.0) ? std::conj(direction) : direction;
}

Complex SpecFunc::SinCos(const Scalar first,
                         const Scalar second)
{
  const Scalar product = first * second;
  if (!std::isfinite(product))
  {
    if (!std::isfinite(first) || !std::isfinite(second)) return Complex(0.0);
    if ((first == 0.0) || (second == 0.0)) return Complex(1.0);
    Scalar magnitudeMantissa = 0.0;
    SignedInteger magnitudeExponent = 0;
    const CompensatedScalar phase = reduceOverflowingProduct(first,
                                                             second,
                                                             magnitudeMantissa,
                                                             magnitudeExponent);
    const Complex direction = computeSinCosOfPhase(phase);
    return ((first < 0.0) != (second < 0.0)) ? std::conj(direction) : direction;
  }
  const Complex productDirection = SinCos(product);
  const Scalar productError = std::fma(first, second, -product);
  if (productError == 0.0) return productDirection;
  return productDirection * SinCos(productError);
}

Complex SpecFunc::SinCos(const Scalar firstHigh,
                         const Scalar firstLow,
                         const Scalar second)
{
  if (firstLow == 0.0) return SinCos(firstHigh, second);
  return SinCos(firstHigh, second) * SinCos(firstLow, second);
}

Scalar SpecFunc::Sinc(const Scalar x)
{
  if (std::abs(x) < 1.0e-4)
  {
    const Scalar square = x * x;
    return 1.0 - square / 6.0 + square * square / 120.0;
  }
  return SinCos(x).imag() / x;
}

Scalar SpecFunc::Sinc(const Scalar first,
                      const Scalar second)
{
  const Scalar product = first * second;
  if (!std::isfinite(product))
  {
    if (!std::isfinite(first) || !std::isfinite(second)) return 0.0;
    if ((first == 0.0) || (second == 0.0)) return 1.0;
    Scalar magnitudeMantissa = 0.0;
    SignedInteger magnitudeExponent = 0;
    const CompensatedScalar phase = reduceOverflowingProduct(first,
                                                             second,
                                                             magnitudeMantissa,
                                                             magnitudeExponent);
    const Complex direction = computeSinCosOfPhase(phase);
    // The int exponent is required by std::ldexp.
    return std::ldexp(direction.imag() / magnitudeMantissa,
                      -static_cast<int>(magnitudeExponent));
  }
  if (std::abs(product) < 1.0e-4) return Sinc(product);
  return SinCos(first, second).imag() / product;
}

Scalar SpecFunc::Sinc(const Scalar firstHigh,
                      const Scalar firstLow,
                      const Scalar second)
{
  if (firstLow == 0.0) return Sinc(firstHigh, second);
  const Scalar product = firstHigh * second;
  if (!std::isfinite(product))
  {
    if (!std::isfinite(firstHigh) || !std::isfinite(second)) return 0.0;
    const Complex direction = SinCos(firstHigh, firstLow, second);
    const Bool negativeProduct = ((firstHigh + firstLow) < 0.0) != (second < 0.0);
    const Scalar sine = negativeProduct ? -direction.imag() : direction.imag();
    // The int exponents are required by std::frexp.
    int firstExponent = 0;
    int secondExponent = 0;
    int normalizationExponent = 0;
    const Scalar firstMantissa = std::frexp(std::abs(firstHigh), &firstExponent);
    const Scalar secondMantissa = std::frexp(std::abs(second), &secondExponent);
    Scalar magnitudeMantissa = firstMantissa * secondMantissa * (1.0 + firstLow / firstHigh);
    magnitudeMantissa = std::frexp(magnitudeMantissa, &normalizationExponent);
    const SignedInteger magnitudeExponent = static_cast<SignedInteger>(firstExponent)
                                            + static_cast<SignedInteger>(secondExponent)
                                            + static_cast<SignedInteger>(normalizationExponent);
    // The int exponent is required by std::ldexp.
    return std::ldexp(sine / magnitudeMantissa,
                      -static_cast<int>(magnitudeExponent));
  }
  const Scalar productError = std::fma(firstHigh, second, -product)
                              + firstLow * second;
  const Scalar total = product + productError;
  if (std::abs(total) < 1.0e-4) return Sinc(total);
  return SinCos(firstHigh, firstLow, second).imag() / total;
}

END_NAMESPACE_OPENTURNS
