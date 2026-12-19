//                                               -*- C++ -*-
/**
 *  @brief Tensor quadrature of the N-dimensional Normal distribution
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
#ifndef OPENTURNS_NORMALNDQUADRATURE_HXX
#define OPENTURNS_NORMALNDQUADRATURE_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/Point.hxx"
#include "openturns/Interval.hxx"
#include "openturns/CorrelationMatrix.hxx"

BEGIN_NAMESPACE_OPENTURNS

/** Distance, in marginal standard deviations, beyond which the standard normal
    density is below 1e-9 and its tail carries less than 1e-9 per coordinate */
OT_API Scalar NormalNDSignificantSupport();

/** Largest dimension in which the tensor quadrature is measured */
OT_API UnsignedInteger NormalNDMaximumDimension();

/** Relative mass which the restriction of the box to the significant support
    of the density may discard, as a fraction of the computed probability */
OT_API Scalar NormalNDRelativeTolerance();

/** Bounds of the box in the standardized coordinates of the standard
    representative N(0, R), once restricted to the numerical range and to the
    significant support of the density. Returns false when the restrictions
    leave an empty box. */
OT_API Bool NormalNDEffectiveBox(const Point & lowerBound,
                                 const Point & upperBound,
                                 const Point & mean,
                                 const Point & scale,
                                 const Point & rangeLower,
                                 const Point & rangeUpper,
                                 Point & lower,
                                 Point & upper);

/** Threshold of the smallest eigenvalue of the correlation matrix above which
    the tensor quadrature is trusted in the given dimension */
OT_API Scalar NormalNDMinimumEigenvalue(const UnsignedInteger dimension);

/** Number of nodes of the tensor quadrature in the given dimension, or zero
    when the count does not fit in the index type */
OT_API UnsignedInteger NormalNDNodeNumber(const UnsignedInteger dimension);

/** Whether the tensor quadrature is affordable in the given dimension,
    independently of the conditioning of the correlation matrix and of the
    width of the box */
OT_API Bool NormalNDAffordable(const UnsignedInteger dimension);

/** Largest width, in marginal standard deviations, of the given standardized
    box */
OT_API Scalar NormalNDMaximumWidth(const Point & lower, const Point & upper);

/** Probability content of a finite box by tensor Gauss-Kronrod quadrature,
    evaluated in the standardized coordinates of the standard representative
    N(0, R).

    The rule is the tensor product of one Gauss-Kronrod panel per coordinate:
    A. S. Kronrod, "Nodes and weights of quadrature formulas. Sixteen-place
    tables", Consultants Bureau, New York, 1965. The choice of the panel by
    dimension and the admissible width are measured properties of this
    implementation. The caller checks that the box is not empty and that the
    rule is applicable; the value is neither checked nor clipped. */
OT_API Scalar NormalNDQuadrature(const Point & lower,
                                 const Point & upper,
                                 const CorrelationMatrix & correlation);

/** Probability content of a finite box by recursive conditioning, evaluated in
    the standardized coordinates of the standard representative N(0, R).

    The decomposition into iterated one-dimensional integrals is Plackett's
    reduction formula:
      R. L. Plackett, "A reduction formula for normal multivariate integrals",
      Biometrika, 41(3-4), 351-360, 1954, DOI: 10.1093/biomet/41.3-4.351.
    The dimension-three leaf calls the deterministic trivariate routine
    translated from Genz's tvnl routine, based on:
      A. Genz, "Numerical computation of rectangular bivariate and trivariate
      normal and t probabilities", Statistics and Computing, 14(3), 251-260,
      2004, DOI: 10.1023/b:stco.0000035304.20635.31;
      Z. Drezner, "Computation of the trivariate normal integral", Mathematics
      of Computation, 62(205), 289-294, 1994,
      DOI: 10.1090/s0025-5718-1994-1185242-8.
    The quasi-Monte Carlo estimator of the multivariate normal probability is:
      A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
      Journal of Computational and Graphical Statistics, 1(2), 141-149, 1992,
      DOI: 10.1080/10618600.1992.10477010.

    The recursion peels the coordinate which the eigenspace of the smallest
    eigenvalue of the correlation matrix couples most, standardizes the
    conditional problem again and stops at dimension three. The one-dimensional
    integral of each level is split at the abscissae where a conditional
    coordinate reaches a bound, with geometric clustering at the endpoints a
    layer reaches, and each panel is integrated by an adaptive Gauss-Kronrod
    rule:
      A. S. Kronrod, "Nodes and weights of quadrature formulas. Sixteen-place
      tables", Consultants Bureau, New York, 1965.
    The panel placement and the
    tie-break between equally coupled coordinates, which selects the narrowest
    box, are heuristics of this implementation, not part of the cited methods.
    Available from dimension 4 to dimension 6. The caller checks that the box is
    not empty and that the correlation matrix is positive definite; the value is
    neither checked nor clipped. */
OT_API Scalar NormalNDConditionedQuadrature(const Point & lower,
                                            const Point & upper,
                                            const CorrelationMatrix & correlation);

/** Mass of the event which the restrictions of the quadrature on the box
    discard, bounded by the sum over the coordinates of the marginal tails
    beyond the effective bounds */
OT_API Scalar NormalNDTruncatedMass(const Interval & interval,
                                    const Point & mean,
                                    const Point & scale,
                                    const Point & lower,
                                    const Point & upper);

/** Largest probability an event contained in the box can carry: the smallest
    of the marginal probabilities of the box */
OT_API Scalar NormalNDMarginalBound(const Point & lower,
                                    const Point & upper);

/** Lower bound of the probability of the box which holds for any dependence:
    the union bound sum_j P(a_j < X_j < b_j) - (dimension - 1), and zero when
    that difference is negative. The bounds are given in the raw coordinates of
    the distribution, which is the form in which the caller holds them. */
OT_API Scalar NormalNDUnionLowerBound(const Point & lower,
                                      const Point & upper,
                                      const Point & mean,
                                      const Point & scale);

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_NORMALNDQUADRATURE_HXX */
