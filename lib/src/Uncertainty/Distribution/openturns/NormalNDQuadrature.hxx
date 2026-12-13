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
    N(0, R). The caller checks that the box is not empty and that the rule is
    applicable; the value is neither checked nor clipped. */
OT_API Scalar NormalNDQuadrature(const Point & lower,
                                 const Point & upper,
                                 const CorrelationMatrix & correlation);

/** Probability content of a finite box by recursive conditioning, evaluated in
    the standardized coordinates of the standard representative N(0, R). The
    coordinate carrying the largest component of the eigenvector of the smallest
    eigenvalue of the correlation matrix is peeled, the conditional problem is
    standardized again, and the recursion stops at dimension three, where the
    box probability is exact. The one dimensional integral of each level is
    split at the abscissae where a conditional coordinate reaches a bound, with
    geometric clustering at the endpoints a layer reaches, and each panel is
    integrated by an adaptive Gauss-Kronrod rule. Available from dimension 4 to
    dimension 6. The caller checks that the box is not empty and that the
    correlation matrix is positive definite; the value is neither checked nor
    clipped. */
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

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_NORMALNDQUADRATURE_HXX */
