//                                               -*- C++ -*-
/**
 *  @brief Numerical evaluation of the Dirichlet distribution CDF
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
#ifndef OPENTURNS_DIRICHLETCDF_HXX
#define OPENTURNS_DIRICHLETCDF_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/Point.hxx"
#include "openturns/Interval.hxx"

BEGIN_NAMESPACE_OPENTURNS

/* CDF of the Dirichlet distribution at a point.  theta holds the shape
   parameters of the active components and beta the shape parameter of the
   last component, so that the distribution has dimension theta.getSize().
   maximumOrder bounds the quadrature order, see
   Dirichlet-DefaultIntegrationSize; orders below three are raised to three as
   in the Dirichlet class. */
OT_API Scalar DirichletCDF(const Point & point,
                           const Point & theta,
                           const Scalar beta,
                           const UnsignedInteger maximumOrder);

/* Probability content of an interval, through the dedicated box rules.  The
   interval must be a subset of the range [0,1]**dimension with finite bounds.
   maximumOrder bounds the quadrature order; orders below three are raised to
   three as in the Dirichlet class.  The function returns false when no
   dedicated rule applies or when its estimate is unresolved, in which case
   the caller falls back to the generic multidimensional integration and the
   output argument is left untouched. */
OT_API Bool DirichletProbability(const Interval & interval,
                                 const Point & theta,
                                 const Scalar beta,
                                 const UnsignedInteger maximumOrder,
                                 Scalar & probability);

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_DIRICHLETCDF_HXX */
