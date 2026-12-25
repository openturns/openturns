//                                               -*- C++ -*-
/**
 *  @brief Private helpers for hypergeometric function evaluation
 *
 *  This private header exposes the availability check of the large-argument
 *  asymptotic expansion of 1F1 to distributions that choose between the
 *  asymptotic evaluation and a generic quadrature.
 *
 *  Copyright 2026 Airbus-EDF-IMACS-ONERA-Phimeca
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
#ifndef OPENTURNS_HYPERGEOMFUNCTIONS_HXX
#define OPENTURNS_HYPERGEOMFUNCTIONS_HXX

#include "openturns/OTtypes.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace HyperGeomFunctions
{
// Tell whether the large-argument asymptotic expansion of 1F1(p1; q1; x)
// reaches double precision before its terms start growing.
Bool isHyperGeom1F1AsymptoticAvailable(const Scalar p1,
                                       const Scalar q1,
                                       const Complex & x);
} // namespace HyperGeomFunctions

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_HYPERGEOMFUNCTIONS_HXX */
