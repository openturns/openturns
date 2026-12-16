//                                               -*- C++ -*-
/**
 *  @brief Golden-section search for the extremum of a scalar function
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
#ifndef OPENTURNS_GOLDENSECTIONSEARCH_HXX
#define OPENTURNS_GOLDENSECTIONSEARCH_HXX

#include "openturns/OptimizationAlgorithmImplementation.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class GoldenSectionSearch
 *
 * Golden-section search for the extremum of a scalar function
 *
 * The search is performed on the bounded interval given by the bounds of the
 * optimization problem, and needs no derivative and no starting point. It
 * shrinks the interval by the golden ratio at each iteration, keeping the best
 * of two interior points. Discarding the other side preserves the extremum when
 * the objective is unimodal on the interval, and is otherwise a heuristic.
 */
class OT_API GoldenSectionSearch
  : public OptimizationAlgorithmImplementation
{
  CLASSNAME
public:

  /** Default constructor */
  GoldenSectionSearch();

  /** Constructor with parameters */
  explicit GoldenSectionSearch(const OptimizationProblem & problem);

  /** Virtual constructor */
  GoldenSectionSearch * clone() const override;

  /** Performs the actual computation */
  void run() override;

  /** String converter */
  String __repr__() const override;

protected:

  /** Check whether this problem can be solved by this solver */
  void checkProblem(const OptimizationProblem & problem) const override;

private:

}; /* class GoldenSectionSearch */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_GOLDENSECTIONSEARCH_HXX */
