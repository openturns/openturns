//                                               -*- C++ -*-
/**
 * @brief The test file of class SymbolicGradient for standard methods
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

using namespace OT;
using namespace OT::Test;

int main(int, char *[])
{
  TESTPREAMBLE;
  OStream fullprint(std::cout);

  try
  {
    ResourceMap::Set("SymbolicParser-Backend", "ExprTk");
    Description inputNames(3);
    inputNames[0] = "x0";
    inputNames[1] = "x1";
    inputNames[2] = "x2";
    Description outputNames(1);
    outputNames[0] = "y0";
    Description formulas(1);
    formulas[0] = "x0^2+2*x1+3*x2^3";
    SymbolicEvaluation evaluation(inputNames, outputNames, formulas);
    SymbolicGradient gradient(evaluation);
    fullprint << "gradient=" << gradient << std::endl;
    Point point(3);
    point[0] = -1.0;
    point[1] =  4.0;
    point[2] = -4.0;
    fullprint << "value at " << point << "=" << gradient.gradient(point) << std::endl;
    const Matrix grad = gradient.gradient(point);
    assert_almost_equal(grad(0, 0), -2.0);
    assert_almost_equal(grad(1, 0), 2.0);
    assert_almost_equal(grad(2, 0), 144.0);
    // Check for symbolic differentiation with constants
    {
      SymbolicEvaluation f(Description(1, "x"), Description(1, "y"), Description(1, "e_*x^2+x*_e+cos(pi_*x)+sin(x*pi_)"));
      const SymbolicGradient fGradient(f);
      fullprint << fGradient.getFormula(0, 0) << std::endl;
      const Scalar value = fGradient.gradient(Point(1, 0.0))(0, 0);
      assert_almost_equal(value, std::exp(1.0) + std::acos(-1.0), 0.0, 1.0e-12);
      const Scalar scale = 9.486832980505138;
      const SymbolicFunction scaled(Description(1, "x"), Description(1, "x/9.486832980505138"));
      assert_almost_equal(scaled.gradient(Point(1, 1.0))(0, 0), 1.0 / scale, 0.0, 1.0e-15);
    }
  }
  catch (TestFailed & ex)
  {
    std::cerr << ex << std::endl;
    return ExitCode::Error;
  }

  return ExitCode::Success;
}
