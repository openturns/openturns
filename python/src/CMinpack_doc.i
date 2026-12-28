%feature("docstring") OT::CMinpack
"Interface to CMinpack.

This class exposes a least-squares solver from the non-linear optimization library [cminpack2007]_.

Parameters
----------
problem : :class:`~openturns.OptimizationProblem`
    Least-squares optimization problem to solve.

Notes
-----
The algorithm relies on the lmder function, based on first-order derivative.
Bound constraints, including half-bounded variables, are supported.
When CMinpack 1.4.0 or later is available, they are handled natively by the bound-constrained variant lmder_bc,
which may attain a bound exactly (including fixed variables with equal bounds).
With older CMinpack versions, a variable change (tanh for doubly-bounded variables,
exponential for half-bounded ones) is used instead; such a change only approaches a bound asymptotically.

More details are available `here <http://devernay.free.fr/hacks/cminpack/minpack-documentation.txt>`_.

See also
--------
AbdoRackwitz, Cobyla, NLopt, SQP, TNC

Examples
--------
>>> import openturns as ot
>>> dim = 2
>>> residualFunction = ot.SymbolicFunction(['x0', 'x1'], ['10*(x1-x0^2)', '0.5-x0', '0.3-2*x1'])
>>> problem = ot.LeastSquaresProblem(residualFunction)
>>> problem.setBounds(ot.Interval([-3.0] * dim, [5.0] * dim))
>>> algo = ot.CMinpack(problem)  # doctest: +SKIP
>>> algo.setStartingPoint([0.0] * dim)  # doctest: +SKIP
>>> algo.run()  # doctest: +SKIP
>>> result = algo.getResult()  # doctest: +SKIP
>>> x_star = result.getOptimalPoint()  # doctest: +SKIP
>>> y_star = result.getOptimalValue()  # doctest: +SKIP"

