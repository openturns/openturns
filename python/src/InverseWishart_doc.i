%feature("docstring") OT::InverseWishart
R"RAW(Inverse-Wishart distribution.

Parameters
----------
V : 2-d sequence of float
    Scale matrix, positive definite of size :math:`p`.
    
    Default value is [[1.0]].
nu : float, :math:`\nu > p - 1`
    Degrees of freedom.
    
    Default value is 1.0.

See Also
--------
Wishart

Notes
-----
The distribution is of dimension :math:`\frac{p(p+1)}{2}` (without the symmetry terms).

The CDF is available in closed form for :math:`p=1`. For :math:`p=2` it is
computed by an exploration of the cells of significant probability content,
whose location and scale are controlled by the entry
*InverseWishart-CDFScaleFactor* of :class:`~openturns.ResourceMap`. For
:math:`p\geq 3` this exploration is not tractable, its cost growing
exponentially with the dimension :math:`p(p+1)/2`, and
:meth:`computeCDF` raises a ``NotYetImplementedException``.

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> p = 3
>>> nu = p + 1.0
>>> distribution = ot.InverseWishart(ot.CovarianceMatrix(p), nu)

Get a realization as covariance matrix:

>>> matrix = distribution.getRealizationAsMatrix()
>>> print(matrix)
[[  0.492128 -0.260455 -0.253392 ]
 [ -0.260455  1.44373  -0.799136 ]
 [ -0.253392 -0.799136  1.07088  ]]

Get a realization (to be interpreted as the lower triangle terms of the matrix,
line by line as a flat vector):

>>> flat = distribution.getRealization()
>>> print(flat)
[0.241637,0.0606503,0.190742,0.0930118,-0.890494,6.94252]

Draw a sample (also in flat format):

>>> sample = distribution.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseWishart::getNu
"Accessor to the degrees of freedom parameter.

Returns
-------
nu : float
    Degrees of freedom."

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseWishart::setNu
R"RAW(Accessor to the degrees of freedom parameter.

Parameters
----------
nu : float, :math:`\nu > 0`
    Degrees of freedom.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseWishart::getV
"Accessor to the scale parameter.

Returns
-------
V : :class:`~openturns.CovarianceMatrix`
    Scale matrix, positive definite of size :math:`p`."

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseWishart::setV
"Accessor to the scale parameter.

Parameters
----------
V : 2-d sequence of float
    Scale matrix, positive definite of size :math:`p`."

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseWishart::getRealizationAsMatrix
"Get one realization of the distribution as a covariance matrix.

Returns
-------
V : :class:`~openturns.CovarianceMatrix`
    A realization as a matrix"
