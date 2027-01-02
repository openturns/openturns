%feature("docstring") OT::FlippedCopula
R"RAW(Copula obtained by reflecting a chosen set of coordinates of a base copula.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

Let :math:`\vect{U}` be a random vector distributed according to a copula
:math:`C` of dimension :math:`\inputDim`. For a subset :math:`F` of
:math:`\{0, \dots, \inputDim-1\}`, the flipped copula is the distribution of
the random vector :math:`\tilde{\vect{U}}` defined by

.. math::
    \tilde{U}_i =
    \begin{cases}
    1 - U_i & \text{if } i \in F,\\
    U_i & \text{if } i \notin F.
    \end{cases}

Since reflection preserves the Lebesgue measure on :math:`[0,1]^{\inputDim}`,
the density, entropy and marginals are unchanged up to the coordinate
reflection, while dependence measures change sign accordingly.

Parameters
----------
copula : :class:`~openturns.Distribution`
    Base copula. It must satisfy ``copula.isCopula()``.
flippedIndices : sequence of int
    Distinct indices in :math:`[0, \inputDim - 1]` of the coordinates to
    flip. They are stored in sorted order.

Notes
-----
The CDF is evaluated by the exact inclusion-exclusion sum over the active
flipped coordinates, at a cost of :math:`O(2^k)` evaluations of the base CDF
where :math:`k` is the number of flipped coordinates strictly inside
:math:`(0, 1)`. Coordinates greater than or equal to 1 saturate and are left
out of the active sum. The alternating sum can suffer cancellation in the
lower and upper tails for a large number of flips; the computation uses a
compensated summation and does not clip the result.

Several special cases avoid this sum: an empty flip set delegates to the base
copula, an all-flipped copula is the survival copula of the base, and a
bivariate single flip uses a one-term marginal subtraction. When the base
copula is independent, the CDF and survival function factor as products. When
the base is a :class:`~openturns.NormalCopula`,
a :class:`~openturns.StudentCopula` with integral degrees of freedom or a
qualifying :class:`~openturns.BlockIndependentCopula`, the CDF and survival
function are evaluated through the equivalent copula with reflected shape
matrix. Non-integral Student degrees of freedom use the general reflection
formulas.

For singular base copulas, the continuity and other type predicates follow
the base copula: reflecting a singular copula keeps it singular.

Examples
--------
Create a flipped bivariate copula and evaluate its density and CDF:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> R = ot.CorrelationMatrix(2)
>>> R[0, 1] = 0.5
>>> base = ot.NormalCopula(R)
>>> copula = otexp.FlippedCopula(base, [0])
>>> copula.getFlippedIndices().getSize()
1
>>> sample = copula.getSample(5)
>>> sample.getDimension()
2
>>> copula.computeCDF([0.2, 0.3]) < 1.0
True
>>> marginal = copula.getMarginal([0, 1])
>>> marginal.getImplementation().getFlippedIndices().getSize()
1
>>> copula.getBaseCopula().getImplementation().getClassName()
'NormalCopula'
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::FlippedCopula::getBaseCopula
"Accessor to the base copula.

Returns
-------
copula : :class:`~openturns.Distribution`
    The wrapped copula."

// ---------------------------------------------------------------------

%feature("docstring") OT::FlippedCopula::setBaseCopula
"Accessor to the base copula.

Parameters
----------
copula : :class:`~openturns.Distribution`
    The new base copula. It must be a copula of the same dimension as the
    flipped copula."

// ---------------------------------------------------------------------

%feature("docstring") OT::FlippedCopula::getFlippedIndices
"Accessor to the flipped indices.

Returns
-------
indices : :class:`~openturns.Indices`
    The sorted distinct indices of the flipped coordinates."

// ---------------------------------------------------------------------

%feature("docstring") OT::FlippedCopula::setFlippedIndices
R"RAW(Accessor to the flipped indices.

Parameters
----------
indices : sequence of int
    The distinct indices in :math:`[0, \inputDim - 1]` of the coordinates to
    flip. They are stored in sorted order.
)RAW"
