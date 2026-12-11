%feature("docstring") OT::MaximumLikelihoodFactory
R"RAW(Maximum likelihood factory.

Parameters
----------
distribution : :class:`~openturns.Distribution`
    The parametric distribution :math:`p_{\vect{\theta}}`.

Notes
-----
This class implements the generic maximum likelihood estimation
which is detailed in :any:`maximum_likelihood`.

Let us denote :math:`(\vect{x}_1, \dots, \vect{x}_n)` the sample, :math:`p_{\vect{\theta}}`
the density of the parametric distribution we want to fit to the sample, with the
parameter vector :math:`\vect{\theta} \in \Theta \in \Rset^p` .


The likelihood of the sample according to :math:`p_{\vect{\theta}}` is:

.. math::

    L(\vect{x}_1, \dots, \vect{x}_n; \vect{\theta}) = \prod_{i=1}^n p_{\vect{\theta}}(\vect{x}_i)
    
The log-likelihood is defined as:

.. math::

    \ell(\vect{x}_1, \dots, \vect{x}_n; \vect{\theta}) = \sum_{i=1}^n \log p_{\vect{\theta}}(\vect{x}_i)

The estimator of  :math:`\vect{\theta}` maximizes the log-likelihood:

.. math::

    \hat{\vect{\theta}} = \argmax_{\vect{\theta} \in \Theta} \log \ell (\vect{x}_1, \dots, \vect{x}_n; \vect{\theta}) 


The following :class:`~openturns.ResourceMap` keys are used:

- ``MaximumLikelihoodFactory-DefaultOptimizationAlgorithm`` (``String``, default: ``TNC``): name of the optimization algorithm used to maximize the log-likelihood. The possible values are ``AbdoRackwitz``, ``Cobyla``, ``SQP`` and ``TNC``, plus the names returned by the method :meth:`OptimizationAlgorithm.GetAlgorithmNames`.
- ``MaximumLikelihoodFactory-MaximumAbsoluteError`` (``Scalar``, default: ``1.0e-10``): absolute error of the optimization
- ``MaximumLikelihoodFactory-MaximumCallsNumber`` (``UnsignedInteger``, default: ``1000``): maximum number of calls of the objective function of the optimization
- ``MaximumLikelihoodFactory-MaximumConstraintError`` (``Scalar``, default: ``1.0e-10``): constraint error of the optimization
- ``MaximumLikelihoodFactory-MaximumObjectiveError`` (``Scalar``, default: ``1.0e-10``): objective error of the optimization
- ``MaximumLikelihoodFactory-MaximumRelativeError`` (``Scalar``, default: ``1.0e-10``): relative error of the optimization

See also
--------
DistributionFactory

Examples
--------

In the following example, we estimate the parameters of a `Normal` distribution 
with maximum likelihood estimation.

>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> distribution = ot.Normal(0.9, 1.7)
>>> sample = distribution.getSample(10)
>>> factory = ot.MaximumLikelihoodFactory(ot.Normal())
>>> inf_distribution = factory.build(sample)

)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::setOptimizationAlgorithm
"Accessor to the optimization solver.

Parameters
----------
solver : :class:`~openturns.OptimizationAlgorithm`
    The solver used for the optimization of the log-likelihood."

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::getOptimizationAlgorithm
"Accessor to the optimization solver.

Returns
-------
solver : :class:`~openturns.OptimizationAlgorithm`
    The solver used for the optimization of the log-likelihood."

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::setOptimizationBounds
"Accessor to the optimization bounds.

Parameters
----------
bounds : :class:`~openturns.Interval`
    The bounds used for the optimization of the log-likelihood."

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::getOptimizationBounds
"Accessor to the optimization bounds.

Returns
-------
bounds : :class:`~openturns.Interval`
    The bounds used for the optimization of the log-likelihood."

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::setOptimizationInequalityConstraint
"Accessor to the optimization inequality constraint.

Parameters
----------
inequalityConstraint : :class:`~openturns.Function`
    The inequality constraint used for the optimization of the log-likelihood."

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::build
R"RAW(Build the distribution.

**Available usages**:

    build()

    build(*sample*)

    build(*param*)

    build(*sample*, *weights*)

With no argument, returns the distribution built with the current parameters of
the factory: this is the registration and persistence path, not an estimator.

With a :class:`~openturns.Sample`, returns the maximum likelihood estimate of
the parameters on the sample.

With a :class:`~openturns.Point`, returns the distribution with the given
parameters, the known parameters being restored first.

With a :class:`~openturns.Sample` and a :class:`~openturns.Point` of weights,
returns the weighted maximum likelihood estimate of the parameters: the
objective is the weighted mean of the log PDF, with normalized weights, so it
has the same scale as the unweighted one.

Parameters
----------
sample : 2-d sequence of float
    Data.
param : sequence of float
    The parameters of the distribution.
weights : 1-d sequence of float
    Weights of the observations of ``sample``, optional. They must be finite,
    nonnegative, and have a strictly positive sum; they are normalized
    internally, so a zero weight removes the observation from the objective.

Returns
-------
dist : :class:`~openturns.Distribution`
    The estimated distribution.

Raises
------
ValueError :
    If the sample dimension does not match the distribution dimension.
TypeError :
    If the weights size does not match the sample size, if a weight is
    negative, infinite or nan, if the total weight is null, or, in the
    unweighted case, if the optimization did not yield a feasible point.
RuntimeError :
    If the weighted optimization did not yield a usable optimum.

See also
--------
MaximumLikelihoodFactory.setOptimizationBounds

Notes
-----
The objective is the weighted mean of the log PDF, with normalized weights, so
it keeps the scale of the unweighted one and a component with a small total
weight is not favoured by a small sum. A zero weight removes its observation
from the objective, the gradient and the usability check, so a family which
rejects a point outside its support cannot fail the fit on a row the caller
excluded.

The value of the objective is clamped to a finite floor for the solver and
cannot tell an admissible parameter from a penalized one, so the optimum is
checked separately: the returned parameter must be a valid parameter of the
family, and the log likelihood of every positive weight observation must be
finite. When it is not, the weighted estimation fails with a
:class:`~openturns.NotDefinedException`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::BuildGaussianEstimator
R"RAW(Compute the asymptotic distribution of the parameters.


Parameters
----------
distribution : :class:`~openturns.Distribution`
    Parametric distribution.
sample : 2-d sequence of float
    Data to infer.

Returns
-------
distribution : :class:`~openturns.Normal`
    Asymptotic normal distribution of :math:`\hat{\vect{\theta}}`.
    
Notes
-----
We assume that the parametric model is regular: then, the asymptotic distribution of :math:`\hat{\vect{\theta}}` is normal.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MaximumLikelihoodFactory::BuildEstimator
"Estimate the parameters  and the asymptotic distribution.


Parameters
----------
factory : :class:`~openturns.DistributionFactory`
    Distribution factory to infer the data
    
    
sample : 2-d sequence of float
    Data to infer
is_regular : bool
    Indicates whether the parametric distribution is regular.

Returns
-------
result : :class:`~openturns.DistributionFactoryResult`
    Result class providing the estimate and the asymptotic distribution.
    
Notes
-----
If the model is regular, the asymptotic distribution of the estimator is normal and we get it from the Delta method.

If the model is not regular, we use the Bootstrap method and the kernel smoothing method to get the asymptotic distribution of the estimator."
