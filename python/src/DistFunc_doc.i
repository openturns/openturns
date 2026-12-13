%feature("docstring") OT::DistFunc::logdBinomial
R"RAW(Logarithm of the probability distribution function of a binomial distribution.

Parameters
----------
n : int, :math:`n>0`
    The number of trials.
p : float, :math:`0\leq p\leq 1`
    The success probability of each trial.
k : int
    The number of success.

Returns
-------
logp : float
    The natural logarithm of the probability to get :math:`k` successes.

Notes
-----
This method implements Loader's algorithm, the *fast* and *accurate* method
described in [loader2000]_, with the further improvements mentioned
in [dimitriadis2016]_.

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.logdBinomial(5, 0.2, 2)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::dBinomial
R"RAW(probability distribution function of a binomial distribution.

Parameters
----------
n : int, :math:`n>0`
    The number of trials.
p : float, :math:`0\leq p\leq 1`
    The success probability of each trial.
k : int
    The number of success.

Returns
-------
probability : float
    The probability to get :math:`k` successes.

Notes
-----
This method implements Loader's algorithm, the *fast* and *accurate* method
described in [loader2000]_, with the further improvements mentioned
in [dimitriadis2016]_.

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.dBinomial(5, 0.2, 2)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rBinomial
R"RAW(Realization of a binomial distribution.

Parameters
----------
n : int, :math:`n>0`
    The number of trials.
p : float, :math:`0\leq p\leq 1`
    The success probability of each trial.
size : int
    The number of realizations to generate.

Returns
-------
realizations : int or :class:`~openturns.Indices`
    The realizations of the distribution.

Notes
-----
This method implements the rejection algorithm described in [hormann1993]_.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rBinomial(5, 0.3)
>>> r = ot.DistFunc.rBinomial(5, 0.3, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rDiscrete
R"RAW(Realization of a bounded integral discrete distribution.

Parameters
----------
probabilities : sequence of float, :math:`(p_1, \dots, p_n)\in[0,1]` with :math:`\sum_{k=1}^n p_k=1`,
    The probabilities of the discrete distribution.
size : int
    The number of realizations to generate.

Returns
-------
realizations : int or :class:`~openturns.Indices`
    The realizations of the distribution.

Notes
-----
This method implements the *alias* method as described in [devroye1986]_,
Chapter 3. It has an optimal space complexity of :math:`\cO(n)` and runtime CPU
complexity of :math:`\cO(1)`.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rDiscrete([0.2, 0.3, 0.5])
>>> r = ot.DistFunc.rDiscrete([0.2, 0.3, 0.5], 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::logdHypergeometric
R"RAW(Logarithm of the probability distribution function of an hypergeometric distribution.

Parameters
----------
n : int, :math:`n\geq 0`
    The size of the sample.
k : int, :math:`0\leq k\leq n`
    The number of candidates in the sample.
m : int, :math:`0\leq m\leq n`
    The number of individuals in a draw.
x : int, :math:`x\geq 0`
    The number of candidates in a draw.

Returns
-------
logp : float
    The natural logarithm of the probability to get :math:`x` candidates in a draw.

Notes
-----
This method is based on an algorithm similar to Loader's algorithm, the *fast*
and *accurate* method described in [loader2000]_, with the further improvements
mentioned in [dimitriadis2016]_.

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.logdHypergeometric(10, 4, 7, 2)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::dHypergeometric
R"RAW(The probability distribution function of an hypergeometric distribution.

Parameters
----------
n : int, :math:`n\geq 0`
    The  size of the sample.
k : int, :math:`0\leq k\leq n`
    The number of candidates in the sample.
m : int, :math:`0\leq m\leq n`
    The number of individuals in a draw.
x : int, :math:`x\geq 0`
    The number of candidates in a draw.

Returns
-------
p : float
    The probability to get :math:`x` candidates in a draw.

Notes
-----
This method is based on an algorithm similar to Loader's algorithm, the *fast*
and *accurate* method described in [loader2000]_, with the further improvements
mentioned in [dimitriadis2016]_.

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.dHypergeometric(10, 4, 7, 2)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pHypergeometric
R"RAW(Cumulative distribution function of an hypergeometric distribution.

Parameters
----------
n : int, :math:`n\geq 0`
    The size of the sample.
k : int, :math:`0\leq k\leq n`
    The number of candidates in the sample.
m : int, :math:`0\leq m\leq n`
    The number of individuals in a draw.
x : int, :math:`x\geq 0`
    The number of candidates in a draw.
tail : bool, optional
    Tail flag.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The probability to get at most :math:`x` candidates in a draw.

Notes
-----
This method is based on a summation of the probability distribution function towards the upper
bound or the lower bound of the range depending on the position of :math:`x` wrt
the mode :math:`\left\lfloor\dfrac{(k+1)(m+1)}{n+2}\right\rfloor` of the
distribution, then take the complement if needed.

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.pHypergeometric(10, 4, 7, 2)
>>> p = ot.DistFunc.pHypergeometric(10, 4, 7, 2, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rHypergeometric
R"RAW(Realization of an hypergeometric distribution.

Parameters
----------
n : int, :math:`n\geq 0`
    The size of the sample.
k : int, :math:`0\leq k\leq n`
    The number of candidates in the sample.
m : int, :math:`0\leq m\leq n`
    The number of individuals in a draw.
size : int
    The number of realizations to generate.

Returns
-------
realizations : int or :class:`~openturns.Indices`
    The realizations of the distribution.

Notes
-----
This method is based on the alias method.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rHypergeometric(10, 4, 7)
>>> r = ot.DistFunc.rHypergeometric(10, 4, 7, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::dNormal
"PDF of a unit-variance centered Normal distribution.

Parameters
----------
x : float or sequence of floats
    Location.

Returns
-------
pdf : float or sequence of floats
    The PDF at :math:`x`.

Examples
--------
>>> import openturns as ot
>>> pdf = ot.DistFunc.dNormal(3.0)
>>> pdf = ot.DistFunc.dNormal([-3, -2, 2, 3])"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::logdNormal
"Log-PDF of a unit-variance centered Normal distribution.

Parameters
----------
x : float
    Location.

Returns
-------
logPdf : float
    The log-PDF at :math:`x`.

Examples
--------
>>> import openturns as ot
>>> pdf = ot.DistFunc.logdNormal(3.0)"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNormal
"Cumulative distribution function of a unit-variance centered Normal distribution.

Parameters
----------
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at point :math:`x`.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pNormal(0.9)"
// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNormal2D
R"RAW(Cumulative distribution function of a 2D standard Normal distribution.

Parameters
----------
x1 : float
    First component of :math:`\vect{x}`.
x2 : float
    Second component of :math:`\vect{x}`.
rho : float
    Correlation between the first and second margin.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at point
    :math:`\vect{x} = (x_1, x_2)`.

Notes
-----
The Normal distribution is bidimensional, centered and with a unit-variance.

The second calling signature computes the rectangular probability
:math:`\Prob{a_1 \leq X_1 \leq b_1, a_2 \leq X_2 \leq b_2}`.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pNormal2D(1.0, 1.0, 0.9)
>>> cdf = ot.DistFunc.pNormal2D(1.0, 1.0, 0.9, True)
>>> prob = ot.DistFunc.pNormal2D(-1.0, -1.0, 1.0, 1.0, 0.9)
)RAW"
// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNormal3D
R"RAW(Cumulative distribution function of a 3D Normal distribution.

Parameters
----------
x1 : float
    First component of :math:`\vect{x}`.
x2 : float
    Second component of :math:`\vect{x}`.
x3 : float
    Third component of :math:`\vect{x}`.
rho12 : float
    Correlation between the first and second margin.
rho13 : float
    Correlation between the first and third margin.
rho23 : float
    Correlation between the second and third margin.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at point
    :math:`\vect{x} = (x_1, x_2, x_3)`.

Notes
-----
The Normal distribution is tridimensional, centered and with a unit-variance.

The second calling signature computes the rectangular probability
:math:`\Prob{a_1 \leq X_1 \leq b_1, a_2 \leq X_2 \leq b_2, a_3 \leq X_3 \leq b_3}`.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pNormal3D(1.0, 0.5, 2.5, 0.5, 0.2, 0.0)
>>> cdf = ot.DistFunc.pNormal3D(1.0, 0.5, 2.5, 0.5, 0.2, 0.0, True)
>>> prob = ot.DistFunc.pNormal3D(-1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 0.5, 0.2, 0.0)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::logpNormal
"Log-CDF of a unit-variance centered Normal distribution.

Parameters
----------
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the log-complementary CDF is computed.

Returns
-------
logCdf : float
    The log-CDF or the log-complementary CDF at :math:`x`.
    

Examples
--------
>>> import openturns as ot
>>> logCdf = ot.DistFunc.logpNormal(0.9)"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qNormal
"Quantile of a unit-variance centered Normal distribution.

Parameters
----------
p : float, in :math:`[0,1]`
   The probability.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----
This method is based on Peter John Acklam's algorithm, described in [acklam2017]_.

Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qNormal(0.95)"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rNormal
"Realization of a unit-variance centered Normal distribution.


Parameters
----------
size : int
    The number of realizations to generate.
    
Returns
-------
realizations : float or sequence of float
    The realizations of the distribution.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rNormal()"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::kFactorPooled
R"RAW(Exact margin factor for bilateral covering interval of pooled Normal samples.

Parameters
----------
n : int
    The size of the sample.

m : int
    The size of the pool.

p : float :math:`0<p<1`
    The probability level of the covering interval.

alpha : float :math:`0<\alpha<1`
    The confidence level of the covering interval.

Returns
-------
k : float
    The margin factor

Notes
-----
This method allows one to compute the *exact* margin factor :math:`k` of a
pool of :math:`m` Normal samples of size :math:`n` with unknown
means :math:`\mu_i` and unknown common variance :math:`\sigma^2`.
This implements the standard NF ISO 16269-6. 
Let :math:`m_i=\dfrac{1}{n}\sum_{j=1}^nX_{ij}` be the empirical mean
of the ith sample :math:`(X_{i1},\dots,X_{in})` and
:math:`\sigma^2_{mn}=\dfrac{}{}\sum_{i=1}^m\sum_{j=1}^n(X_{ij}-m_i)^2`
the empirical *pooled* variance. The covering factor :math:`k` is such
that the intervals :math:`[m_i-k\sigma_{mn},m_i+k\sigma_{mn}]` satisfy:

.. math::
    \Prob{\Prob{X_i\in[m_i-k\sigma_{mn},m_i+k\sigma_{mn}]}\geq p}=\alpha

for :math:`i\in\{1,\dots,m\}`. It reduces to find :math:`k` such that:

.. math::
    \int_{\Rset}F(x,k;\nu_{m,n},p)\phi_{0,1/\sqrt{n}}(x)\,\di x = \alpha

where :math:`phi_{0,1/\sqrt{n}}` is the density function of the normal
distribution with a mean equals to 0 and a variance equals to
:math:`1/n`, :math:`\nu_{m,n}=m(n-1)` and :math:`F(x,k;\nu_{m,n},p)`
the function defined by:

.. math::
    F(x,k;\nu_{m,n},p)=\bar{F}_{\chi^2_{\nu_{m,n}}}(\nu_{m,n} R^2(x;p)/k^2)

where :math:`\bar{F}_{\chi^2_{\nu_{m,n}}}` is the complementary distribution
function of a chi-square distribution with :math:`\nu_{m,n}` degrees
of freedom and :math:`R(x;p)` the solution of:

.. math::
    \Phi(x + R) - \Phi(x - R) = p

The following :class:`~openturns.ResourceMap` keys are used:

- ``KFactor-Precision`` (``Scalar``, default: ``1e-08``): precision of the zero-finding algorithm used to compute the tolerance factor,
- ``KFactor-DefaultIntegrationNodesNumber`` (``UnsignedInteger``, default: ``256``): number of nodes of the Gauss-Kronrod integration rule used to compute the tolerance factor,
- ``KFactor-RMax`` (``Scalar``, default: ``8.5``): upper bound of the bracketing interval explored by the zero-finding algorithm to compute the tolerance factor,
- ``KFactor-MaximumIteration`` (``UnsignedInteger``, default: ``32``): maximum number of iterations of the zero-finding algorithm.

Examples
--------
>>> import openturns as ot
>>> k = ot.DistFunc.kFactorPooled(5, 3, 0.95, 0.9)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::kFactor
R"RAW(Exact margin factor for bilateral covering interval of a Normal sample.

Parameters
----------
n : int
    The size of the sample.

p : float :math:`0<p<1`
    The probability level of the covering interval.

alpha : float :math:`0<\alpha<1`
    The confidence level of the covering interval.

Returns
-------
k : float
    The margin factor.

Notes
-----
This method allows one to compute the *exact* margin factor :math:`k` of a
Normal sample of size :math:`n` with unknown
means :math:`\mu_i` and unknown common variance :math:`\sigma^2`. It
is equivalent to the pooled version with :math:`m=1`.
This implements the standard NF ISO 16269-6. 

The following :class:`~openturns.ResourceMap` keys are used:

- ``KFactor-Precision`` (``Scalar``, default: ``1e-08``): precision of the zero-finding algorithm used to compute the tolerance factor,
- ``KFactor-DefaultIntegrationNodesNumber`` (``UnsignedInteger``, default: ``256``): number of nodes of the Gauss-Kronrod integration rule used to compute the tolerance factor,
- ``KFactor-RMax`` (``Scalar``, default: ``8.5``): upper bound of the bracketing interval explored by the zero-finding algorithm to compute the tolerance factor,
- ``KFactor-MaximumIteration`` (``UnsignedInteger``, default: ``32``): maximum number of iterations of the zero-finding algorithm.

Examples
--------
>>> import openturns as ot
>>> k = ot.DistFunc.kFactor(5, 0.95, 0.9)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pPearsonCorrelation
R"RAW(Cumulative distribution function  of the Pearson statistic distribution.

Parameters
----------
n : int
    The size of the samples.

rho : float, :math:`-1<rho<1`
    The Pearson correlation coefficient.

tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or its complementary of the Pearson statistic distribution.

Notes
-----
This method enables to test whether an observed value of the Pearson correlation :math:`\rho`
is significantly different from zero. It implements the distribution of the statistic under the
null hypothesis where the Pearson correlation is assumed to be not significantly different from 0.

The CDF value is the probability that the statistic is lower than or equal
to the value calculated from :math:`\rho`. The complementary CDF value is the p-value.

We use the Student asymptotic approximation of the statistic distribution.

Examples
--------
>>> import openturns as ot
>>> pval = ot.DistFunc.pPearsonCorrelation(100, 0.3, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::logdPoisson
R"RAW(Logarithm of the probability distribution function of a Poisson distribution.

Parameters
----------
lambda : float, :math:`\lambda \geq 0`
    The intensity of the Poisson distribution.
k : int
    The number of success.

Returns
-------
logp : float
    The natural logarithm of the probability to get :math:`k` successes.

Notes
-----
This method implements Loader's algorithm, the *fast* and *accurate* method
described in [loader2000]_, with the further improvements mentioned
in [dimitriadis2016]_.

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.logdPoisson(5.0, 2)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::dPoisson
R"RAW(probability distribution function of a Poisson distribution.

Parameters
----------
lambda : float, :math:`\lambda \geq 0`
    The intensity of the Poisson distribution.
k : int
    The number of success.

Returns
-------
p : float
    The probability to get :math:`k` successes.

Notes
-----
This method implements Loader's algorithm, the *fast* and *accurate* method
described in [loader2000]_, with the further improvements mentioned
in [dimitriadis2016]_.

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.dPoisson(5.0, 2)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rPoisson
R"RAW(Realization of a Poisson distribution.

Parameters
----------
lambda : float, :math:`\lambda \geq 0`
    The intensity of the Poisson distribution.
size : int
    The number of realizations to generate.

Returns
-------
realizations : int or :class:`~openturns.Indices`
    The realizations of the distribution.

Notes
-----
For the small values of :math:`\lambda`, we use the method of inversion by
sequential search described in [devroye1986]_ and with the important errata in
[devroye1986b]_. For the large values of :math:`\lambda`, we use the ratio of
uniform method described in [stadlober1990]_.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rPoisson(5.0)
>>> r = ot.DistFunc.rPoisson(5.0, 10)
)RAW"


// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qPoisson
R"RAW(Quantile of a Poisson distribution.

Parameters
----------
lambda : float, :math:`\lambda\geq 0`
    The intensity of the Poisson distribution.
p : float, in :math:`[0,1]`
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qPoisson(2.0, 0.95)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::dNonCentralChiSquare
R"RAW(Probability density function of a NonCentralChiSquare distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
lambda : float, :math:`\lambda \geq 0`
    The :math:`\lambda` parameter.
x : float
    The location.
precision : float, optional
    The precision of the algorithm.
    
    Default value is fixed in the  :class:`~openturns.ResourceMap`,
    key (scalar) *DistFunc-Precision*.
maximum_iteration : int, optional
    The max number of iterations of the algorithm.
    
    Default value is fixed in the  :class:`~openturns.ResourceMap`,
    key (integer) *DistFunc-MaximumIteration*.

Returns
-------
d : float
    The PDF at :math:`x`.

Notes
-----
The probability density function is defined as:

.. math::

    f_X(x) = \sum_{j=0}^{\infty} e^{-\lambda}
                                 \frac{\lambda^j}{j!}p_{\chi^2(\nu + 2j)}(x),
             \quad x \in [0; +\infty[

where :math:`p_{\chi^2(q)}` is the probability density function of a
:math:`\chi^2(q)` random variate.

We use the algorithms described in [benton2003]_
and Johnson and al algorithm described in [johnson1995]_.


Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.dNonCentralChiSquare(2.5, 0.5, 1.0)
>>> r = ot.DistFunc.dNonCentralChiSquare(2.5, 0.5, 10, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rNonCentralChiSquare
R"RAW(Realization of a NonCentralChiSquare distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
lambda : float, :math:`\lambda \geq 0`
    The :math:`\lambda` parameter.
size : int
    The number of realizations (optional).
    
    Default value is 1.

Returns
-------
realizations : float or sequence of float
    The realizations of the distribution.

Notes
-----
The probability density function is defined as:

.. math::

    f_X(x) = \sum_{j=0}^{\infty} e^{-\lambda}
                                 \frac{\lambda^j}{j!}p_{\chi^2(\nu + 2j)}(x),
             \quad x \in [0; +\infty[

where :math:`p_{\chi^2(q)}` is the probability density function of a
:math:`\chi^2(q)` random variate.


Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rNonCentralChiSquare(2.5, 0.5)
>>> r = ot.DistFunc.rNonCentralChiSquare(2.5, 0.5, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNonCentralChiSquare
R"RAW(Cumulative distribution function  of a NonCentralChiSquare.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
lambda : float, :math:`\lambda \geq 0`
    The :math:`\lambda` parameter.
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.
precision : float, optional
    The precision of the evaluation.
maxInter : int, optional
    The maximum number of iterations of the algorithm.

Returns
-------
p : float
    The CDF or the complementary CDF at :math:`x`.

Notes
-----
The probability density function is defined as:

.. math::

    f_X(x) = \sum_{j=0}^{\infty} e^{-\lambda}
                                 \frac{\lambda^j}{j!}p_{\chi^2(\nu + 2j)}(x),
             \quad x \in [0; +\infty[

where :math:`p_{\chi^2(q)}` is the probability density function of a
:math:`\chi^2(q)` random variate.

We use Benton and Krishnamoorthy's algorithm described in [benton2003]_.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pNonCentralChiSquare(2.5, 2.7, 3.0, True, 0.001, 100)
>>> cdf = ot.DistFunc.pNonCentralChiSquare(2.5, 2.7, 3.0, False, 0.001, 100)
)RAW"


// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::dNonCentralStudent
R"RAW(Probability density function of a NonCentralStudent distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
delta : float, :math:`\delta > 0`
    The :math:`\nu` parameter.
x : float

Returns
-------
p : float
    The PDF at point :math:`x`.

Notes
-----
The position parameter  :math:`\gamma` is equal to zero.

The probability density function is defined as:

.. math::

    f_X(x) = \frac{exp \left(-\delta^2 / 2 \right)}
                  {\sqrt{\nu\pi} \Gamma \left(\frac{\nu}{2} \right)}
             \left(\frac{\nu}{\nu + x^2}\right) ^ {\frac{\nu + 1}{2}}
             \sum_{j=0}^{\infty}
             \frac{\Gamma \left(\frac{\nu + j + 1}{2}\right)}{\Gamma(j + 1)}
             \left(\delta(x - \gamma)
             \sqrt{\frac{2}{\nu + x^2}}\right) ^ j,
             \quad x \in \Rset

With :math:`\Gamma` denotes Euler's Gamma function
:meth:`~openturns.SpecFunc.Gamma`.


Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.dNonCentralStudent(2.5, 0.5, 4.0)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rNonCentralStudent
R"RAW(Realization of a scalar NonCentralStudent distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
delta : float, :math:`\delta > 0`
    The :math:`\delta` parameter.
size : int, optional
    The number of realizations.
    Default value is 1.

Returns
-------
realizations : float or a sequence of float
    The realizations of the distribution.

Notes
-----
The position parameter  :math:`\gamma` is equal to zero.

The probability density function is defined as:

.. math::

    f_X(x) = \frac{exp \left(-\delta^2 / 2 \right)}
                  {\sqrt{\nu\pi} \Gamma \left(\frac{\nu}{2} \right)}
             \left(\frac{\nu}{\nu + x^2}\right) ^ {\frac{\nu + 1}{2}}
             \sum_{j=0}^{\infty}
             \frac{\Gamma \left(\frac{\nu + j + 1}{2}\right)}{\Gamma(j + 1)}
             \left(\delta(x - \gamma)
             \sqrt{\frac{2}{\nu + x^2}}\right) ^ j,
             \quad x \in \Rset

With :math:`\Gamma` denotes Euler's Gamma function
:meth:`~openturns.SpecFunc.Gamma`.


Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rNonCentralStudent(2.5, 0.5)
>>> r = ot.DistFunc.rNonCentralStudent(2.5, 0.5, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNonCentralStudent
R"RAW(Cumulative distribution function  of a NonCentralStudent distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
delta : float, :math:`\delta > 0`
    The :math:`\nu` parameter.
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at x.

Notes
-----
The position parameter  :math:`\gamma` is equal to zero.

The probability density function is defined as:

.. math::

    f_X(x) = \frac{exp \left(-\delta^2 / 2 \right)}
                  {\sqrt{\nu\pi} \Gamma \left(\frac{\nu}{2} \right)}
             \left(\frac{\nu}{\nu + x^2}\right) ^ {\frac{\nu + 1}{2}}
             \sum_{j=0}^{\infty}
             \frac{\Gamma \left(\frac{\nu + j + 1}{2}\right)}{\Gamma(j + 1)}
             \left(\delta(x - \gamma)
             \sqrt{\frac{2}{\nu + x^2}}\right) ^ j,
             \quad x \in \Rset

With :math:`\Gamma` denotes Euler's Gamma function
:meth:`~openturns.SpecFunc.Gamma`.

We use Viktor Witkovsky's algorithm described in [witkovsky2003]_.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pNonCentralStudent(2.5, 3.5, 9.5)
>>> cdf = ot.DistFunc.pNonCentralStudent(2.5, 3.5, 9.5, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qStudent
R"RAW(Quantile of a scalar Student distribution.


Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
p : float, in :math:`[0,1]`
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----
The probability density function is defined as:

.. math::
    p(x) = \dfrac{1}{\sqrt{\nu}B(1/2, \nu/2)} \left(1+ \dfrac{x^2}{\nu}\right)^{-\dfrac{\nu+1}{2}} \quad x \in \Rset

with :math:`\nu > 0`.

Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qStudent(2.0, 0.95)
)RAW"



// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pStudent
R"RAW(Cumulative distribution function  of a scalar Student distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
x : float or sequence of float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float or sequence of float
    The CDF or the complementary CDF at x or at each :math:`x[i]`.

Notes
-----
The probability density function is defined as:

.. math::
    p(x) = \dfrac{1}{\sqrt{\nu}B(1/2, \nu/2)} \left(1+ \dfrac{x^2}{\nu}\right)^{-\dfrac{\nu+1}{2}} \quad x \in \Rset

with :math:`\nu > 0`.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pStudent(2.5, 0.9)
>>> cdf = ot.DistFunc.pStudent(2.5, 0.9, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pStudent2D
R"RAW(Cumulative distribution function of a 2-d Student distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
x1, x2 : float
    Location.
rho : float
    Correlation coefficient.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the probability :math:`P(X_1 > x_1, X_2 > x_2)` is computed.

Returns
-------
p : float
    The CDF or the upper tail probability at x1, x2

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pStudent2D(2.5, 0.1, 0.1, 0.5)
>>> cdf = ot.DistFunc.pStudent2D(2.5, 0.1, 0.1, 0.5, True)
)RAW"

%feature("docstring") OT::DistFunc::pStudent2D
R"RAW(Rectangular probability of a 2-d Student distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
a1, a2 : float
    Lower bounds.
b1, b2 : float
    Upper bounds.
rho : float
    Correlation coefficient.

Returns
-------
p : float
    The probability :math:`P(a_1 < X_1 < b_1, a_2 < X_2 < b_2)`

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.pStudent2D(2.5, -0.5, -0.5, 0.5, 0.5, 0.5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pStudent3D
R"RAW(Cumulative distribution function of a 3-d Student distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
x1, x2, x3 : float
    Location.
rho12, rho13, rho23 : float
    Correlation coefficients.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the probability :math:`P(X_1 > x_1, X_2 > x_2, X_3 > x_3)` is computed.

Returns
-------
p : float
    The CDF or the upper tail probability at x1, x2, x3

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pStudent3D(2.5, 0.1, 0.1, 0.1, 0.5, 0.5, 0.5)
>>> cdf = ot.DistFunc.pStudent3D(2.5, 0.1, 0.1, 0.1, 0.5, 0.5, 0.5, True)
)RAW"

%feature("docstring") OT::DistFunc::pStudent3D
R"RAW(Rectangular probability of a 3-d Student distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
a1, a2, a3 : float
    Lower bounds.
b1, b2, b3 : float
    Upper bounds.
rho12, rho13, rho23 : float
    Correlation coefficients.

Returns
-------
p : float
    The probability :math:`P(a_1 < X_1 < b_1, a_2 < X_2 < b_2, a_3 < X_3 < b_3)`

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.pStudent3D(2.5, -0.5, -0.5, -0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rStudent
R"RAW(Realization of a scalar Student distribution.

Parameters
----------
nu : float, :math:`\nu > 0`
    The :math:`\nu` parameter.
size : int, optional
    The number of realizations.
    Default value is 1.

Returns
-------
realization : float or a sequence of float
    The realizations of the  distribution.

Notes
-----
The probability density function is defined as:

.. math::
    p(x) = \dfrac{1}{\sqrt{\nu}B(1/2, \nu/2)} \left(1+ \dfrac{x^2}{\nu}\right)^{-\dfrac{\nu+1}{2}} \quad x \in \Rset

with :math:`\nu > 0`.


Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rStudent(2.5)
>>> r = ot.DistFunc.rStudent(2.5, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::eZ1
"Expectation of the min of *n* independent standard normal random variables.

Parameters
----------
n : int

Returns
-------
mu : float
    The mean value of the min of *n* independent standard normal random variables."

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rUniformSegment
R"RAW(Realization of a uniform distribution over a segment.

Parameters
----------
a : sequence of float, in :math:`\Rset^n`
    The first vertex of the segment.
b : sequence of float, in :math:`\Rset^n`
    The second vertex of the segment.
size : int
    The number of realizations to generate.

Notes
-----
This method samples the barycentric coordinates, allowing to work in any dimension.

Returns
-------
realizations : float or sequence of float
    The realizations of the  distribution.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> a = [1, 5]
>>> b = [2, 3]
>>> r = ot.DistFunc.rUniformSegment(a, b)
>>> r = ot.DistFunc.rUniformSegment(a, b, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rUniformTriangle
R"RAW(Realization of a uniform distribution over a triangle.

Parameters
----------
a : sequence of float, in :math:`\Rset^n`
    The first vertex of the triangle.
b : sequence of float, in :math:`\Rset^n`
    The second vertex of the triangle.
c : sequence of float, in :math:`\Rset^n`
    The third vertex of the triangle.
size : int
    The number of realizations to generate.

Notes
-----
This method samples the barycentric coordinates, allowing to work in any dimension.

Returns
-------
realizations : float or sequence of float
    The realizations of the distribution.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> a = [1, 5]
>>> b = [2, 3]
>>> c = [-1, 2]
>>> r = ot.DistFunc.rUniformTriangle(a, b, c)
>>> r = ot.DistFunc.rUniformTriangle(a, b, c, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rUniformTetrahedron
R"RAW(Realization of a uniform distribution over a tetrahedron.

Parameters
----------
a : sequence of float, in :math:`\Rset^n`
    The first vertex of the triangle.
b : sequence of float, in :math:`\Rset^n`
    The second vertex of the triangle.
c : sequence of float, in :math:`\Rset^n`
    The third vertex of the triangle.
d : sequence of float, in :math:`\Rset^n`
    The fourth vertex of the triangle.
size : int
    The number of realizations to generate.

Notes
-----
This method samples the barycentric coordinates, allowing to work in any dimension.

Returns
-------
realizations : float or sequence of float
    The realizations of the  distribution.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> a = [1, 5, 0]
>>> b = [2, 3, -1]
>>> c = [-1, 2, 2]
>>> d = [1, 2, 1]
>>> r = ot.DistFunc.rUniformTetrahedron(a, b, c, d)
>>> r = ot.DistFunc.rUniformTetrahedron(a, b, c, d, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rUniformSimplex
R"RAW(Realization of a uniform distribution over a simplex.

Parameters
----------
vertices : 2-d sequence of float, a list of points in :math:`\Rset^n`
    The vertices of the simplex.
size : int
    The number of realizations to generate.

Notes
-----
This method samples the barycentric coordinates, allowing to work in any dimension.

Returns
-------
realizations : float or sequence of float
    The realizations of the  distribution.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> vertices = [[0, 1, 0, 2, 0, 0],
...             [1, 0, 2, 3, 1, 0],
...             [3, 4, 0, 0, 1, 2],
...             [2, 0, 2, 0, 1, 1],
...             [1, 3, 1, 4, 1, 5]]
>>> r = ot.DistFunc.rUniformSimplex(vertices)
>>> r = ot.DistFunc.rUniformSimplex(vertices, 10)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pBeta
R"RAW(Cumulative distribution function  of a Beta distribution on :math:`[0,1]`.

Parameters
----------
alpha : float, :math:`\alpha > 0`
    Parameter :math:`\alpha`.
beta : float, :math:`\beta > 0`
    Parameter :math:`\beta`.
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at :math:`x`.

Notes
-----
The probability density function is defined as:

.. math::
    p(x) = \dfrac{1}{B(\alpha, \beta)}x^{(\alpha-1)}(1-x)^{(\beta-1)} \quad x \in [0,1]
    
with :math:`\alpha, \beta > 0` and where :math:`\rm B` denotes
Euler's beta function :meth:`~openturns.SpecFunc.Beta`.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pBeta(2.5, 3.5, 0.9)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::logdBeta
R"RAW(Logarithm of the probability density function of a Beta distribution on :math:`[0,1]`.

Parameters
----------
alpha : float, :math:`\alpha > 0`
    Parameter :math:`\alpha`.
beta : float, :math:`\beta > 0`
    Parameter :math:`\beta`.
x : float
    Location.

Returns
-------
logp : float
    The logarithm of the PDF at :math:`x`.

Notes
-----
The logarithm of the probability density function is defined as:

.. math::
    \log p(x) = -\log B(\alpha, \beta)
    + (\alpha - 1)\log(x) + (\beta - 1)\log(1 - x)
    \quad x \in (0,1)

with :math:`\alpha, \beta > 0` and where :math:`\rm B` denotes
Euler's beta function :meth:`~openturns.SpecFunc.Beta`.

Outside the open interval :math:`(0,1)`, the returned value is
:math:`-\infty`. This function avoids the underflow that may occur when
evaluating the PDF directly.

Examples
--------
>>> import openturns as ot
>>> logpdf = ot.DistFunc.logdBeta(2.5, 3.5, 0.9)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::dBeta
R"RAW(Probability density function of a Beta distribution on :math:`[0,1]`.

Parameters
----------
alpha : float, :math:`\alpha > 0`
    Parameter :math:`\alpha`.
beta : float, :math:`\beta > 0`
    Parameter :math:`\beta`.
x : float
    Location.

Returns
-------
p : float
    The PDF at :math:`x`.

Notes
-----
The probability density function is defined as:

.. math::
    p(x) = \dfrac{1}{B(\alpha, \beta)}x^{(\alpha-1)}(1-x)^{(\beta-1)} \quad x \in (0,1)

with :math:`\alpha, \beta > 0` and where :math:`\rm B` denotes
Euler's beta function :meth:`~openturns.SpecFunc.Beta`.

Outside the open interval :math:`(0,1)`, the returned value is zero.
This function is implemented as the exponential of
:meth:`~openturns.DistFunc.logdBeta`.

Examples
--------
>>> import openturns as ot
>>> pdf = ot.DistFunc.dBeta(2.5, 3.5, 0.9)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qBeta
R"RAW(Quantile of a Beta distribution on :math:`[0,1]`.

Parameters
----------
alpha : float, :math:`\alpha > 0`
    Parameter :math:`\alpha`.
beta : float, :math:`\beta > 0`
    Parameter :math:`\beta`.
p : float, in :math:`[0,1]`
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----
The probability density function is defined as:

.. math::
    p(x) = \dfrac{1}{B(\alpha, \beta)}x^{(\alpha-1)}(1-x)^{(\beta-1)} \quad x \in [0,1]
    
with :math:`\alpha, \beta > 0` and where :math:`\rm B` denotes
Euler's beta function :meth:`~openturns.SpecFunc.Beta`.

Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qBeta(2.5, 3.5, 0.95)
>>> q = ot.DistFunc.qBeta(2.5, 3.5, 0.95, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rBeta
R"RAW(Realization of a Beta distribution on :math:`[0,1]`.

Parameters
----------
alpha : float, :math:`\alpha > 0`
    Parameter :math:`\alpha`.
beta : float, :math:`\beta > 0`
    Parameter :math:`\beta`.
size : int
    The number of realizations to generate.

Returns
-------
realizations : float or sequence of float
    The realizations of the  distribution.

Notes
-----
The probability density function is defined as:

.. math::
    p(x) = \dfrac{1}{B(\alpha, \beta)}x^{(\alpha-1)}(1-x)^{(\beta-1)} \quad x \in [0,1]
    
with :math:`\alpha, \beta > 0` and where :math:`\rm B` denotes
Euler's beta function :meth:`~openturns.SpecFunc.Beta`.

This method is based on Cheng's algorithm (1978) and Johnk, Atkinson and Whittaker's algorithm (1979)
described in [devroye1986]_ with the important errata [devroye1986b]_.

Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rBeta(2.5, 3.5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pGamma
R"RAW(Cumulative distribution function  of a Gamma distribution on :math:`[0,+\infty[`.

Parameters
----------
k : float
    Shape parameter :math:`k > 0` with :math:`k = (\mu - \gamma)^2 / \sigma^2`.
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at x.

Notes
-----
The probability density function is defined as:

.. math::

    f_X(x) = \frac{1}{\Gamma(k)}
             \left(x )\right)^{k - 1}
             \exp\left(- x)\right),
             \quad x \in [0; +\infty[

with :math:`k, \lambda > 0`.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pGamma(2.5, 0.9)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qGamma
R"RAW(Quantile of a Gamma distribution on :math:`[0,+\infty[`.

Parameters
----------
k : float
    Shape parameter :math:`k > 0` with :math:`k = (\mu - \gamma)^2 / \sigma^2`.
x : float
p : float, in :math:`[0,1]`
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----
The probability density function is defined as:


.. math::

    f_X(x) = \frac{1}{\Gamma(k)}
             \left(x )\right)^{k - 1}
             \exp\left(- x)\right),
             \quad x \in [0; +\infty[

with :math:`k, \lambda > 0`.

Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qGamma(2.5, 0.95)
>>> q = ot.DistFunc.qGamma(2.5, 0.95, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::rGamma
R"RAW(Realization of a Gamma distribution on :math:`[0,+\infty[`.

Parameters
----------
k : float
    Shape parameter :math:`k > 0` with :math:`k = (\mu - \gamma)^2 / \sigma^2`.
size : int
    The number of realizations to generate.

Returns
-------
realizations : float or sequence of float
    The realizations of the  distribution.

Notes
-----
The probability density function is defined as:


.. math::

    f_X(x) = \frac{1}{\Gamma(k)}
             \left(x )\right)^{k - 1}
             \exp\left(- x)\right),
             \quad x \in [0; +\infty[

This method is based on the algorithm (1979) described in [marsaglia2000]_ with a small
optimization on the :math:`\beta` parameter that appears in the squeezing
function :math:`(1 + beta * x^4)*exp(-x^2/2)`. We also add the special treatment of
the case :math:`k < 1`.


Examples
--------
>>> import openturns as ot
>>> ot.RandomGenerator.SetSeed(0)
>>> r = ot.DistFunc.rGamma(2.5)
)RAW"


// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qChiSquare
R"RAW(Quantile of a ChiSquare distribution on :math:`[0,+\infty[`.

Parameters
----------
nu : float, :math:`\nu > 0`
    The number of degrees of freedom.
p : float, in :math:`[0,1]`
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----
The probability density function is defined as:

.. math::

    f_X(x) = \frac{1}{2^{\nu/2}\Gamma(\nu/2)}
             x^{\nu/2 - 1}
             \exp\left(-\frac{x}{2}\right),
             \quad x \in [0; +\infty[

with :math:`\nu > 0`.

Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qChiSquare(2.5, 0.95)
>>> q = ot.DistFunc.qChiSquare(2.5, 0.95, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qChi
R"RAW(Quantile of a Chi distribution on :math:`[0,+\infty[`.

Parameters
----------
nu : float, :math:`\nu > 0`
    The number of degrees of freedom.
p : float, in :math:`[0,1]`
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----
The probability density function is defined as:

.. math::

    f_X(x) = \frac{2^{1-\frac{\nu}{2}}}{\Gamma(\nu/2)}
             x^{\nu-1}
             \exp\left(-\frac{x^2}{2}\right),
             \quad x \in [0; +\infty[

with :math:`\nu > 0`.

Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qChi(2.5, 0.95)
>>> q = ot.DistFunc.qChi(2.5, 0.95, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pKolmogorov
R"RAW(Cumulative distribution function  of a Kolmogorov distribution.

Parameters
----------
n : int
    The number of the iid observations.
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at x.

Notes
-----
The Kolmogorov distribution is the distribution of :math:`D_n = \sup_y \|F(y) - F_n(y) \|`
where :math:`F_n` is the empirical cumulative distribution built from :math:`n` independent and identically
distributed observations and :math:`F` the cumulative distribution  to be tested.

We use the algorithm and the selection  strategy is described in [simard2011]_.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pKolmogorov(100, 0.1)
)RAW"


// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pAndersonDarling
R"RAW(Cumulative distribution function of an Anderson-Darling distribution.

Parameters
----------
n : int
    The number of the iid observations.
x : float
    Location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or the complementary CDF at x.

Notes
-----
The Anderson-Darling distribution is the distribution of the Anderson-Darling
statistics for a fully specified continuous distribution.

We use the algorithm described in [marsaglia2004]_.

See Also
--------
openturns.FittingTest.AndersonDarling

Examples
--------
>>> import openturns as ot
>>> p = ot.DistFunc.pAndersonDarling(29, 0.89, True)
)RAW"


// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pSpearmanCorrelation
R"RAW(Cumulative distribution function  of a the Spearman correlation distribution.

Parameters
----------
n : int
    The number of distinct ranks.
rho : float
    Location.
tail : bool, optional
    Tail flag. 
    Default value is False.
    If True, the complementary CDF is computed.
ties : bool
    Indicates whether ties in the samples are taken into account.

    Default value is False.

Returns
-------
p : float
    The CDF or its complementary of the Spearman statistic distribution.

Notes
-----
This method enables to test whether an observed value of the Spearman correlation :math:`\rho`
is significantly different from zero. It implements the distribution of the statistic under the
null hypothesis where the Spearmann correlation is assumed to be not significantly different from 0.

The CDF value is the probability that the statistic is lower than or equal
to the value calculated from :math:`\rho`. The complementary CDF value is the p-value.

When there is no tie, we use the tabulated exact distribution of the statistic for small sample
size thanks to the values given in [luke]_ and the Edgeworth
expansion for the other sample sizes.

When there are ties, we use the Student asymptotic approximation.

Examples
--------
>>> import openturns as ot
>>> cdf = ot.DistFunc.pSpearmanCorrelation(100, 0.1)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qDickeyFullerTrend
R"RAW(Quantile of the Dickey-Fuller statistic.

Parameters
----------
p : float
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----

Refer to :any:`dickey_fuller`.

Let :math:`(X_1, \hdots, X_n)` denote the data and :math:`W(r)` the Wiener process. Let us define
:math:`W^{a}(r) = W(r) - \int_{0}^{1} W(r)\di{r}` and
:math:`W^{b}(r) = W^{a}(r) - 12 \left(r - \frac{1}{2} \right) \int_{0}^{1} \left(s - \frac{1}{2} \right) W(s)\di{s}`.

The Dickey-Fuller statistic is the asymptotic distribution of the Student statistic used to test the model with drift and trend in a time series: 

.. math::

    \boldsymbol{X_t = a + bt + \rho X_{t-1} + \varepsilon_{t}}

We test:

.. math::

    \left\{
    \begin{array}{lr}
      \cH_0: & \rho = 1 \\
      \cH_1: & \rho < 1
    \end{array}
    \right.

thanks to the Student statistic defined by:

.. math::

    t_{\rho=1} = \frac{\rho_n-1}{\hat{\sigma}_{\rho_n}}

where :math:`\sigma_{\rho_n}` is the least square estimate of the standard deviation of :math:`\Hat{\rho}_n`. Under
the  null hypothesis :math:`\cH_0`, :math:`t_{\rho=1}` converges towards the Dickey-Fuller distribution:

.. math::

    t_{\rho = 1} \stackrel{\mathcal{L}}{\longrightarrow} \frac{\int_{0}^{1}W^{b}(r) \di{W(r)}}{\int_{1}^{0} W^{b}(r)^2 \di{r}}


Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qDickeyFullerTrend(0.01)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qDickeyFullerConstant
R"RAW(Quantile of the Dickey-Fuller statistic.

Parameters
----------
p : float
    The probability.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----

Refer to :any:`dickey_fuller`.

Let :math:`(X_1, \hdots, X_n)` denote the data and :math:`W(r)` the Wiener process. Let us define
:math:`W^{a}(r) = W(r) - \int_{0}^{1} W(r)\di{r}` and
:math:`W^{b}(r) = W^{a}(r) - 12 \left(r - \frac{1}{2} \right) \int_{0}^{1} \left(s - \frac{1}{2} \right) W(s)\di{s}`.

The Dickey-Fuller statistic is the asymptotic distribution of the Student statistic used to test the model with drift but no trend in a time series: 

.. math::

    \boldsymbol{X_t = a + \rho X_{t-1} + \varepsilon_{t}}

We test:

.. math::

    \left\{
    \begin{array}{lr}
      \cH_0: & \rho = 1 \\
      \cH_1: & \rho < 1
    \end{array}
    \right.

thanks to the Student statistic defined by:

.. math::

    t_{\rho=1} = \frac{\rho_n-1}{\hat{\sigma}_{\rho_n}}

where :math:`\sigma_{\rho_n}` is the least square estimate of the standard deviation of :math:`\Hat{\rho}_n`. Under
the  null hypothesis :math:`\cH_0`, :math:`t_{\rho=1}` converges towards the Dickey-Fuller distribution:

.. math::

    t_{\rho = 1} \stackrel{\mathcal{L}}{\longrightarrow} \frac{\int_{0}^{1}W^{a}(r) \di{W(r)}}{\int_{1}^{0} W^{a}(r)^2 \di{r}}


Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qDickeyFullerConstant(0.01)
)RAW"


// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::qDickeyFullerNoConstant
R"RAW(Quantile of the Dickey-Fuller statistic.

Parameters
----------
p : float
    The probability.
x : float
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the quantile associated to :math:`(1-p)` is computed.

Returns
-------
q : float
    The quantile of order :math:`p` or :math:`(1-p)`.

Notes
-----

Refer to :any:`dickey_fuller`.


Let :math:`(X_1, \hdots, X_n)` denote the data and :math:`W(r)` the Wiener process. Let us define
:math:`W^{a}(r) = W(r) - \int_{0}^{1} W(r)\di{r}` and
:math:`W^{b}(r) = W^{a}(r) - 12 \left(r - \frac{1}{2} \right) \int_{0}^{1} \left(s - \frac{1}{2} \right) W(s)\di{s}`.

The Dickey-Fuller statistic is the asymptotic distribution of the Student statistic used to test the model with no drift nor trend in a time series: 

.. math::

    \boldsymbol{X_t = \rho X_{t-1} + \varepsilon_{t}}

We test:

.. math::

    \left\{
    \begin{array}{lr}
      \cH_0: & \rho = 1 \\
      \cH_1: & \rho < 1
    \end{array}
    \right.

thanks to the Student statistic defined by:

.. math::

    t_{\rho=1} = \frac{\rho_n-1}{\hat{\sigma}_{\rho_n}}

where :math:`\sigma_{\rho_n}` is the least square estimate of the standard deviation of :math:`\Hat{\rho}_n`. Under
the  null hypothesis :math:`\cH_0`, :math:`t_{\rho=1}` converges towards the Dickey-Fuller distribution:

.. math::

    t_{\rho = 1} \stackrel{\mathcal{L}}{\longrightarrow} \frac{\int_{0}^{1}W(r) \di{W(r)}}{\int_{1}^{0} W(r)^2 \di{r}}


Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.qDickeyFullerNoConstant(0.01)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pDickeyFullerTrend
R"RAW(Cumulative distribution function of the Dickey-Fuller statistic.

Parameters
----------
x : float
    The location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or its complementary at :math:`x`.

Notes
-----

Refer to :any:`dickey_fuller`.


Let :math:`(X_1, \hdots, X_n)` denote the data and :math:`W(r)` the Wiener process. Let us define
:math:`W^{a}(r) = W(r) - \int_{0}^{1} W(r)\di{r}` and
:math:`W^{b}(r) = W^{a}(r) - 12 \left(r - \frac{1}{2} \right) \int_{0}^{1} \left(s - \frac{1}{2} \right) W(s)\di{s}`.

The Dickey-Fuller statistic is the asymptotic distribution of the Student statistic used to test the model with drift and trend in a time series: 

.. math::

    \boldsymbol{X_t = a + bt + \rho X_{t-1} + \varepsilon_{t}}

We test:

.. math::

    \left\{
    \begin{array}{lr}
      \cH_0: & \rho = 1 \\
      \cH_1: & \rho < 1
    \end{array}
    \right.

thanks to the Student statistic defined by:

.. math::

    t_{\rho=1} = \frac{\rho_n-1}{\hat{\sigma}_{\rho_n}}

where :math:`\sigma_{\rho_n}` is the least square estimate of the standard deviation of :math:`\Hat{\rho}_n`. Under
the  null hypothesis :math:`\cH_0`, :math:`t_{\rho=1}` converges towards the Dickey-Fuller distribution:

.. math::

    t_{\rho = 1} \stackrel{\mathcal{L}}{\longrightarrow} \frac{\int_{0}^{1}W^{b}(r) \di{W(r)}}{\int_{1}^{0} W^{b}(r)^2 \di{r}}


Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.pDickeyFullerTrend(5.4)
>>> q = ot.DistFunc.pDickeyFullerTrend(5.4, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pDickeyFullerConstant
R"RAW(Cumulative distribution function of the Dickey-Fuller statistic.

Parameters
----------
x : float
    The location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or its complementary at :math:`x`.

Notes
-----

Refer to :any:`dickey_fuller`.


Let :math:`(X_1, \hdots, X_n)` denote the data and :math:`W(r)` the Wiener process. Let us define
:math:`W^{a}(r) = W(r) - \int_{0}^{1} W(r)\di{r}` and
:math:`W^{b}(r) = W^{a}(r) - 12 \left(r - \frac{1}{2} \right) \int_{0}^{1} \left(s - \frac{1}{2} \right) W(s)\di{s}`.

The Dickey-Fuller statistic is the asymptotic distribution of the Student statistic used to test the model with drift but no trend in a time series: 

.. math::

    \boldsymbol{X_t = a + \rho X_{t-1} + \varepsilon_{t}}

We test:

.. math::

    \left\{
    \begin{array}{lr}
      \cH_0: & \rho = 1 \\
      \cH_1: & \rho < 1
    \end{array}
    \right.

thanks to the Student statistic defined by:

.. math::

    t_{\rho=1} = \frac{\rho_n-1}{\hat{\sigma}_{\rho_n}}

where :math:`\sigma_{\rho_n}` is the least square estimate of the standard deviation of :math:`\Hat{\rho}_n`. Under
the  null hypothesis :math:`\cH_0`, :math:`t_{\rho=1}` converges towards the Dickey-Fuller distribution:

.. math::

    t_{\rho = 1} \stackrel{\mathcal{L}}{\longrightarrow} \frac{\int_{0}^{1}W^{a}(r) \di{W(r)}}{\int_{1}^{0} W^{a}(r)^2 \di{r}}


Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.pDickeyFullerConstant(5.4)
>>> q = ot.DistFunc.pDickeyFullerConstant(5.4, True)
)RAW"


// ---------------------------------------------------------------------
%feature("docstring") OT::DistFunc::pDickeyFullerNoConstant
R"RAW(Cumulative distribution function of the Dickey-Fuller statistic.

Parameters
----------
x : float
    The location.
tail : bool, optional
    Tail flag.
    Default value is False.
    If True, the complementary CDF is computed.

Returns
-------
p : float
    The CDF or its complementary at :math:`x`.

Notes
-----

Refer to :any:`dickey_fuller`.


Let :math:`(X_1, \hdots, X_n)` denote the data and :math:`W(r)` the Wiener process. Let us define
:math:`W^{a}(r) = W(r) - \int_{0}^{1} W(r)\di{r}` and
:math:`W^{b}(r) = W^{a}(r) - 12 \left(r - \frac{1}{2} \right) \int_{0}^{1} \left(s - \frac{1}{2} \right) W(s)\di{s}`.

The Dickey-Fuller statistic is the asymptotic distribution of the Student statistic used to test the model with no drift nor trend in a time series: 

.. math::

    \boldsymbol{X_t = \rho X_{t-1} + \varepsilon_{t}}

We test:

.. math::

    \left\{
    \begin{array}{lr}
      \cH_0: & \rho = 1 \\
      \cH_1: & \rho < 1
    \end{array}
    \right.

thanks to the Student statistic defined by:

.. math::

    t_{\rho=1} = \frac{\rho_n-1}{\hat{\sigma}_{\rho_n}}

where :math:`\sigma_{\rho_n}` is the least square estimate of the standard deviation of :math:`\Hat{\rho}_n`. Under
the null hypothesis :math:`\cH_0`, :math:`t_{\rho=1}` converges towards the Dickey-Fuller distribution:

.. math::

    t_{\rho = 1} \stackrel{\mathcal{L}}{\longrightarrow} \frac{\int_{0}^{1}W(r) \di{W(r)}}{\int_{1}^{0} W(r)^2 \di{r}}


Examples
--------
>>> import openturns as ot
>>> q = ot.DistFunc.pDickeyFullerNoConstant(5.4)
>>> q = ot.DistFunc.pDickeyFullerNoConstant(5.4, True)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNormalOrthantND
R"RAW(Orthant probability of a N-dimensional Normal distribution using the Ridgway SMC algorithm.

Parameters
----------
a : sequence of float
    Lower bound.
b : sequence of float
    Upper bound.
mu : sequence of float
    Mean vector.
L : :class:`~openturns.TriangularMatrix`
    Cholesky factor of the covariance matrix.
M : int, optional
    Number of particles used in the SMC integration.
    Default value is given by the 'Ridgway-DefaultParticleNumber' key
    in :class:`~openturns.ResourceMap`.
alpha : float, optional
    ESS threshold for resampling.
    Default value is given by the 'Ridgway-DefaultAlpha' key
    in :class:`~openturns.ResourceMap`.

Returns
-------
p : float
    The probability :math:`P(a_1 \leq X_1 \leq b_1, \dots, a_d \leq X_d \leq b_d)`.

Notes
-----
This method uses the Ridgway algorithm, a Sequential Monte Carlo (SMC) method
to compute the rectangular probability of a multivariate Normal distribution
[ridgway2016]_. The distribution is centered with unit variance. The SMC
approach is particularly effective for high-dimensional problems, especially
when the probability is very small.

Examples
--------
>>> import openturns as ot
>>> L = ot.TriangularMatrix(1)
>>> L[0, 0] = 1.0
>>> p = ot.DistFunc.pNormalOrthantND([-1.0], [1.0], L)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pStudentOrthantND
R"RAW(Orthant probability of a N-dimensional Student distribution using the Ridgway SMC algorithm.

Parameters
----------
a : sequence of float
    Lower bound.
b : sequence of float
    Upper bound.
mu : sequence of float
    Mean vector.
L : :class:`~openturns.TriangularMatrix`
    Cholesky factor of the covariance matrix.
nu : float
    Degrees of freedom, :math:`\nu > 0`.
M : int, optional
    Number of particles used in the SMC integration.
    Default value is given by the 'Ridgway-DefaultParticleNumber' key
    in :class:`~openturns.ResourceMap`.
alpha : float, optional
    ESS threshold for resampling.
    Default value is given by the 'Ridgway-DefaultAlpha' key
    in :class:`~openturns.ResourceMap`.
N : int, optional
    Number of Sobol' points for the outer Student integration.
    Default value is given by the 'Ridgway-DefaultStudentSampleSize' key
    in :class:`~openturns.ResourceMap`.

Returns
-------
p : float
    The probability :math:`P(a_1 \leq X_1 \leq b_1, \dots, a_d \leq X_d \leq b_d)`.

Notes
-----
This method uses the Ridgway algorithm, a Sequential Monte Carlo (SMC) method
to compute the rectangular probability of a multivariate Student distribution
[ridgway2016]_. The distribution is centered with unit variance.

The Student-t probability is computed via the representation
:math:`T = Z / \sqrt{W / \nu}` where :math:`Z \sim \mathcal{N}(0, \Sigma)`
and :math:`W \sim \chi^2_\nu`, using a Sobol' quasi-Monte Carlo integration
over the chi-squared scale factor.

The outer Student samples are processed in sequential blocks, each block
being fully parallelized. The uniform draws of each block are generated
sequentially in advance, so no random number generation remains inside
parallel regions. A block contains as many samples as fit in the pool
described below.

The following :class:`~openturns.ResourceMap` key is used:

- ``Ridgway-UniformPoolSize`` (``UnsignedInteger``, default: ``1048576``): maximum number of uniform draws generated sequentially in advance per block; one sample needs up to :math:`M \inputDim (\inputDim + 1) / 2 + \inputDim - 1` draws, and larger samples are rejected. The value must be strictly positive.

Examples
--------
>>> import openturns as ot
>>> L = ot.TriangularMatrix(1)
>>> L[0, 0] = 1.0
>>> p = ot.DistFunc.pStudentOrthantND([-1.0], [1.0], L, 5.0)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNormalND
R"RAW(Rectangular probability of a N-dimensional Normal distribution.

Parameters
----------
a : sequence of float
    Lower bound.
b : sequence of float
    Upper bound.
mu : sequence of float
    Mean vector.
L : :class:`~openturns.TriangularMatrix`
    Cholesky factor of the covariance matrix.
n : int, optional
    Number of Sobol' points used in the QMC integration.
    Default value is given by the 'Genz-DefaultSampleSize' key
    in :class:`~openturns.ResourceMap`.

Returns
-------
p : float
    The probability :math:`P(a_1 \leq X_1 \leq b_1, \dots, a_d \leq X_d \leq b_d)`.

Notes
-----
This method uses the Genz algorithm, a quasi-Monte Carlo integration based on
Sobol' sequences to compute the rectangular probability of a
multivariate Normal distribution. In dimension 1, the exact probability
is returned. The distribution is centered with unit variance.

Examples
--------
>>> import openturns as ot
>>> L = ot.TriangularMatrix(1)
>>> L[0, 0] = 1.0
>>> p = ot.DistFunc.pNormalND([-1.0], [1.0], L)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNormalNDQuadrature
R"RAW(Rectangular probability of a N-dimensional Normal distribution by tensor quadrature.

Parameters
----------
a : sequence of float
    Lower bound, in the standardized coordinates of the standard
    representative :math:`\mathcal{N}(0, R)`.
b : sequence of float
    Upper bound, in the same coordinates.
correlation : :class:`~openturns.CorrelationMatrix`
    Correlation matrix :math:`R` of the standard representative.

Returns
-------
p : float
    The probability :math:`P(a_1 \leq X_1 \leq b_1, \dots, a_d \leq X_d \leq b_d)`
    for :math:`X \sim \mathcal{N}(0, R)`.

Notes
-----
This method integrates the density of :math:`\mathcal{N}(0, R)` with a
tensor Gauss-Kronrod quadrature, a deterministic rule whose accuracy is
measured rather than bounded. It is exact to rounding when the coordinates are
independent, with a relative error of ``1e-13``. On an equicorrelated box whose
smallest eigenvalue is just above the conditioning threshold, the relative
error is below ``1e-9`` at a width of six marginal standard deviations, reaches
``2e-7`` at seven, ``9e-6`` in dimension 5 and ``3e-6`` in dimension 6 at
eight, and ``3e-5`` in dimension 6 at ``8.8``; at the width threshold of nine
the rule returns a value above one in dimensions 5 and 6, which this function
rejects. The error has no fixed sign. The rule is defined from dimension 4 to
dimension 6.

The box is restricted to the six standard deviations where the density is not
negligible; the restriction is accepted when the mass it discards is at most
``1e-5`` of the computed probability. The function throws when the correlation
matrix is singular or too ill-conditioned for the rule, when the box is wider
than ``Normal-QuadratureMaximumWidth``, or when the restriction or the
acceptance checks invalidate the answer:
:class:`~openturns.Normal` applies the same checks and falls back to the
Genz or Ridgway estimator instead of throwing.

Examples
--------
>>> import openturns as ot
>>> R = ot.CorrelationMatrix(4)
>>> R[1, 0] = 0.5
>>> p = ot.DistFunc.pNormalNDQuadrature([-1.0] * 4, [1.0] * 4, R)
>>> 0.0 < p < 1.0
True
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pNormalNDConditioned
R"RAW(Rectangular probability of a N-dimensional Normal distribution by conditioned quadrature.

Parameters
----------
a : sequence of float
    Lower bound, in the standardized coordinates of the standard
    representative :math:`\mathcal{N}(0, R)`.
b : sequence of float
    Upper bound, in the same coordinates.
correlation : :class:`~openturns.CorrelationMatrix`
    Correlation matrix :math:`R` of the standard representative.

Returns
-------
p : float
    The probability :math:`P(a_1 \leq X_1 \leq b_1, \dots, a_d \leq X_d \leq b_d)`
    for :math:`X \sim \mathcal{N}(0, R)`.

Notes
-----
This method computes the rectangular probability of a multivariate Normal
distribution in the near-singular regime, where the smallest eigenvalue of
:math:`R` is too small for the tensor quadrature of
:meth:`~openturns.DistFunc.pNormalNDQuadrature`. It peels the coordinate
:math:`k` which carries the largest component of the eigenvector of the smallest
eigenvalue of :math:`R`, and uses the identity

.. math::

    P(\vect{a} \leq \vect{X} \leq \vect{b})
    = \int_{a_k}^{b_k} \varphi(t)
      P(\vect{a}' \leq \vect{X}' \leq \vect{b}' \mid X_k = t)\mathrm{d}t,

where :math:`\varphi` is the probability density function of the standard normal
distribution and :math:`\vect{X}' \mid X_k = t` is Normal with mean
:math:`\vect{c} t` and covariance :math:`\Sigma = R' - \vect{c}\vect{c}^\top`,
:math:`\vect{c}` being the column :math:`k` of :math:`R` without its
:math:`k`-th entry and :math:`R'` the matrix :math:`R` without its
:math:`k`-th row and column. The same peel is applied to the conditional
problem, standardized again at each level, until it is three dimensional, where
the box probability is exact, the leaves of dimension one and two using
:meth:`~openturns.DistFunc.pNormal` and :meth:`~openturns.DistFunc.pNormal2D`.

The integrand saturates in a layer of width :math:`\sigma_j / |c_j|` around the
abscissae :math:`t = a_j / c_j` and :math:`t = b_j / c_j` where the conditional
mean of a remaining coordinate reaches a bound. The outer integral is split at
those abscissae, at :math:`t \pm \sigma_j / |c_j|`, and geometrically clustered
at each endpoint a layer reaches, down to the smallest layer width; each panel
is integrated by an adaptive Gauss-Kronrod rule.

The accuracy is measured rather than bounded, against references which share no
code with the recursion: a one-factor integral evaluated with mpmath at 40
significant digits for an equicorrelated matrix, and an independent quadrature
conditioned on the near-singular pair for issue #3475. For an equicorrelated
matrix the relative error is at most ``5e-16`` on ``[-1, 1]^4`` for
:math:`1 - \rho` from ``1e-1`` down to ``1e-4`` and ``2e-15`` at ``1e-6``; at
most ``4e-15`` on ``[-0.2, 0.2]^4`` at ``1e-4``, ``1.4e-14`` at ``1e-6``,
``7e-14`` at ``1e-8`` and ``3.5e-16`` at ``1e-10``; at most ``2e-15`` on
``[-1, 1]^5`` down to ``1e-4``; and at most ``3e-15`` on ``[-0.8, 0.8]^6`` for
:math:`1 - \rho` from ``1e-2`` down to ``1e-4``. On twelve random
asymmetric boxes of dimension 4 and six of dimension 5 the relative error is at
most ``8e-14`` above a probability of ``1e-5`` and ``6e-12`` at ``2e-7``, where
it corresponds to an absolute error of ``1e-18``: the absolute error stays at
the rounding level of the panel sums, so the relative error grows as the inverse
of the probability below that scale. The correlation matrix of issue #3475,
whose first two coordinates are correlated at :math:`1 - 10^{-6}`, is
reproduced to the last digit of the quoted reference, which the independent
route confirms to ``6e-15``.

The cost grows with the number of peeled levels, as each level integrates over a
conditional problem: a call takes about ``12 ms`` in dimension 4, ``0.5 s`` in
dimension 5 and from ``2`` to ``12`` minutes in dimension 6 on the equicorrelated
boxes above.

The method is defined from dimension 4 to dimension 6. It throws when the
dimension is outside that range, when a bound is not finite, when a lower bound
exceeds an upper bound, when the correlation matrix is not positive definite, or
when the returned value is outside :math:`[0, 1]`. A coordinate with equal bounds
makes the event empty and returns zero.

The outer integral is truncated at :math:`\pm 8` standard deviations of the
peeled coordinate, which discards at most :math:`2\Phi(-8) = 1.24 \times
10^{-15}` of probability: an event which lies entirely beyond eight standard
deviations in that coordinate, such as :math:`[9, 10]^4` on the matrix above,
returns zero, with an absolute error bounded by that discarded mass.

Examples
--------
>>> import openturns as ot
>>> R = ot.CorrelationMatrix(4)
>>> for i in range(4):
...     for j in range(i):
...         R[i, j] = 0.999
>>> p = ot.DistFunc.pNormalNDConditioned([-1.0] * 4, [1.0] * 4, R)
>>> 0.0 < p < 1.0
True
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::DistFunc::pStudentND
R"RAW(Rectangular probability of a N-dimensional Student distribution.

Parameters
----------
a : sequence of float
    Lower bound.
b : sequence of float
    Upper bound.
mu : sequence of float
    Mean vector.
L : :class:`~openturns.TriangularMatrix`
    Cholesky factor of the covariance matrix.
nu : float
    Degrees of freedom, :math:`\nu > 0`.
n : int, optional
    Number of Sobol' points used in the QMC integration.
    Default value is given by the 'Genz-DefaultSampleSize' key
    in :class:`~openturns.ResourceMap`.

Returns
-------
p : float
    The probability :math:`P(a_1 \leq X_1 \leq b_1, \dots, a_d \leq X_d \leq b_d)`.

Notes
-----
This method uses the Genz algorithm, a quasi-Monte Carlo integration based on
Sobol' sequences to compute the rectangular probability of a
multivariate Student distribution. The distribution is centered with
unit variance.

Examples
--------
>>> import openturns as ot
>>> L = ot.TriangularMatrix(1)
>>> L[0, 0] = 1.0
>>> p = ot.DistFunc.pStudentND([-1.0], [1.0], L, 5.0)
)RAW"
