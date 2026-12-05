# Control parameters for Bayesian Block PDQ (BBPDQ)

Hyperparameters and sampler settings for `method = "BBPDQ"` in
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md),
the Gibbs-posterior (generalized Bayes) extension of Gaussian block PDQ.
For block \\(k,l)\\ the generalized posterior is
\$\$\pi(\mu\_{kl},\sigma^2\_{kl}\mid X) \propto
\pi(\mu\_{kl}\mid\sigma^2\_{kl}) \pi(\sigma^2\_{kl})
\exp\\-\lambda\_{kl}\\\ell\_{kl}(\mu\_{kl},\sigma^2\_{kl})\\,\$\$ with
\\\sigma^2\_{kl}\sim \mathrm{Inv\text{-}Gamma}(\alpha,\beta\_{kl})\\,
\\\mu\_{kl}\mid\sigma^2\_{kl}\sim N(\xi\_{kl},\sigma^2\_{kl}/\tau)\\ and
block loss \\\ell\_{kl}=\sum\_{ij}
w^{(kl)}\_{ij}\\c\\\tfrac12\log\sigma^2\_{kl} +
\tfrac12(x\_{ij}-\mu\_{kl})^2/\sigma^2\_{kl}\\\\,
\\w^{(kl)}\_{ij}=p\_{k\cdot}(x\_{i\cdot})^2 p\_{\cdot l}(x\_{\cdot
j})^2/(q\_{k\cdot}q\_{\cdot l})\\.

## Usage

``` r
bayes_control(
  n_iter = 4000,
  burnin = 1000,
  thin = 1,
  nchains = 1,
  lambda = "auto",
  loss = c("likelihood", "distance"),
  alpha = 2,
  beta = NULL,
  tau = 0.05,
  xi = "global",
  sampler = c("cut", "alternating", "mh"),
  inner = 5,
  keep_memberships = TRUE,
  mh = NULL
)
```

## Arguments

- n_iter:

  Total number of MCMC iterations \\T\\.

- burnin:

  Number of initial draws discarded \\B\\.

- thin:

  Keep every `thin`-th draw after burn-in.

- nchains:

  Number of independent chains (needed for R-hat).

- lambda:

  Learning rate. A positive number gives the fixed \\\lambda\\ of the
  paper (1 for simulated, 0.5 for real data). `"auto"` (default)
  calibrates one \\\lambda\_{kl}\\ per block by information matching:
  \\\lambda\_{kl}W\_{kl}=N\_{kl}\\, where
  \\W\_{kl}=\sum\_{ij}w^{(kl)}\_{ij}\\ and \\N\_{kl}=\sum_i
  p\_{k\cdot}(x\_{i\cdot})\sum_j p\_{\cdot l}(x\_{\cdot j})\\ is the
  effective number of entries in the block, so that the posterior of
  \\\mu\_{kl}\\ has the spread of a conjugate posterior based on
  \\N\_{kl}\\ observations instead of collapsing or staying at the
  prior. It is computed once from the starting fit and then held fixed.

- loss:

  `"distance"` (paper, \\c=0\\: the Gaussian probabilistic distance of
  eq. 17, giving
  \\\sigma^2\_{kl}\sim\mathrm{IG}(\alpha,\tilde\beta\_{kl})\\) or
  `"likelihood"` (default, \\c=1\\: the Gaussian negative log-density,
  giving
  \\\mathrm{IG}(\alpha+\lambda\_{kl}W\_{kl}/2,\tilde\beta\_{kl})\\).
  With `"distance"` the loss decreases monotonically in
  \\\sigma^2\_{kl}\\, so the variance posterior never concentrates as
  the data grow.

- alpha:

  Inverse-gamma shape \\\alpha\_{kl}\\ (scalar or K x L).

- beta:

  Inverse-gamma scale \\\beta\_{kl}\\; `NULL` sets
  \\\beta\_{kl}=(\alpha-1)s^2\_{kl}\\ from the starting blocks.

- tau:

  Prior precision \\\tau\_{kl}\\ of the means.

- xi:

  Prior means \\\xi\_{kl}\\: `"global"` (overall mean, paper), `"block"`
  (starting block means) or a number / K x L matrix.

- sampler:

  How memberships and sizes enter the sampler:

  `"cut"`

  :   (default) memberships and sizes are fixed at the BPDQ estimate
      \\(\hat p,\hat q)\\ while drawing \\\theta\\, as in a cut
      (modular) posterior (Plummer, 2015). The conditionals of the paper
      (eq. 35, 38) are then exact, draws are independent, and membership
      uncertainty is obtained by re-solving \\p(\theta)\\ at every draw.

  `"alternating"`

  :   Algorithm 1 of the paper: one membership sweep, then one conjugate
      draw, repeated. Memberships and sizes are treated as constants
      inside each draw, so the chain has no explicit target
      distribution.

  `"mh"`

  :   the conjugate draw is used as a Metropolis-Hastings proposal and
      accepted with the profiled ratio
      \\\pi(\theta)\exp\\-\lambda\ell(p(\theta),q(\theta),\theta)\\\\,
      where \\p(\theta),q(\theta)\\ are re-solved at the proposal. This
      targets a well-defined distribution, but acceptance can be very
      low when \\\lambda W\\ is large; the acceptance rate is reported.

- inner:

  Number of membership sweeps used to re-solve \\(p, q)\\ at a new
  \\\theta\\ (samplers `"cut"` and `"mh"`).

- keep_memberships:

  Store thinned membership draws (for credible intervals of
  memberships). Requires memory `n*K + d*L` per kept draw.

- mh:

  Deprecated; `mh = TRUE` is `sampler = "mh"`.

## Value

An object of class `bbpdq_control`.

## Examples

``` r
bayes_control()
#> BBPDQ control
#>   n_iter            4000
#>   burnin            1000
#>   thin              1
#>   nchains           1
#>   lambda            auto
#>   loss              likelihood
#>   alpha             2
#>   beta              (auto)
#>   tau               0.05
#>   xi                global
#>   sampler           cut
#>   mh                FALSE
#>   inner             5
#>   keep_memberships  TRUE
bayes_control(lambda = 1, loss = "distance", sampler = "alternating") # as in the paper
#> BBPDQ control
#>   n_iter            4000
#>   burnin            1000
#>   thin              1
#>   nchains           1
#>   lambda            1
#>   loss              distance
#>   alpha             2
#>   beta              (auto)
#>   tau               0.05
#>   xi                global
#>   sampler           alternating
#>   mh                FALSE
#>   inner             5
#>   keep_memberships  TRUE
```
