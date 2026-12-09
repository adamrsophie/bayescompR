# bayescompR (development version)

* Parallel work no longer fails in R sessions that cannot fork, such as
  Positron's, which replaces forking with an error. Parallel chains run there
  in a socket cluster of new R processes, as on Windows, with the same draws;
  the particle moves of `bayescomp_smc()` and the sites of `bayescomp_ep()`
  run sequentially; and `loo()` on a fit uses one core. A message says so the
  first time.

# bayescompR 0.1.0

First release.

## The Stan language

* An independent implementation of the Stan modeling language, version
  2.40: lexer, parser, type checker and compiler for every program block,
  user defined functions, constrained types, tuples and complex numbers,
  with the Stan math and distribution library, the ODE, DAE and algebraic
  solvers, 1D integrators, `map_rect` and `reduce_sum`, and reverse mode
  automatic differentiation. No C++ toolchain, CmdStan or rstan is needed.
  `bayescomp_compatibility()` gives the feature matrix and
  `bayescomp_capabilities()` the algorithm behind each solver and
  integrator, the controls it honors and how it is differentiated.
* The stanc tools have R equivalents: `bayescomp_check()`,
  `bayescomp_format()`, `bayescomp_pedantic()`, `bayescomp_uninitialized()`,
  `bayescomp_info()`, `bayescomp_generate_data()`,
  `bayescomp_generate_inits()` and `bayescomp_expose_functions()`.
* Loops with independent iterations are rewritten into vectorized
  statements. This covers lagged indices, scalar locals, dot products,
  scalar `target` increments, `profile` blocks, shared vector arguments
  such as cutpoints, truncated statements with loop invariant bounds, reads
  with two loop dependent positions such as `B[t[n], id[n]]`, and elements
  of a loop invariant matrix times a group vector,
  `(L * z[id[n]])[t[n]]`. Loops with effects stay unvectorized.
* Proportional log densities are evaluated without recording a tape and
  drop the terms Stan drops. Fused densities compute only the partials of
  differentiable arguments; GLM linear predictors are single nodes, and
  `normal_id_glm` with fixed data uses a QR factorization prepared once.
  `multi_normal()` differentiates in the covariance directly, Cholesky
  adjoints use triangular solves, and Wishart Cholesky densities, Gaussian
  process covariances, Dirichlet densities, 1D integrals and the stiff ODE
  sensitivities have dedicated gradients.
* `bayescomp_log_prob()`, `bayescomp_grad_log_prob()`,
  `bayescomp_hessian()` and `bayescomp_hessian_vector()` evaluate the log
  density, its gradient, its Hessian and Hessian vector products;
  `bayescomp_check_gradients()` compares the gradient with finite
  differences.

## CmdStan's methods and files

* `bayescomp_sample()` runs NUTS and static HMC with CmdStan's windowed
  step size and diagonal or dense metric adaptation, and
  `bayescomp_generate_quantities()` runs standalone generated quantities.
  `bayescomp_optimize()` (L-BFGS, BFGS, Newton), `bayescomp_laplace()`,
  `bayescomp_variational()` (mean field and full rank ADVI) and
  `bayescomp_pathfinder()` follow CmdStan's defaults.
* CmdStan's CSV, metric, diagnostic, profile, data and configuration files
  are read and written (`bayescomp_read_csv()`, `bayescomp_write_csv()`,
  `bayescomp_read_data()`, `bayescomp_write_data()`), and
  `bayescomp_stansummary()` and `bayescomp_diagnose()` match `stansummary`
  and `diagnose`.
* Chains run in parallel with `cores`, with the same results as sequential
  runs for the same seed. Interrupted runs keep their draws, and
  `bayescomp_sample(resume = )` continues a fit exactly, so the draws equal
  those of one longer run.

## Further samplers and approximations

* `bayescomp_sample()` also offers WALNUTS (NUTS with adaptive leapfrog
  micro steps, for targets with varying curvature such as funnels), MALA,
  the Barker proposal, adaptive random walk Metropolis, slice and
  generalized elliptical slice sampling. `adapt_metric = "fisher"` adapts a
  diagonal metric from the variances of the draws and of the gradients,
  `antithetic = TRUE` runs chains in pairs with negated momenta, and
  `radial_moves` adds moves that scale the distance to the warmup mean for
  heavy tailed targets.
* `bayescomp_riemannian()`: simplified manifold MALA and Riemannian
  manifold HMC with the SoftAbs metric. `bayescomp_mclmc()`:
  microcanonical Langevin Monte Carlo.
* `bayescomp_pdmp()`: Zig-Zag and bouncy particle samplers with event
  times simulated exactly by thinning against a piecewise constant bound.
* `bayescomp_sgmcmc()`: stochastic gradient Langevin dynamics and
  stochastic gradient HMC on minibatches, with the full data `lp__` at
  chosen draws.
* `bayescomp_ensemble()`: differential evolution MCMC, the affine invariant
  stretch move, side moves and ensemble slice sampling.
* `bayescomp_parallel_tempering()`: non reversible and reversible parallel
  tempering with schedule adaptation, an optional variational reference
  and a stepping stone evidence estimate.
* `bayescomp_gibbs()`: blocked Gibbs sampling with per block kernels and
  detection of Gaussian, Gamma and Beta full conditionals.
  `bayescomp_rjmcmc()`: reversible jump MCMC across a list of models.
* `bayescomp_smc()`: adaptive tempered SMC with Metropolis, MALA or HMC
  moves, four resampling schemes and an optional waste free variant.
  `bayescomp_nested()`: nested sampling with hit-and-run slice moves.
* `bayescomp_ssm()`, `bayescomp_particle_filter()` and `bayescomp_pmcmc()`:
  state space models with the bootstrap particle filter, particle marginal
  Metropolis-Hastings and particle Gibbs with ancestor sampling.
* `bayescomp_flow_vi()` (normalizing flow VI), `bayescomp_ep()`
  (expectation propagation over data partitions), `bayescomp_inla()`
  (INLA for a chosen latent block), `bayescomp_npe()` (neural posterior
  estimation for simulators) and `bayescomp_diffusion()` (reverse diffusion
  Monte Carlo, experimental).
* `bayescomp_laplace()` reports the Pareto k of its importance ratios and
  can combine several modes into a mixture of Gaussians (`num_modes`).
  `bayescomp_check_approximation()` starts short NUTS chains from an
  approximation and flags variables whose mean or sd moves away from it.

## BUGS models

* Models written in the BUGS language run without JAGS, OpenBUGS,
  WinBUGS, MultiBUGS or NIMBLE installed. `jags()` takes the arguments of
  `R2jags::jags()` and returns its result, `bugs()` does the same for
  `R2OpenBUGS::bugs()`, `jags.model()`, `update()`, `coda.samples()` and
  `jags.samples()` follow rjags, and `nimbleCode()`, `nimbleModel()`,
  `configureMCMC()`, `buildMCMC()`, `compileNimble()`, `runMCMC()` and
  `nimbleMCMC()` follow nimble. Models can be files, text or R functions;
  data and initial values can be R lists, R dump files, or OpenBUGS list
  and rectangular files.
* The models are sampled in R with conjugate updates (gamma, beta,
  Dirichlet, Wishart, and normal for linear models), metropolized Gibbs for
  finite discrete nodes, slice sampling with adaptive widths, elliptical
  slice sampling for multivariate normal nodes, joint updates of
  regression coefficients, and forward filtering backward sampling for
  hidden Markov chains of categorical nodes. `vignette("bugs")` lists what
  is supported and compares the results with OpenBUGS on its Examples.

## Diagnostics and model checking

* Rank normalized and folded split R-hat, bulk, tail and quantile ESS,
  Monte Carlo standard errors of means, standard deviations and quantiles,
  divergences, tree depth and E-BFMI, with checks that apply to the method
  only; trace, density, rank, local ESS and quantile ESS plots; divergence
  locations and rejected proposals by reason.
* `bayescomp_rhat_nested()` (nested R-hat for many short chains),
  `bayescomp_rhat_local()` (local R-hat), `bayescomp_rstar()` (R* with a
  random forest from ranger), `bayescomp_ess_multi()` (multivariate ESS
  with its stopping rule) and `bayescomp_ksd()` (kernel Stein discrepancy).
* `bayescomp_log_lik()` and `bayescomp_posterior_predict()` give pointwise
  log likelihoods and posterior predictive draws from the model block,
  also for truncated statements, user defined densities and grouped
  observations. `bayescomp_reloo()` refits the model for observations with
  large Pareto k, and `bayescomp_sbc()` runs simulation based calibration.

## Interfaces and backends

* Fits work with posterior, bayesplot, loo and rstantools, and the Stan
  programs written by brms, rstanarm and multinma run unchanged.
* A typed, versioned intermediate representation (`bayescomp_ir()`) and a
  backend registry let native backends compute the log density and its
  gradient. `bayescomp_install_backend(dir = )` downloads prebuilt
  Cranelift and LLVM backend libraries, checked against their SHA-256
  checksums, into a directory the user names; nothing is downloaded or
  written unless it is called.
