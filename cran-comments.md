## Resubmission

This is a resubmission. In this version I have:

* Removed "Pure R Implementation" from the Title and "written entirely in
  R" from the start of the Description. The Title is now "Bayesian
  Inference for 'Stan' and 'BUGS' Models".
* Written every reference in the Description as authors (year)
  <doi:...>, with the years in parentheses. Hoffman and Gelman (2014) and
  Zhang et al. (2022) appeared in the Journal of Machine Learning Research,
  which assigns no DOI, so they link to the journal pages with
  <https:...>.
* Explained the acronyms in the Description: Markov chain Monte Carlo
  (MCMC) and Bayesian inference Using Gibbs Sampling (BUGS).
* Removed every default path from functions that write files:
  - `bayescomp_install_backend()` wrote to `tools::R_user_dir()` by
    default. It now has a `dir` argument without a default and writes only
    below `dir` (and to `tempdir()`); `bayescomp_remove_backend()` also
    takes `dir`. When it removes the libraries of older releases, it
    removes only release directories below `dir` that hold nothing but
    its own libraries.
  - The other functions that write need a destination from the user:
    `bayescomp_write_csv(fit, dir)`, `bayescomp_write_data(data, file)`,
    and the optional `file` of `bayescomp_generate_data()` and
    `bayescomp_generate_inits()` and `csv_file` of
    `bayescomp_stansummary()`. `bugs(codaPkg = TRUE)` writes to
    `working.directory`, or to `tempdir()` when it is not given. Parallel
    chains report progress through files from `tempfile()`.
  - `jags()` and `bugs()` no longer have a default `model.file`; it was
    only read, never written, but it looked like a default path.
  - Examples, vignettes and tests write only to `tempdir()` or
    `tempfile()`. Tests of the backend installer set `R_USER_DATA_DIR` to
    a temporary directory, and plotting tests draw on `pdf(NULL)`.

The resubmission also includes the work done since the first submission,
which had not been published: front ends for models in the BUGS language
(`jags()`, `bugs()`, `jags.model()` and `nimbleMCMC()` with the arguments
of R2jags, R2OpenBUGS, rjags and nimble), further samplers and
diagnostics, faster gradients and corrections. NEWS.md describes the
release.

## Test environments

* GitHub Actions: Ubuntu (R release and R devel), macOS (R release),
  Windows (R release)
* GitHub Actions, Ubuntu R devel with `NOT_CRAN` unset, as CRAN runs the checks
* R-hub: Linux, macOS, Windows
* win-builder: R devel
* local: macOS (R release), `R CMD check --as-cran --run-donttest`

## R CMD check results

0 errors | 0 warnings | 1 note

* New submission.
* Possibly misspelled words in DESCRIPTION: all are correct. Betancourt,
  Gelman, Vehtari and Zhang are author names of the cited references, and
  "et al" belongs to those citations; Jacobian, Langevin, Riemannian,
  microcanonical, variational, zig and zag name mathematical objects and
  sampling and inference methods (the Jacobian adjustment, Langevin
  dynamics, Riemannian manifold Hamiltonian Monte Carlo, microcanonical
  Langevin Monte Carlo, variational inference, the zig-zag sampler); MCMC
  is explained in the Description; OpenBUGS and rjags are parts of the
  package names 'R2OpenBUGS' and 'rjags'; NumFOCUS is the name of the
  organization that holds the 'Stan' trademark; backends and prebuilt are
  standard software terms.

## Notes for the reviewers

* The package is an independent implementation of the Stan modeling
  language in R. It does not call or bundle Stan, JAGS, OpenBUGS or
  NIMBLE. The Description states that it is not affiliated with or
  endorsed by the Stan Development Team.
* Statistical validation tests (long Markov chain runs) and the vignette code
  are skipped on CRAN to keep the check time short; they run on our continuous
  integration with `NOT_CRAN=true`. The vignettes in the tarball were built
  with all code evaluated.
* Examples that run samplers for more than a few seconds are in `\donttest{}`.
* `bayescomp_install_backend()` downloads an optional prebuilt shared
  library (a native backend) from a fixed release of the package's GitHub
  repository over https, but only when the user calls it. We are aware that
  the CRAN policy allows downloading precompiled code only as a last resort
  and with the agreement of the CRAN team, and we ask for that agreement
  here: the libraries are compiled Rust (Cranelift or LLVM code generators)
  that would otherwise require a Rust toolchain and, for LLVM, an LLVM
  installation on the user's machine. The package works fully without them.
  The file is checked against its SHA-256 checksum, recorded in the package
  source (R/native.R), before it is loaded (on R older than 4.5, which has
  no `tools::sha256sum()`, the function refuses to download), written only
  below the directory the user passes as `dir`, and loaded with
  `dyn.load()`. Nothing is downloaded at installation, loading, or in
  examples, tests or vignettes, and the package has no compiled code of its
  own. If this is not acceptable, we will remove the installer.
