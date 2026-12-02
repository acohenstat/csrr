# csrr 0.1.0

First public release.

- Final repository metadata set to `https://github.com/acohenstat/csrr`.
- Maintainer email set to Achraf Cohen's University of West Florida address.
- Package authorship metadata lists Achraf Cohen first as creator/maintainer and L. H. Kuo as co-author; the foundational arXiv paper retains Kuo & Cohen authorship.
- Promoted the clean `0.0.7.4` development build to `0.1.0`.
- Added package citation metadata for the foundational CSRR arXiv paper.
- Added release-oriented author and copyright metadata.
- Added cross-platform GitHub Actions `R CMD check` workflow.
- Added release and CRAN preparation checklists.
- Retained the validated estimator, spectral decomposition, suppression
  diagnostics, regularization path, cross-validation, benchmark, formula,
  tidy-output, plotting, and simulation APIs without methodological changes.

# csrr 0.0.7.4

- Qualified `setNames()` as `stats::setNames()` to remove an R CMD check
  undefined-global NOTE.
- Fixed an accidental Rd cross-reference generated from the text `[0, 1]`.
- Added documentation for `effective_df()`.
- Documented the `...` argument for the default path, cross-validation, and
  benchmark methods.
- Normalized archive timestamps to a fixed past date to prevent false
  future-timestamp warnings after extraction.
- No CSRR estimator or diagnostic formulas changed.

# csrr 0.0.7.3

- Moved the Tecator and simulation-validation documents out of R's formal
  vignette build system and into `inst/articles/`.
- Removed `VignetteBuilder` for this validation build.
- Removed `inst/doc`; package installation no longer depends on creation of
  `doc/index.html`.
- No estimator, diagnostic, tuning, simulation, or statistical-method code
  changed.

# csrr 0.0.7.2

- Added `inst/doc/index.html` so R's install-time vignette index step has a
  valid documentation directory on macOS/Positron builds.
- No statistical-method or estimator code changed in this hotfix.

# csrr 0.0.7.1

- Fixed formula-interface failures caused by passing `subset = NULL` through
  `model.frame()` nonstandard evaluation.
- Fixed a unit test that compared an unnamed path intercept with the named
  `"(Intercept)"` coefficient even though their numeric values were identical.

# csrr 0.0.7

- Added `simulate_csrr_design()` for synthetic designs with a prespecified
  nonzero spectrum.
- Added `weak_spectral_set()` for explicit weak-subspace definitions.
- Added `allocate_csrr_signal()` with a documented eta convention based on
  the fraction of squared spectral coefficient norm assigned to the weak
  subspace.
- Added `csrr_truth_diagnostics()` for exact population `S_W`, `N_W`, and
  `pi_star_W` under known spectral truth.
- Added `simulate_csrr_data()` and `evaluate_csrr_simulation()` for
  known-truth CSRR validation.
- Added `run_csrr_simulation()`, which requires an explicit user-supplied
  `theta_fun(eta, d, W)` so the mathematical definition of eta is never
  hidden inside the software.
- Added a simulation-validation vignette and unit tests for exact spectra,
  signal allocation, population targets, diagnostic bounds, and the core
  retained-suppressed identities.

# csrr 0.0.6

- Added `tidy_csrr()` methods for fitted CSRR models, suppression diagnostics,
  suppression paths, cross-validation results, and benchmark objects.
- Added `tidy_csrr_spectral()` for publication-ready spectral decomposition
  tables.
- Added `glance_csrr()` for one-row fit, CV, and benchmark summaries.
- Added `plot.csrr()` with eigenspectrum, retained/suppressed decomposition,
  and coefficient views.
- Added `plot.csrr_suppression()` for `omega_W`, `pi_hat_W`, and `psi_W`.
- Added concise `summary()` methods for suppression diagnostics,
  cross-validation objects, and benchmark objects.
- Added `as.data.frame()` methods for suppression diagnostic objects.
- Kept all new presentation features dependency-light using base R graphics
  and data frames.

# csrr 0.0.5

- Added formula/data interfaces for `csrr()`, `csrr_path()`, `cv_csrr()`,
  and `benchmark_csrr()`.
- Retained backward-compatible matrix/data-frame interfaces.
- Formula methods use standard `model.frame()` and `model.matrix()` behavior,
  including factors and interactions.
- Formula intercepts determine whether CSRR includes an unpenalized intercept.
- Fitted objects store terms, factor levels, and contrasts so `predict()`
  reconstructs the original design on new data.
- Added formula-aware prediction for individual fits and CSRR paths.
- Added tests for formula/matrix equivalence, factors, interactions, intercept
  handling, CV, benchmarking, and prediction with unseen levels.

# csrr 0.0.4

- Added `benchmark_csrr()` for shared-fold comparison of CSRR with ridge,
  PCR, PLS, and minimum-norm OLS.
- Ridge and CSRR use dimensionless spectral tuning ratios based on each
  training fold's own `median(d)`.
- PCR and PLS are tuned by component count using the same repeated folds.
- Added held-out prediction tables with RMSE, MAE, R-squared, and model
  complexity.
- Added paired percentile-bootstrap RMSE contrasts between CSRR and each
  regularized comparator.
- Updated the Tecator vignette and standalone reproduction script to generate
  the complete manuscript comparison from one benchmark object.
- Added `pls` as an optional suggested package rather than a required
  dependency.

# csrr 0.0.3

- Added a Tecator manuscript-reproduction vignette based on
  `faraway::meatspec`.
- Added `inst/examples/tecator-paper.R` for a standalone reproducibility run.
- Added `prediction_metrics()` for RMSE, MAE, and held-out R-squared.
- Added `paired_rmse_bootstrap()` for paired percentile-bootstrap uncertainty
  in differences between two fixed held-out prediction sets.
- Locked the Tecator CSRR workflow to observations 1--172 for development,
  173--215 for testing, 10-fold CV repeated 5 times, seed `20261013`, and a
  121-point logarithmic `mu_ratio` grid from `1e-4` to `1e4`.

# csrr 0.0.2

- Added `csrr_path()` for efficient regularization paths using a single SVD.
- Added dimensionless tuning through `mu_ratio = mu / median(d)`.
- Added `cv_csrr()` with repeated K-fold cross-validation.
- Cross-validation rescales each candidate ratio using the training fold's
  own median nonzero eigenvalue.
- Added a repeat-level one-standard-error rule.
- Added `suppression_path()` for `omega_W`, `pi_hat_W`, and `psi_W`.
- Added S3 plotting methods for CSRR paths, CV curves, and suppression paths.
- Added path/CV unit tests, including agreement between one-point paths and
  single CSRR fits.

# csrr 0.0.1

- Initial package scaffold.
- Added CSRR fitting using the spectral representation.
- Added exact retained-suppressed decomposition.
- Added real, imaginary, least-squares, and suppressed coefficient extraction.
- Added suppression diagnostics `omega_W`, `pi_hat_W`, and `psi_W`.
- Added numerical checks for the retained-suppressed and residual-score identities.
