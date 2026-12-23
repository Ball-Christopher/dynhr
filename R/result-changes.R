## R/result-changes.R
## ---------------------------------------------------------------------------
## The result-change registry (E5 C3, plan section 7, class B "code").
##
## A table of every dynhr change that alters results -- a likelihood, a
## sampler kernel, a solution, a prior law -- with the version that shipped it
## and the COMPONENT TAGS it touches. An estimation spec declares the tags it
## uses (.est_component_tags()), so for two builds the registry says whether
## the code between them changed anything THIS run depends on:
##
##   * resuming a checkpoint across such a change is refused (the kernel or
##     target changed mid-chain) unless compute$on_mismatch = "warn";
##   * dynhr_rerun() warns, naming the changes and the version to install for
##     a bit-identical replay; any other build difference is only a message;
##   * dynhr_verify() lists them and expects the results to differ.
##
## Adding an entry: every fix whose NEWS entry says results change gets a row
## here, in the same commit, tagged with the narrowest tags that cover it (add
## a tag to .dynhr_component_tag_doc -- and to .est_component_tags() when a
## spec can use it -- if none fits). A tag no spec ever declares (girf, osr,
## ...) still documents the change; it just never blocks an estimation.
## Changes that only turned a crash or a loud error into a result, or moved
## values at the floating-point level (< 1e-10 relative), are not registered.
## ---------------------------------------------------------------------------

## What each component tag means: when a spec uses it. Tags of the form
## "likelihood:<type>", "obc:<filter>", "mode:<method>" and "sampler:<method>"
## are generated from the spec as well and may appear in registry rows.
.dynhr_component_tag_doc <- c(
  ## target: model, priors, data, likelihood (every stage uses them)
  prior_rules       = "every estimation (the estimated_params prior law and bounds)",
  bk_rank           = "every estimation (the order-1 Blanchard-Kahn rank condition, a singular QZ block Z11)",
  ghu_solve         = "every estimation (the order-1 shock loading ghu solve)",
  prior_uniform     = "a uniform prior",
  prior_stderr      = "an estimated shock stderr / var prior",
  prior_corr_skew   = "an estimated corr or skew row in estimated_params",
  shock_default_var = "a shock that the shocks block does not list",
  mod_parser        = "the .mod parse (documenting only: a spec keeps the parsed model by value and its content hash is class A)",
  deriv_special     = "model equations using normcdf / normpdf / erf / steady_state()",
  obs_trends        = "observation_trends / deterministic_trends",
  hetero_shocks     = "heteroskedastic_shocks (model block, override or plan)",
  perturbation_ho   = "a higher-order (pruned) solution",
  ss_linear         = "model(linear)",
  kalman            = "the Gaussian Kalman-filter likelihood",
  dare_missing      = "the Kalman likelihood with measurement error and missing data",
  whittle_lik       = "the Whittle likelihood",
  student_t         = "the Student-t filter likelihood",
  pskf_order1       = "the order-1 PSKF likelihood",
  pskf_mean         = "the PSKF shock mean (correlated skewed shocks)",
  pskf_cdf          = "the PSKF multivariate-normal CDF evaluation (pruning compensation, Phi_2 .. Phi_7)",
  obc_pwl           = "the piecewise-linear OBC solution (any OBC model)",
  obc_filter        = "the OBC Kalman (PKF) likelihood",
  obc_ppf           = "the OBC particle filters (PPF / COPF)",
  obc_mcp           = "mcp-tagged complementarity constraints",
  ms_struct         = "the structural Markov-switching filter",
  ms_regime_ss      = "structural Markov switching with regime steady states",
  ramsey_mult       = "a Ramsey model (lagged-multiplier state columns)",
  ramsey_foc        = "a Ramsey model (FOCs through model-locals)",
  planner_discount  = "a Ramsey / welfare step (planner discount)",
  ## mode stage
  grad_intercept    = "the analytic posterior gradient (measurement-constant scores)",
  grad_power        = "the analytic gradient / Hessian under power_posterior or system priors",
  grad_eqmap        = "the analytic solution-derivative gradient (implicit / adjoint)",
  grad_init         = "the posterior gradient's filter initialisation (lik_init) and hybrid FD base value",
  kalman_singular_F = "the Kalman filter's singular-F test (univariate fallback) and steady-state lock",
  kalman_kappa      = "the kappa (large-variance) Kalman initialisation (unit-root models, lik_init = kappa)",
  kalman_diffuse    = "the exact-diffuse Kalman initialisation (unit-root models, lik_init = diffuse / auto)",
  kalman_fixed_unknown = "the fixed-unknown (IRIS) Kalman initialisation (unit-root models, lik_init = fixed_unknown)",
  whittle_grad      = "the analytic Whittle gradient",
  exact_hessian_opt = "mode$exact_hessian = TRUE (the use_exact_hessian option)",
  proposal_bounds   = "the Step-6 proposal covariance at a mode on a prior bound",
  proposal_hessian  = "the Step-6 proposal Hessian (Sigma_prop / V_mode)",
  rfe_options       = "a full run (run_full_estimation) with non-default mode / RWMH options",
  ## sampler stage
  nuts_mass         = "NUTS / HMC / ChEES diagonal mass adaptation",
  hmc_jitter        = "the HMC step-size jitter",
  chees_mass        = "ChEES checkpoint resume (inverse mass)",
  dsmh_streams      = "DSMH chain random streams",
  smc               = "the SMC sampler (target, stage-0 draws, THAMES)",
  parallel_seed     = "parallel chains with a seed other than 42",
  child_seeds       = "two or more RWMH / PMMH / NUTS chains, or parallel SMC / DIME (per-chain and per-task seeds)",
  sampler_repeat    = "a sampler sequence that repeats a method",
  ## outputs, and tools outside estimation (documenting only)
  chain_summaries   = "a sampler stage (the chains' ESS / R-hat summaries and the THAMES marginal-likelihood SE)",
  posterior_outputs = "IRFs and moments at the posterior mean (outputs$stoch_simul)",
  diagnostics       = "the diagnostic battery (outputs$diagnostics)",
  moments_irfs      = "compute_moments() / compute_irfs() and variance decompositions outside estimation",
  theta_names       = "a posterior / gradient closure called directly with an unnamed or reordered theta (numDeriv, optim)",
  simulation        = "simulate_model() and the order-2 / order-3 simulators",
  cond_forecast     = "conditional forecasts",
  girf              = "compute_girf() order-2 GIRFs",
  solve_units       = "a model whose variables or equations differ in size by more than about 1e3",
  obc_pf            = "the perfect-foresight OBC path solver",
  ramsey_obc        = "Ramsey with occasionally-binding constraints",
  osr               = "optimal simple rules",
  discretion        = "discretionary_policy()",
  benchmark         = "dynhr_benchmark()",
  perfect_foresight = "perfect_foresight_solve(), mcp_solve_path() and dynamic_path_perturbation()",
  global_solution   = "solve_global(), its simulator, accuracy checks and particle filter",
  hank_panel        = "the HANK household-panel likelihoods and hank_mixture_laplace()",
  opp               = "optimal policy perturbations and Nash / regime Ramsey weights")

## The registry. One row per result-changing change: `version` (the release
## that shipped it), `components` (tags) and `description`.
##
## 0.9.3.8-0.9.3.33 had no per-version NEWS; their rows are backfilled from
## the commit messages (git log fdf271b8..2c6974b0) and the consolidated
## 0.9.4 NEWS. 0.9.3.8-0.9.3.12 (the messaging layer: conditions, cat() onto
## the message stream) and the report-rendering releases 0.9.3.30 / 0.9.3.32
## change no results and have no rows; 0.9.3.29 (run_diag = TRUE crashed
## after sampling) turned a crash into a result and is not registered.
.dynhr_result_changes <- local({
  rows <- list(
    ## ---- the D0-D41 adversarial diagnostics refresh (0.9.3.13-0.9.3.21) ----
    list("0.9.3.13", "diagnostics",
         "D0 scales rows / columns before its SVD (false FAIL on badly scaled equations) and checks the steady-state residual; D1 uses a finite-difference-aware rank tolerance (exactly unidentified models passed); D3 divides downward Morris steps by the signed step"),
    list("0.9.3.15", "diagnostics",
         "D4's posterior path is no longer always NA; D5 computes rank-normalised split R-hat and bulk / tail ESS matching posterior 1.7.0 (its ESS was ~3x too low, a scale-only mismatch passed); D6 no longer renormalises the prior over the posterior range (overlap inflated 15x) and builds it from log_prior()"),
    list("0.9.3.16", "diagnostics",
         "D7 no longer counts failed starts as basins; D8 re-solves at the posterior mean (its IRFs were calibration values); D9's posterior path compared 0 observables; D10 fractions read 100x small; D11 runs on historical_decomposition() output; D12 standardises by the per-period smoothed-shock sd (its gate failed 100% of correct models)"),
    list("0.9.3.17", "diagnostics",
         "D13 / D15 Gamma_k gain the missing Z T^(k-1) R Sigma_e D' term and no longer transpose VAR(p >= 2) lag blocks; D14 compares the best model with the runner-up (was the weakest competitor); D16 uses a nested-subsample Hausman test (false-FAILed 84% of stable models); D17 is wired into run_all_diagnostics(); D18 adds the per-period gap"),
    list("0.9.3.18", "diagnostics",
         "D19 compares order-1 and order-2 IRFs for the same shock vector (gap 4.5 against 0.02); D20, D23 use the finite-difference-aware rank (unidentified models passed); D23 (FAIL on every run) and D24 (always degenerate) re-solve per theta; D21 / D22 match parameters and observables by name"),
    list("0.9.3.19", "diagnostics",
         "D25 and D29 re-solve per theta (their Jacobians were zero); D27 re-solves the binding policy at each FD point (FAIL for every OBC model); D28 solves the ergodic regime distribution directly (power iteration was wrong for persistent chains); D26 computes the miscalibration derivative; D30 runs a genuine mpfr chain (JuliaCall backend removed)"),
    list("0.9.3.20", "diagnostics",
         "D31 runs (it never did) and compares constrained with unconstrained paths; D32 decodes the regime bitfield per constraint; D33 evaluates calibration maps in the allowlist sandbox; D34 Cochran-Q / nested Hausman tests; D35 uses a HAC score meat (plain OPG was blind to serial correlation); D36 LR intervals"),
    list("0.9.3.21", "diagnostics",
         "D37 uses Komunjer-Ng Prop. 3-S in the singular case (Delta_U was dropped: false PASS) and the FD-aware rank; D38 a unit-invariant log-parameter spectrum; D39 separates seven point classes and uses the shared prior sampler (its private copy had the IG1 / IG2 bug); D40 starts from the model initval; D41 re-solves at params with the estimation's measurement error"),
    ## ---- 0.9.4 bug-fix waves WS1-WS5 (0.9.3.23-0.9.3.28) ------------------
    list("0.9.3.23", c("posterior_outputs", "diagnostics"),
         "the posterior path re-solves the decision rule at the posterior mean: posterior_irfs, posterior_moments and the diagnostics' model_solve_fn used the calibration / mode-time rule (no structural parameter moved them; estimated shock stderrs were dropped)"),
    list("0.9.3.23", "bk_rank",
         "solve_perturbation() reports a singular QZ block Z11 (the Blanchard-Kahn rank condition) as bk_satisfied = FALSE with a classed warning; its pseudo-inverse rule was accepted by the likelihood before"),
    list("0.9.3.23", "obc_pwl",
         "OBC bounds are levels everywhere: the OBC-binding and Boehl paths disagreed when the steady state was non-zero"),
    list("0.9.3.23", c("ss_linear", "benchmark"),
         "model(linear) solves the affine steady state A y = -c instead of zero-filling non-zero constants (every level -- measurement constants, OBC bounds, forecasts -- was off by the constant): the SW2007 dynhr_benchmark() log posterior is -874.6253133934 (was -1968.70 with ctrend, constepinf, constelab and conster dropped; fingerprint re-recorded in 0.9.3.27)"),
    list("0.9.3.23", "ms_struct",
         "the ergodic regime distribution (Markov-switching specs, regime Ramsey) is one SVD null-space solver, replacing power iterations that never left the uniform start for persistent chains"),
    list("0.9.3.23", c("moments_irfs", "posterior_outputs", "diagnostics"),
         "order-1 variance decompositions (compute_moments(), D10) Cholesky-orthogonalise correlated shocks in declared order, as Dynare does; both IRF APIs use one shock-scale helper with params winning over dr$Sigma_e"),
    list("0.9.3.23", c("perturbation_ho", "moments_irfs"),
         "pruned order-2 lag autocovariances (compute_moments_order2(), pruned_ss_moments()) use the exact augmented-system formula: the lag-1 autocorrelation of an AR(1) state came out rho^3"),
    list("0.9.3.23", "simulation",
         "simulate_model() honours shock correlations; simulate_model_order2(pruning = FALSE) is a genuinely unpruned recursion"),
    list("0.9.3.23", "planner_discount",
         "ramsey_policy() honours a betta discount; order-1 unconditional welfare is NA with a reason; welfare_se is stored (n_periods default 2000)"),
    list("0.9.3.24", "chain_summaries",
         "one ESS / R-hat implementation (split, rank-normalised, folded R-hat; bulk / tail ESS matching posterior 1.7.0) for the posterior runner's convergence summary, sampler_diagnostics() and SBC: the old shared helper counted lag 0 twice (ESS ~3x too low) and pooled chains by concatenation"),
    list("0.9.3.24", c("chain_summaries", "smc"),
         "thames_mdd(se_method = \"iid\") includes the truncation indicator's variance (mean SE / across-seed sd 0.41, now 0.93)"),
    list("0.9.3.24", c("prior_rules", "smc"),
         "log_prior() and log_prior_density() (and the prior gradient) share one density per distribution, IG1 / IG2 with sd = Inf using the mean-preserving limits; the prior sampler (SMC, SMC2, SBC, D39) draws truncated normal / gamma / inverse gamma by inverse CDF instead of clamping, which put point masses at the bounds"),
    list("0.9.3.25", "diagnostics",
         "a WARN level (pass = TRUE, warn = TRUE); D5 WARNs at R-hat > 1.01, FAILs at >= 1.05 and WARNs when bulk / tail ESS < 100 x n_chains (the flat 1000 target is gone); D0 separates unit-root singularity (WARN) from redundant equations (FAIL); D40 flags near-unit roots and is wired in; D20's strength table gates only under weighting = \"sampling\"; D29 uses the model-implied moment covariance"),
    list("0.9.3.26", "diagnostics",
         "D8's default benchmarks check response signs only, over periods 1-8; D9's model sds include measurement-error variances; D41's variance test is kurtosis-robust (t5 innovations reject 0.071 against 0.251 at nominal 5%); D15 demeans by the decision-rule steady state and adds the lambda = Inf endpoint"),
    list("0.9.3.27", c("obc_pwl", "obc_filter"),
         "the one-period OBC regime check and the LCP solver (Lemke / Newton) compare deviations with deviation-form bounds (they used the level bounds: Lemke returned an empty spell, Newton bound every period on a non-zero-steady-state model)"),
    list("0.9.3.27", c("perturbation_ho", "moments_irfs"),
         "compute_moments_order2() variance decompositions Cholesky-orthogonalise correlated shocks like order 1 (22% of the variance was unattributed)"),
    list("0.9.3.27", "simulation",
         "simulate_model_order3(pruning = FALSE) is a genuinely unpruned cubic recursion (it used the order-1 state rule)"),
    list("0.9.3.28", "prior_corr_skew",
         "estimated corr a, b and skew <shock> rows were applied as the first shock's stderr, so the estimated correlation / skewness never reached the likelihood; they now set the correlation / skewness (overriding shocks-block expressions)"),
    list("0.9.3.28", "simulation",
         "simulate_model() for skewed shocks, simulate_model_order2 / order3 and the SBC data generator draw the PSKF likelihood's joint closed-skew-normal law (the order-2/3 simulators drew Gaussian shocks; simulate_model ignored corr for skewed shocks); the order-3 Gaussian path honours corr"),
    list("0.9.3.28", "obc_filter",
         "the PKF binding check uses the shared level-to-deviation bound conversion"),
    ## ---- prior sensitivity (0.9.3.31, 0.9.3.33) ----------------------------
    list("0.9.3.31", "diagnostics",
         "prior sensitivity builds its flat priors from the parsed estimated_params instead of re-parsing the .mod text (trailing % comments with commas were read as bounds) and reuses the informative fit's me_variance (a vector fallback gave loglik -Inf)"),
    list("0.9.3.33", "diagnostics",
         "prior sensitivity starts its flat-prior search at the informative mode (from the support midpoints NZSIM stopped short and flagged 30 of 68 parameters as prior-driven); a search ending below its start is INFO"),
    ## ---- 0.9.3.34 onwards (per-version NEWS archived in dev/) ----------------
    list("0.9.3.34", "shock_default_var",
         "a shock missing from the shocks block no longer borrows its variance from a same-named sig_/stderr_/sigma_ parameter (it has zero variance, as in Dynare)"),
    list("0.9.3.35", "whittle_lik",
         "the Whittle likelihood counts each ordinate once and compares the periodogram with the spectral density (not 2*pi times it): Whittle posteriors were too wide and the shock scale biased"),
    list("0.9.3.35", "student_t",
         "the Student-t filter adds the measurement-error term K me K' to the state-covariance update"),
    list("0.9.3.36", c("mod_parser", "deriv_special"),
         "the .mod parser no longer truncates equations or swallows malformed # lines; derivatives of x^steady_state(y), erf and 2/3-argument normcdf / normpdf fixed"),
    list("0.9.3.37", "mod_parser",
         "predetermined_variables re-timing through model-locals and lagged auxiliaries; EXPECTATION(k)(expr)"),
    list("0.9.3.38", "cond_forecast",
         "conditional forecasts use the full shock covariance"),
    list("0.9.3.38", "ramsey_foc",
         "Ramsey first-order conditions keep derivatives through model-locals; the generated Ramsey .mod is written at full precision"),
    list("0.9.3.38", "perturbation_ho",
         "models with no state variables get their order-2 to order-5 shock terms"),
    list("0.9.3.38", "ss_linear",
         "model(linear) with a singular static Jacobian is solved by minimum-norm least squares; an inconsistent system reports converged = FALSE"),
    list("0.9.3.38", "discretion",
         "discretionary_policy() requires a discount instead of using 0.99 silently"),
    list("0.9.3.39", c("prior_rules", "smc"),
         "estimated_params follows Dynare: bounds are the prior support within [LB, UB], p3/p4 are a generalised-beta support / shift / truncation, INITVAL starts the mode search; one prior sampler for SMC and the other samplers"),
    list("0.9.3.39", "prior_stderr",
         "an estimated stderr prior is renamed to sig_X only when the shock's stderr expression uses sig_X"),
    list("0.9.3.40", "grad_power",
         "the analytic posterior gradient and exact Hessian include power_posterior and system priors (gradient mode finding targeted another posterior)"),
    list("0.9.3.40", "diagnostics",
         "chain_diagnostics() uses rank-normalised split R-hat and Geyer ESS; prior CDFs and quantiles honour p3/p4"),
    list("0.9.3.42", "smc",
         "SMC tempers power_posterior and system priors and draws stage 0 from the parameter prior; THAMES re-indexes resampled particles; the adaptive lambda targets the combined-weight ESS"),
    list("0.9.3.43", "perturbation_ho",
         "order-4/5 sigma terms when a current shock enters the model nonlinearly"),
    list("0.9.3.45", "sampler_repeat",
         "a repeated sampler method is pooled once (its draws were counted twice)"),
    list("0.9.3.47", c("obs_trends", "mod_parser"),
         "observation_trends are applied to the data (they were ignored); var(log) is implemented"),
    list("0.9.3.50", "nuts_mass",
         "the diagonal mass adaptation of NUTS / HMC / ChEES sets the INVERSE mass to the warmup variance (it set the mass)"),
    list("0.9.3.51", "chees_mass",
         "ChEES checkpoints store the inverse mass (a resumed chain drifted by ~1e-15)"),
    list("0.9.3.56", c("hetero_shocks", "mod_parser"),
         "integer heteroskedastic_shocks periods are offset by first_obs > 1; model-locals with a lead or lag are re-timed"),
    list("0.9.3.57", "hmc_jitter",
         "dynhr_hmc() jitters its step size by +/-20% by default"),
    list("0.9.3.59", "obc_mcp",
         "MCP upper-bound and two-sided constraints (sign of the Fischer-Burmeister Jacobian)"),
    list("0.9.3.66", "diagnostics",
         "kalman_smoother(method = \"auto\") restarts on the univariate recursion when the innovation covariance is singular"),
    list("0.9.3.71", "osr",
         "osr() no longer imposes a hidden [0.1, 10] box and penalises unit-root loss variables"),
    list("0.9.3.76", "prior_uniform",
         "uniform_pdf P1, P2 are the mean and standard deviation, as in Dynare (they were read as bounds)"),
    list("0.9.3.78", c("mod_parser", "ramsey_obc"),
         "Dynare command options with lists are no longer corrupted; ramsey_constraints are imposed"),
    list("0.9.3.81", "girf",
         "compute_girf()'s analytic order-2 GIRF for horizons >= 2"),
    list("0.9.3.82", c("obc_pf", "ramsey_obc", "planner_discount"),
         "pf_newton_solve() releases binding OBC periods; planner_discount from the .mod is honoured"),
    list("0.9.3.83", "ms_struct",
         "the structural Markov-switching filter scores y_t with the regime in force at t"),
    list("0.9.3.84", "whittle_grad",
         "the analytic Whittle gradient no longer drops a finite-differenced parameter's slot"),
    list("0.9.3.86", c("dsmh_streams", "sampler:dsmh"),
         "DSMH chains run on per-chain seeded streams (seeded draws change)"),
    list("0.9.3.88", "ramsey_mult",
         "solve_perturbation() zeroes a state's ghx column only for a literal v = 0 equation (the Ramsey lagged multiplier kept its commitment)"),
    list("0.9.3.89", c("mod_parser", "obs_trends"),
         "trend_var / deflators are detrended at parse; deterministic_trends merge into observation_trends; var(...) with nested parentheses parses"),
    list("0.9.3.90", c("ms_struct", "ms_regime_ss"),
         "structural Markov switching with regime-dependent steady states: the exact constant k_s, and the filter's state and observation intercepts"),
    list("0.9.3.92", "obc_pwl",
         "piecewise-linear OBC paths for binding spells longer than one period and interacting constraints; OBC bounds replace the right equation"),
    list("0.9.3.93", "obc_filter",
         "the OBC Kalman filter is Dynare 7's OccBin piecewise-linear filter (OBC likelihoods change)"),
    list("0.9.3.94", "obc_ppf",
         "the OBC particle filters use the OccBin multi-period solution per particle and propagate all-missing periods"),
    list("0.9.3.96", "dare_missing",
         "kalman_filter(method = \"dare\") handles missing observations when me_variance > 0 (it returned -Inf)"),
    list("0.9.3.96", "pskf_mean",
         "the PSKF shock mean under correlated skewed shocks is the exact closed-skew-normal mean"),
    list("0.9.3.100", "benchmark",
         "dynhr_benchmark() reports the acceptance rate (it was always NA)"),
    list("0.9.3.101", "exact_hessian_opt",
         "run_mode_finding() honours dynhr_set_options(use_exact_hessian = TRUE)"),
    list("0.9.3.104", "pskf_order1",
         "the order-1 PSKF likelihood uses the exact contemporaneous state space (it used the wrong law whenever an observable loads a current shock)"),
    list("0.9.3.105", "grad_intercept",
         "the analytic gradient keeps the likelihood score of parameters that only shift an observable's steady state (every grad_method)"),
    list("0.9.3.106", "grad_eqmap",
         "analytic solution-derivative gradients (implicit / adjoint / adjoint_solution) use the system's compound-LHS equation ordering"),
    list("0.9.3.107", "parallel_seed",
         "parallel RWMH / NUTS / SMC / DIME chains honour the seed (they always used seed_base = 42)"),
    list("0.9.3.107", "rfe_options",
         "run_full_estimation() honours transform_params, rwmh_*, proposal_cov_method and use_exact_hessian"),
    list("0.9.3.109", "grad_eqmap",
         "grad_method option default is now \"auto\" (adjoint_solution for the Gaussian likelihood): sampler gradients with analytic_grad = TRUE change"),
    list("0.9.3.110", c("grad_eqmap", "hetero_shocks"),
         "cumulant adjoint_solution with estimated shock stds; shock_scale on a unit-root model no longer gives loglik = -Inf"),
    list("0.9.3.111", "grad_power",
         "the mode-stage analytic gradient receives the same target as the objective (power_posterior / likelihood extras); shadowing extras are mapped to typed fields"),
    list("0.9.3.115", "grad_init",
         "make_posterior_grad() honours lik_init (diffuse near-unit roots had the \"auto\" slope); hybrid takes its FD base value from the objective (rounding-level change; ~1e8 error on singular-F models such as art_zlb_mcp, where analytic methods are now refused)"),
    list("0.9.3.117", "grad_init",
         "the sampler-stage (NUTS/MALA/ChEES, serial, mirai, pooled) and parallel mode gradients honour lik_init; posterior_hessian() refuses a non-stationary P0 in force"),
    list("0.9.3.118", "pskf_cdf",
         "the PSKF likelihood (also pskf_smoother and the HANK truncation filter) evaluates the pruning compensation with the deterministic CDF up to dimension 5 (was Mendell-Elston from dimension 3) and checks 4-/5-dimensional Miwa CDFs, falling back to a separation-of-variables rule: up to 12-18 nats with several skewed shocks, 0.14 nat with one (option pskf_cdf = \"fast\" restores the old evaluation); round-off variances no longer enter the CSN pseudoinverse as directions"),
    list("0.9.3.119", "kalman_singular_F",
         "the singular-F univariate fallback follows Dynare's rule (rcond(F) < kalman_tol and a diag or correlation-rcond below it): small-scale well-conditioned F (art_zlb_mcp: 1227.49 -> 3280.37) no longer drops components; the steady-state lock is relative to max|P| (logliks move at the 1e-7 level on small-P models); lik_init reaches the parallel mode portfolio, newrat H0 seed, at-mode Hessian, Sigma_prop and SBC gradients"),
    list("0.9.3.121", c("kalman_singular_F", "grad_init"),
         "Lyapunov/P0 solvers (R and C++) converge on a relative tolerance (P0 last bits move; small-scale models were up to 6e-6 nats off); the Kalman score and steady-state adjoint lock where the forward filter locks (hybrid kept an early-locked shock-std score, 1e-5 relative off, on small-P models); missing-data / shock_scale / me_extra branches apply the singular-F rule (were up to ~500 nats off on relatively singular F); parallel mode finding passes system_priors to the daemons' objective and gradient"),
    list("0.9.3.122", "pskf_cdf",
         "every PSKF multivariate-normal CDF of dimension 3-7 uses a deterministic C++ tilted separation-of-variables lattice rule with log-scale error below max(1e-5, 1e-7|log p|) (checked/plain Miwa and the R lattice were 1e-3 to 1e-1 nat off in orthant tails, non-finite in deep tails); dimension-2 CDFs on the log scale (lost all mass below -8, floored at log p = -36); correlations below 1e-3 no longer zeroed; pskf_cdf = \"fast\" unchanged"),
    list("0.9.3.123", c("kalman", "kalman_diffuse", "grad_init"),
         "the exact-diffuse phase tests the unit-free F_inf / P_inf on their own (Dynare's form): with innovation variances above ~1e10 in the data's units the diffuse phase ended early (10-30 nats); the diffuse smoother and adjoint gradient follow"),
    list("0.9.3.123", c("kalman", "grad_init", "student_t", "ms_struct"),
         "lik_init = \"auto\" accepts a stationary P0 that is PSD up to round-off relative to its own scale (was an absolute -1e-8): singular-but-valid large-scale P0s no longer switch to the diffuse / kappa init (18 nats); a user P0 is validated relative to its scale"),
    list("0.9.3.123", c("perturbation_ho", "likelihood:pruned"),
         "the pruned augmented-state covariance is solved block-balanced (order 2 and 3): the first-order block of the order-3 covariance was up to 1.4e-6 relative off when shock scales exceed 1"),
    list("0.9.3.123", "likelihood:cumulant",
         "the GMM weight matrix uses a per-moment ridge (correlation form) and a relative lag truncation: the weighted cumulant likelihood no longer depends on the data's units (was 2.6-3.0 nats off at scale 1e-4)"),
    list("0.9.3.123", "likelihood:tpf",
         "the TPF initial-cloud Cholesky jitter is relative to each state's variance (fixed-seed logliks move ~1.5e-10 relative)"),
    list("0.9.3.124", c("obc_pwl", "obc_filter", "obc_ppf"),
         "OccBin regime decisions (PKF, PPF/COPF, boehl_solve_regime_path, occbin simulation) use Dynare's plain inequalities with a round-off band relative to |x|+|b| and to the tagged equation's term magnitudes, not an absolute 1e-8: bound violations below 1e-8 in level units now bind; changes only near-kink cases or small-unit models (COPF was 3.2e-2 nats off at scale 1e-4); Dynare-parity goldens unchanged"),
    list("0.9.3.126", c("obc_pwl", "obc_mcp"),
         "solve_obc_lcp (Lemke and Newton) decides relative to max|q|, max|M| and the relative OccBin round-off band (was absolute 1e-8 / 1e-6): a violation below 1e-8 in level units now binds; occbin_solve_path's Newton stops per equation relative to its term magnitudes (small-unit paths stayed at the steady state); results at natural scale unchanged"),
    list("0.9.3.126", "obc_ppf",
         "the PPF/COPF initial particle cloud falls back in the model's units (one-period shock covariance without a stationary P_0; eigen square root of a PSD-singular P_0), was diag(1e-6) / diag(1e-3): logliks change only for singular-P_0 or unit-root slack models (up to 71 nats at scale 1e-4)"),
    list("0.9.3.127", c("grad_eqmap", "grad_init"),
         "make_posterior_grad()'s own default grad_method is now \"auto\" (was \"hybrid\"), so mode finding, the Hessian, SBC and the parallel mode / NUTS entry points take the exact gradient: hybrid missed the 1e-6 exactness gate on every benchmark model (8e-4 .. 2.5e-2 relative; 0 instead of 236.5 at a bound on NZSIM) and the exact method was 1.5-6.6x faster on 6 of 7 models (replication/grad_bench_2026-09-28)"),
    list("0.9.3.128", c("obc_pf", "ramsey_obc"),
         "pf_newton_solve / ramsey_obc_pf regime decisions use Dynare's plain inequalities with a round-off band relative to |y|+|b| and the relaxed equation's term magnitudes (was absolute tol), and Newton also requires every equation's residual within tol times its term magnitude (max|R| < tol kept): small-unit models no longer stay all-slack (paths 20-99% off at 1e-6 x natural units); natural-scale results bit-identical (0 of 9,104 decisions moved)"),
    list("0.9.3.128", c("sampler:nuts", "diagnostics"),
         "dynhr_nuts()$acceptance_rate (and NUTS chain_stats$accept_rate, sampler_diagnostics) is the mean post-warmup NUTS acceptance statistic (new $accept_stat / $accept_stats / $move_rate); it was 1 - mean(treedepth == 0), identically 1; draws unchanged"),
    list("0.9.3.130", "proposal_bounds",
         "Step-6 proposal covariance at a mode on a prior bound (the central FD stencil left the support): bound parameters get their one-sided inward curvature and are decoupled, the rest the curvature with them held at the bound (was: non-finite Hessian -> .make_pd prior variances for every coupled parameter); the exact-Hessian path decouples likewise; run_mode_finding() returns $Sigma_prop_eta there. Interior modes unchanged"),
    list("0.9.3.131", "proposal_bounds",
         "transform_params samplers use run_mode_finding()'s $Sigma_prop_eta at a mode on a prior bound (RWMH/CPM proposal, parallel NUTS proposal, serial NUTS/ChEES initial mass; was the delta method ~1e6+ too wide -> RWMH froze); the estimate runner's proposal is build_sigma_prop's bound-aware Step 6"),
    list("0.9.3.131", c("sampler:nuts", "sampler:chees"),
         "serial NUTS / ChEES initial eta-space mass is the eta precision d^2 / Var(theta) (was 1 / (Var(theta) d^2): off by d^4 per parameter, ~1e8 for a log-transformed parameter near 0.01); warmup starts from the right metric"),
    list("0.9.3.132", c("sampler:nuts", "sampler:mala"),
         "metric = \"hessian\" under transform_params handed the THETA-space Sigma_prop over as the eta metric (off by d_i d_j per entry); now D^-1 Sigma D^-1 (Sigma_prop_eta at a bound mode)"),
    list("0.9.3.132", "sampler:rwmh",
         "the CPM path (tpf with cpm_rho_u) drove a THETA-space random walk with an ETA-space covariance; rwmh_cpm() now takes the transform and walks in eta"),
    list("0.9.3.132", "sampler:nuts",
         "parallel (mirai) and pooled NUTS with analytic_grad and transform_params applied the eta chain rule to the gradient twice (an eta closure fed theta); the daemons now pass the theta gradient -- draws were valid (the energy used the true target) but the trajectories were inefficient"),
    list("0.9.3.133", "sampler:nuts",
         "parallel NUTS takes its initial eta mass / chain dispersal from the same covariance as the serial path (sampler's Sigma_prop > Sigma_prop_eta at a bound mode > the mode's scaled Sigma_prop; was the unscaled V_mode first); metric = \"whittle_fim\" now genuinely falls back to the eta-converted Hessian metric (was always diagonal) and a degenerate FIM is no longer used as an identity metric"),
    list("0.9.3.134", "proposal_hessian",
         "Step-6 proposal covariance (Sigma_prop, V_mode; proposal_cov(method = \"full\")) is the symmetrised central difference of the mode stage's exact gradient when it has one (gaussian/cumulant/whittle, no OBC, non-hybrid; 2n gradient calls; was the 2n(n+1)-evaluation log-posterior stencil): more accurate (fs2000 4e-6 vs 8e-4 relative), Sigma_prop moves ~1e-3 relative; the parallel Step-6 posterior now includes the system prior (was dropped on the pool)"),
    list("0.9.3.135", c("exact_hessian_opt", "mode:newrat"),
         "posterior_hessian() (t2_method loop / contract_once, the default) looked up the second-order solution blocks by param_names position instead of structural-parameter position: whenever an estimated shock stderr preceded a structural parameter the exact Hessian was wrong (SW2007: 13% Frobenius, stderr block 33%, csigl diagonal 22.7x); affects use_exact_hessian / mode$exact_hessian proposals and the newrat analytic H0 seed"),
    list("0.9.3.136", "grad_eqmap",
         "exact gradient faster, result change at FD-noise level: dSigma_e/dtheta is the exact derivative of .get_shock_cov() (stderr / variance / corr priority chain, stats::D() on shocks-block expressions; FD kept only where D() is not exact) -- the gradient moves <= 1e-10 relative on small models, 2e-9 on NZSIM (old FD rounding amplified by 1/s^2); the parameter Jacobian is emitted sparse and contracted over its non-zeros (<= 1e-14)"),
    list("0.9.3.137", c("grad_eqmap", "likelihood:cumulant", "likelihood:pruned", "sampler:nuts"),
         "dSigma_e/dtheta in the order-2 solution derivatives / order-2 adjoint (cumulant gradient, pruned-SS chain, method-of-moments analytic Jacobian) and in the Whittle-FIM NUTS metric is the exact derivative of .get_shock_cov() (was central FD; FD kept only where stats::D() is not exact): gradients / Jacobian / FIM move <= ~2e-10 relative"),
    list("0.9.3.138", c("sampler:nuts", "sampler:hmc", "sampler:chees", "sampler:mala"),
         "fused log-posterior + gradient (attr(make_posterior_grad(...), \"logpost_grad\")) pair-checked against log_post_fn at the start (1e-10 relative): one evaluation per new leapfrog point (was two gradients + one log-posterior), gradient carried; chains move at rounding level (SW2007 NUTS 3.6e-10 after 12 iterations); the unfused path is unchanged"),
    list("0.9.3.139", c("grad_power", "sampler:nuts", "sampler:hmc", "sampler:chees", "sampler:mala"),
         "the runner's sampler gradient (serial NUTS / ChEES / MALA / HMC and the parallel NUTS daemons, independent and pooled) includes the context's system prior and power_posterior, so it is the gradient of the sampled log-posterior and the fused path applies (was: the gradient without the system prior); fusion is dropped with an infeasibility penalty; HMC takes the runner's analytic gradient (sampler_spec(\"hmc\") gains analytic_grad / grad_method); the unfused path carries the gradient (identical draws, half the gradient calls; NUTS lowrank / fisher_diag n_grad_evals drop)"),
    list("0.9.4", c("sampler:nuts", "sampler:hmc", "sampler:mala", "sampler:chees", "grad_eqmap"),
         "the runners' gradient samplers (NUTS / HMC / MALA / ChEES in run_posterior_estimation / run_full_estimation / run_estimation) default to analytic_grad = TRUE: the exact gradient wherever the likelihood has one (was a finite-difference gradient unless requested); default-argument draws change; analytic_grad = FALSE reproduces the old behaviour"),
    list("0.9.4", "mode:newrat",
         "dynhr_set_options(use_analytic_hess = FALSE) is honoured (mode spec field analytic_h0; the newrat analytic H0 seed); it was accepted and ignored"),
    list("0.9.4", "theta_names",
         "every theta-taking closure (make_posterior / make_log_posterior and every likelihood factory, make_posterior_grad and its logpost_grad companion, make_transformed_logpost / make_transformed_grad, make_loglik_contrib) reads theta by name: an UNNAMED theta of length nrow(prior_spec) is taken in prior_spec$name order (was: mapped onto nothing -- logprior 0 and the calibrated model's likelihood; sw2007 at the mode -2383 instead of -874.6), a permuted named theta maps by name (the gradient relabelled it positionally), and a wrong-length or mis-named theta is an error of class dynhr_error_theta_names. Named prior-order calls, and so every spec-driven run, are unchanged"),
    list("0.9.4", "likelihood:cumulant",
         "order-3/4 cumulant log-likelihood and adjoint gradient no longer abort with solve.default(V): computationally singular when eigen(hx) returns a numerically singular eigenvector matrix (an exactly repeated eigenvalue, e.g. fs2000's double structural zero at alp = 0.34 / 0.35601 / 0.40): those points use a doubling solve (matches a dense Kronecker solve to machine precision); order 4 no longer inverts blockdiag(Sigma_x, Sigma_e), so rank-deficient Sigma_x models evaluate (fs2000 errored at every theta); previously finite values unchanged"),
    list("0.9.4", "smc",
         "smc(phi_schedule = ) without approx_loglik_fn (likelihood tempering) is used as lambda_schedule (was: ignored, adaptive tempering ran silently); dynhr_smc_model_tempered() withholds phi_schedule from Stage 1; dynhr_set_options(x = NULL) un-sets an option so its registered default applies (the do.call(dynhr_set_options, old) restore idiom used to store NULL)"),
    list("0.9.4", "ghu_solve",
         "order-1 shock loading ghu = -(f_0 + f_+ P)^{-1} f_u is solved by plain LU (tol = 0, Dynare parity) however ill-conditioned; an rcond < 2.2e-16 used to route it to a silent truncated-SVD pseudo-inverse (a wrong ghu under bk_satisfied = TRUE; nk_small near-unit-root corner loglik -668108 -> -11337); an exactly singular system now sets bk_satisfied = FALSE with dynhr_warning_ghu_singular"),
    list("0.9.4", "ms_struct",
         "ms_solve per-regime ghu and fixed-point step use plain LU (tol = 0): ill-conditioned but nonsingular systems are solved instead of pseudo-inverted or declared diverged"),
    list("0.9.4", "pskf_cdf",
         "accurate-mode bivariate normal log-CDF uses Genz's BVND (C++) when p >= 1e-3 (log-scale quadrature kept below) and logcdf_ME_r's block dispatch runs in C++ (bit-identical): each bivariate log-CDF moves <= 1e-13, PSKF loglik <= 3e-12 relative (the general path's own one-ulp floor); pskf_cdf = \"fast\" unchanged; ~2.4x faster on the Reiter-HANK probe"),
    list("0.9.4", "pskf_cdf",
         "accurate-mode q = 3 normal log-CDF blocks use Genz's exact trivariate TVN (C++, mvn_logcdf3_cpp) when p >= 1e-3, det(correlation) >= 1e-8 and the adaptive rule converges (the lattice otherwise; the same rule in the C++ and R dispatch): each such call moves by the lattice's error (~3.6e-7) to within ~1e-15 of mvtnorm TVPACK; PSKF loglik moves ~1e-5 to 1e-4 toward the exact value (Reiter-HANK probe +3.8e-5, now 3e-13 from a TVPACK reference); pskf_cdf = \"fast\" unchanged; ~1.85x faster on the Reiter-HANK probe"),
    list("0.9.4.1", c("likelihood:cumulant", "mode:newrat"),
         "cumulant mode finding with a weight_matrix uses the exact gradient of -T/2 delta' W delta (was the numerical gradient); run_mode_finding(likelihood = \"cumulant\", <cumulant extra> = ...) runs (was an unused-argument error in the optimiser); identity-weighted gradients unchanged"),
    list("0.9.4.2", c("perturbation_ho", "smc"),
         "order-2..5 perturbation coefficient solves (A_L systems, the order-4 Sylvester and the compact Sylvester sweep) use LU with tol = 0: an ill-conditioned but nonsingular A_L (rcond < 2.2e-16) is solved instead of erroring through the qr.solve (tol = 1e-7) fallback or silently taking its least-squares answer (order 2 warned); an exactly singular one is a dynhr_error_singular_system; well-conditioned results bit-identical. smc(lambda_schedule = , approx_loglik_fn = ) is a dynhr_error_inapplicable_argument (was silently ignored); dynhr_smc_model_tempered() applies lambda_schedule to Stage 1 only"),
    list("0.9.4.3", "likelihood:pskf",
         "PSKF filter: the per-period S_pred inverse is a pivot-tested Cholesky inverse when the covariance is well conditioned (the eigen pseudoinverse otherwise, unchanged) and the prediction-step products are re-associated to share intermediates: loglik moves at the PSKF round-off floor (<= ~3e-12 relative; Reiter-HANK probe 1.6e-13 relative)"),
    list("0.9.4.6", c("likelihood:pskf", "pskf_cdf"),
         "Mendell-Elston normal log-CDF (blocks wider than miwa_qmax, lattice/Miwa declines, and every q > 2 compensation block under pskf_cdf = \"fast\"): the conditional-mean shift had the wrong sign and each off-diagonal of the conditional covariance was shrunk twice; per-call errors of several nats (median 1.1, max 6.5 vs mvtnorm) drop to median 0.016. Couplings below 1e-8 inside a block of >= 4 are zeroed before choosing the evaluator, so round-off no longer joins exactly evaluable blocks into a Mendell-Elston block. PSKF logliks change where these paths are reached: with default settings 24/200 random 1-3 shock systems, 6 by > 1 nat; pskf_cdf = \"fast\" moves toward the exact likelihood (e.g. 18.4 -> 0.002 nat off a particle-filter oracle); the Reiter-HANK probe is unchanged (1e-13)"),
    list("0.9.4.6", "likelihood:pskf",
         "the PSKF likelihood recursion (store_path = FALSE) runs in C++ (pskf_filter_cpp), the R recursion kept as reference (use_cpp = FALSE) and as the fallback when a C++ CDF evaluator declines: loglik agrees with the R path to <= 5e-12 relative (the chain's round-off floor; up to ~6e-11 on near-singular random systems, within the R path's own sensitivity); Reiter-HANK probe 62 -> 13 ms"),
    list("0.9.4.10", "likelihood:pskf",
         "PSKF smoother (pskf_smoother / store_path = TRUE) forward pass runs in C++: loglik and Gaussian moments agree with the R recursion to <= 5e-12; smoothed means / covariances move within the R recursion's own 2-ulp input sensitivity (<= ~1e-6 relative on rank-deficient systems such as Reiter-HANK, ~1e-10 on well-conditioned ones)"),
    list("0.9.4.12", c("likelihood:whittle", "likelihood:cumulant", "likelihood:pruned", "likelihood:pskf", "likelihood:tpf"),
         "shock_scale (heteroskedastic_shocks) with whittle / cumulant / pruned / pskf, and me_extra (filter_tunes) with those or tpf, is a dynhr_error_inapplicable_argument: those likelihoods never implemented them and silently evaluated the homoskedastic / tune-free posterior (also when a runner applied a .mod block automatically)"),
    list("0.9.4.13", c("grad_eqmap"),
         "order-2 solution derivatives / order-2 adjoint K_xx solves and the third-cumulant adjoint hx contraction run as Kronecker-structured C++ kernels (use_cpp = FALSE keeps the R reference): pruned and cumulant exact gradients move by <= ~1e-9 relative (the dense QR reference's own error on ill-conditioned K_xx); sw2007 cumulant 1:3 gradient 17.5 -> 0.36 s"),
    list("0.9.4.15", c("likelihood:cumulant", "grad_eqmap"),
         "cumulant third / fourth model cumulants (compute_third_cumulant, compute_fourth_cumulant, .fourth_cumulant_closed_form) and the cumulant adjoint gradient used diag(stderr^2) for Sigma_e, dropping shock correlations: cumulant / GMM / method-of-moments results change for models with corr entries (MC z up to 50 -> < 2); the auto (adjoint_solution) cumulant gradient was ~3% off FD for them; diagonal-Sigma_e models bit-identical"),
    list("0.9.4.18", c("likelihood:pskf", "likelihood:tpf"),
         "PSKF (order 1 and 2) square data (T == n_obs) is oriented by dimnames: a documented n_obs x T square matrix was transposed (wrong loglik); unnamed square is an error. tpf_loglik_sd_preflight() restores the caller's RNG stream (downstream random draws after a preflight change)"),
    list("0.9.4.19", "cond_forecast",
         "soft conditional forecasts are the exact Gaussian conditional of the shock path (anticipated: joint posterior; unanticipated: new period-by-period variant), include the contemporaneous shock in paths (was omitted), draw coherent model trajectories (were independent per-period perturbations), honour free_shocks and no longer use P0; hard conditions through zero-variance shocks error (dynhr_error_cf_infeasible) instead of silently missing; malformed value / horizon / stderr error (dynhr_error_bad_argument)"),
    list("0.9.4.23", c("likelihood:cumulant", "grad_eqmap"),
         "compute_third_cumulant adds the omitted order-sigma^6 product-of-three-second-order-terms contribution (exact; grows with shock scale: analytic/MC 0.95 / 0.81 / 0.51 at 1x / 2x / 4x on rbc2shock) and fixes the third cross-cumulant for hx with complex-conjugate roots (imaginary parts were discarded); cumulant / GMM / MoM objectives and gradients with order 3 change"),
    list("0.9.4.24", "pskf_cdf",
         "pskf_cdf = \"fast\" removed (raises dynhr_error_pskf); the default \"accurate\" evaluation is unchanged (bit-identical)"),
    list("0.9.4.25", c("likelihood:pskf", "sampler:nuts", "sampler:hmc", "sampler:chees", "sampler:mala"),
         "finite-difference gradients of PSKF log-posteriors (the gradient samplers' .hmc_gradient) replay the pruning selection recorded at the current point, so a stencil straddling a kept-set switch no longer differentiates the loglik jump (errors of 3-390 at bisected switch points; now <= 2e-5). Chains change only where a switch was straddled; the loglik value path is bit-identical"),
    list("0.9.4.26", c("likelihood:pskf", "mode:newrat", "mode:combined", "mode:nelder", "mode:cmaes_jade", "mode:trust_region"),
         "PSKF finite-difference Hessians (num_hessian, num_hessian_mirai, the full proposal's numDeriv Hessian, mode_trust_region) and mode-finder numerical gradients (csminwel numgrad; a frozen-selection L-BFGS-B gradient for combined / nelder / cmaes_jade) replay the pruning selection made at the centre: Hessian errors of 3e3-1e7 at selection switches removed, so Sigma_prop / V_mode / log_marglik_laplace change there; loglik unchanged; other likelihoods bit-identical"),
    list("0.9.4.27", "likelihood:cumulant",
         "third / fourth cumulant tensor-Lyapunov solves use doubling when rcond(eigenvectors of hx) < 1e-3 (was 1e-6): nearly repeated non-normal roots were ~3e-6 relative off (now ~1e-15); rbc2shock / rbc move by 3.5e-14 / 3e-12 toward the dense-solve answer; well-conditioned bases bit-identical"),
    list("0.9.4.28", c("likelihood:pskf", "mode:combined", "mode:nelder", "mode:cmaes_jade"),
         "PSKF: run_mode_mirai chains' L-BFGS-B polish gets the frozen-selection gradient (as the serial path since 0.9.4.26) and Step 6's bound-active one-sided curvature is frozen at the centre; parallel PSKF modes / bound-active proposal covariances can change; other likelihoods bit-identical"),
    list("0.9.4.32", c("sampler:nuts", "sampler:smc"),
         "serial NUTS with n_chains > 1 runs all chains (ran one); smc / dsmh refuse a non-monotone or > 1 tempering ladder (ran it as given / dropped values); out-of-range sampler arguments that returned frozen chains or collapsed clouds now error; valid arguments bit-identical"),
    list("0.9.4.36", c("sampler:nuts", "sampler:dime"),
         "parallel (mirai) multi-chain NUTS and DIME pass sampler$extra (max_treedepth, target_accept, aimh_prob, rho, sigma, df) to the parallel sampler; they were silently ignored, so parallel runs with such extras change; extras the parallel path cannot take are refused"),
    list("0.9.4.37", "likelihood:gaussian",
         "standard Kalman filter with missing observations, a0, a user / kappa P0, a post-diffuse hand-off, shock_scale or me_extra runs compiled (was the R loop): loglik moves at round-off (<= ~1e-12 relative), so chains can diverge at ~1e-6 over many draws; complete data with a0 = 0 bit-identical"),
    list("0.9.4.38", c("mode:newrat", "exact_hessian_opt"),
         "run_mode_finding's newrat initial Hessian and at-mode exact Hessian use posterior_hessian(t2_method = auto) (adjoint_solution or hvp_solution instead of loop): sw2007 mode moves ~2e-11, Sigma_prop ~2e-8, exact Hessian ~4e-9 relative"),
    list("0.9.4.40", c("likelihood:gaussian"),
         "Chandrasekhar filter compiled (method = chandrasekhar, and auto above 100 states): loglik moves <= ~1e-12 (~1e-9 near unit roots); static elimination with >= 50 equations applies QR reflectors implicitly: ghx / ghu move <= ~1e-12; Lyapunov doubling compiled bit-identically"),
    list("0.9.4.42", c("grad_eqmap", "likelihood:gaussian"),
         "exact compiled adjoint gradient for missing data with me_extra / shock_scale (was FD-hybrid ~1e-2 off, or the R reference): modes and gradient-sampler chains change (e.g. e5 rfe_filter_tunes mode ~3e-6); missing data alone moves to the reverse-through-the-solve path (~3e-12)"),
    list("0.9.4.51", "simulation",
         "simulate_model() on a DecisionRules2 / DecisionRules3 now simulates at the rule's native order (new linear = FALSE argument; linear = TRUE keeps the first-order path); supplied shocks follow the n_periods + burn_in rows contract and are validated (they raised subscript-out-of-bounds with the default burn_in)"),
    list("0.9.4.51", "cond_forecast",
         "one-period (horizon = 1) anticipated conditional forecasts work (the T-power loop ran 2:H and failed)"),
    list("0.9.4.51", "chain_summaries",
         "chain_diagnostics() on a list of chains aligns parameters by column name (chains were copied by position, so reordered columns mixed parameters) and errors on mismatched, duplicated or partly missing names"),
    list("0.9.4.52", "sampler:rwmh",
         "checkpoint resume (rwmh, rwmh_da): the restart state is saved after the iteration's adaptation and carries the full adapter state (Haario history, acceptance / block windows), so a run interrupted mid-warm-up resumes exactly (it diverged, or failed with adapt_cov); resume re-evaluates the target at the saved position and refuses a changed target / settings; checkpoint format version 2 (older checkpoints are refused)"),
    list("0.9.4.53", "cond_forecast",
         "hard anticipated conditional forecasts build only the conditioned rows of the response stack and draw by a thin QR projection (exact Gaussian conditional, no n_free x n_free matrix): point forecasts are unchanged (<= 1e-10), seeded draw sequences differ from earlier builds"),
    list("0.9.4.54", c("likelihood:gaussian"),
         "estimation closures (make_log_posterior / make_posterior, make_posterior_grad's value, make_loglik_contrib, every runner via the new `singular_obs` argument, default \"reject\") return -Inf when the Kalman filter skips an observation component of ~zero forecast variance but non-negligible innovation (n_dropped_informative > 0: data outside the model's support, formerly a finite and observable-order-dependent loglik, e.g. y = x exactly with y = 100 x: -3.3 vs -18803 by order); consistent exact duplicates and round-off drops are unchanged; singular_obs = \"skip\" restores the Dynare convention. kalman_filter() itself keeps \"skip\" by default and gains singular_obs = \"reject\""),
    list("0.9.4.55", c("sampler:nuts", "sampler:chees", "sampler:dime"),
         "checkpoint resume (nuts, chees, dime): the restart state is saved after the iteration's adaptation (a flush at the last warm-up iteration saved the pre-fix step size) and carries the full warm-up state (dual averaging, window schedule, mass-matrix history, ChEES running mean / log T), so a run interrupted mid-warm-up resumes exactly (nuts refused, chees resumed with frozen / wrong adaptation); resume re-evaluates the target at the saved position(s) (every walker for dime) before touching files and refuses a changed target; dime restores the saved proposal Cholesky"),
    list("0.9.4.58", "sampler:mala",
         "checkpoint resume (mala): the restart state is saved after the iteration's dual-averaging update and end-of-warm-up step-size fix (a flush saved the pre-update eps / eps_bar / H_bar / da_m), so an interrupted run resumes exactly; resume re-evaluates the log density at the saved position and refuses a changed target before any file is touched"),
    list("0.9.4.59", "kalman",
         "hank_loglik_ss(), hank_kalman_loglik() and hank_reiter_kalman_loglik() (and so make_log_posterior_hank(likelihood = \"kalman\"), hank_mixture_kf_loglik() and the mixture joint log-posterior) return -Inf when the filter skips an informative singular observation (one innovation, several observables, me_variance = 0, data the model cannot generate; was a finite value, silently); singular_obs = \"skip\" restores it, and a dynhr_warning_dropped_observations warning is now raised either way"),
    list("0.9.4.64", c("kalman", "kalman_fixed_unknown"),
         "lik_init = \"fixed_unknown\" builds its init (zero variance along the unit roots, Lyapunov on their orthogonal complement -- coordinate dependent) on IRIS's state vector (every non-forward-looking, non-measurement variable, static identities included, plus lags; $diagnostics$init_coordinates) instead of dynhr's states: filtered / predicted states and loglik change wherever the two differ (potential-output model: filtered 4e-2 -> 5e-12 and loglik 0.1 nat -> 1e-12 of IRIS); unchanged where they coincide (toy model). A singular innovation covariance (observed exact identities) runs the sequential form with kalman_tol drops (was loglik -Inf / a kalman_smoother() error)"),
    list("0.9.4.66", c("kalman", "likelihood:gaussian"),
         "kalman_filter() / kf_innovation_diagnostics() / kalman_filter_student_t() read `data` as T x n_obs by the one orientation rule (names decide; an unnamed square sample is refused) instead of guessing n_obs x T from the shape: a correctly oriented sample with T == n_obs was read transposed (2 x 2 nk sample: -6639.26 instead of -1926.66). Only samples with T == n_obs change; every other result is identical (orientation only)"),
    list("0.9.4.67", c("ms_struct", "ms_regime_ss", "obc_filter", "obc_ppf", "obc_pf", "ramsey_obc"),
         "rows = periods in the Markov-switching / OBC / perfect-foresight layer: ms_kim_filter[_struct](), kalman_filter_obc_pkf(), the OBC inversion / PPF filters and make_log_posterior_obc[_pkf|_ppf]() / ppf_reweight_posterior() read `data` as T x n_obs by the one orientation rule (names decide; unnamed square refused) instead of guessing from the shape (a T x n_obs sample with T == n_obs was read transposed); as_obc_regime_path() / d32 read pf_newton_solve()'s regime correctly (it was n_spec x T, read as T x n_constr); ramsey_obc_pf() uses an unnamed T x n_exo shock_path (it was silently replaced by zeros). Every other result is identical (orientation only)"),
    list("0.9.4.68", c("likelihood:pruned", "likelihood:whittle",
                       "likelihood:tpf", "likelihood:sv_rbpf",
                       "likelihood:global_pf", "whittle_lik"),
         "pruned_ss_loglik() / pruned_ss_loglik3() / the pruned, Whittle, TPF, SV-RBPF and global-PF posteriors, posterior_hessian(), dynhr_smc2() and the HANK likelihoods (hank_loglik_aggregate(_ar), hank_loglik_ss, hank_kalman_loglik, hank_loglik_ar(_grad), make_log_posterior_hank, hank_reiter_*) read `data` as T x n_obs by the one orientation rule instead of a shape guess (or, for HANK, no check): likelihood = \"pruned\"/\"pruned3\" read a T == n_obs sample transposed, Whittle a T < n_obs sample, and the HANK likelihoods read any n_obs x T input transposed (n_obs = 1: -15.9 instead of 44.0) -- the latter is now refused. Correctly oriented samples with T != n_obs are unchanged (orientation only)"),
    list("0.9.4.73", c("moments_irfs", "posterior_outputs", "girf", "obc_pwl", "obc_mcp", "rfe_options"),
         "IRFs at orders 3-5 and the OBC / OccBin / MCP IRFs scale the impulse by the lower Cholesky of Sigma_e (they used the diagonal stderr, ignoring corr and dr$Sigma_e); compute_moments_order2() and the pruned state spaces honour a dr$Sigma_e override; compute_irfs_obc() defaults to occbin with two or more constraints and its mcp path no longer re-solves at `params`; parallel RWMH now honours scale / target_rate / adapt_every. Diagonal-Sigma_e, single-constraint and serial results are unchanged"),
    list("0.9.4.75", c("whittle_lik", "likelihood:whittle", "sampler:rwmh", "sampler:dime", "moments_irfs", "simulation", "girf", "posterior_outputs", "diagnostics", "obc_mcp", "rfe_options"),
         "the multivariate Whittle likelihood used a conjugated periodogram and a cosine-only debiased expectation (O(T) off the exact loglik with two or more observables); post-solve functions resolve Sigma_e as params > dr$Sigma_e > model everywhere (moments, variance decompositions, HP moments, GIRF, cumulants, welfare, simulators, D13 / D15 used to ignore dr$Sigma_e or let it beat params); RWMH defaults are scale 2.38 / sqrt(d), adapt every 100 on the serial and parallel paths (were 0.5 / 100 and 1.5 / 200); compute_irfs_mcp() solves on a longer internal horizon; parallel DIME scores its initial ensemble with the workers' target"),
    list("0.9.4.76", c("perturbation_ho", "likelihood:pruned", "likelihood:tpf", "likelihood:cumulant", "simulation", "moments_irfs", "girf", "diagnostics"),
         "order-3 consumers (simulate_model_order3, the pruned order-3 state space / moments / Kalman loglik, the order-3 TPF, nonlinear historical and variance decompositions, and order-2 functions handed an order-3 rule) contracted ghxu / ghxxu / ghxuu in the order-2 layout although order-3 rules store Dynare's layout: wrong with at least two states and two shocks; order-4/5 rules gain the missing current-shock risk blocks and corrected ghss2 / ghxss2; IRFs at orders 3-5 are the shocked-minus-baseline pruned path with all risk terms"),
    list("0.9.4.77", c("likelihood:sv_rbpf", "perturbation_ho", "simulation", "moments_irfs", "obc_pwl", "sampler:dime", "sampler:rwmh", "sampler:nuts"),
         "the SV RB-PF started every particle from the baseline-Sigma_e covariance (ignoring the SV level and vol-of-vol; every SV loglik changes); order-3 policies of skew-declared models now carry ghs3 from the model; orders 4-5 refuse non-Gaussian shocks; the Boehl single_spell fast path found the wrong spell length on non-monotone cases; parallel RWMH/NUTS checkpoint resume re-runs chains lost before their first flush; parallel DIME aborts on daemon errors"),
    list("0.9.4.78", c("likelihood:pskf", "simulation", "perturbation_ho", "whittle_lik", "likelihood:whittle", "sampler:nuts", "sampler:hmc", "sampler:mala", "sampler:chees"),
         "Sigma_e (stderr / corr) of skewed shocks is now the TRUE covariance in the simulators, the order-1/2 PSKF and SVAR-ICA (it was read as the skew-normal scale: variance 0.49x at alpha = 2), which re-parameterises every skewed PSKF estimate; the Whittle likelihood defaults to debias = FALSE (the debiased posterior is 1.9-2.8x too narrow on rbc2shock); Whittle sampler gradients now use the same debias setting as the posterior"),
    list("0.9.4.79", c("likelihood:sv_rbpf", "diagnostics"),
         "the SV RB-PF pre-sample burn-in now lengthens with the stationary variance of the log-volatility (the 0.9.4.77 length left the loglik high when sigma_eta^2 / (1 - rho^2) is large: +0.2 nats at 18; SV logliks move slightly everywhere); sbc_uniformity_test()'s verdict is now family-wise over every statistic (the fixed-threshold rule is kept as verdict_unadjusted); dynhr_sbc() simulates from the stationary state law, so SBC datasets differ for a given seed"),
    list("0.9.4.80", "child_seeds",
         "per-chain, per-replication and per-task seeds are independent children of the seed instead of seed + k (streams from consecutive Mersenne-Twister seeds are dependent in their first draws): for a given seed, RWMH / PMMH / NUTS runs with two or more chains, parallel SMC / SMC2 / DIME, the SBC harnesses, ppf_reweight_posterior(), the estimation passport, mdd_calibration() and the TPF preflight draw different numbers from the same distribution; single-chain runs are unchanged; mdd_calibration() no longer repeats seeds across estimators beyond 100 replications; the parallel SMC stage-0 evaluation is seeded"),
    list("0.9.4.83", "diagnostics",
         "sbc_uniformity_test() scales the mean-rank z by the discrete-uniform variance (L + 2) / (12 L) instead of 1 / 12, so |mean_rank_z| is smaller by sqrt(L / (L + 2)) (verdicts can move near a threshold, most at small L); profile_ci() no longer takes the optimizer's non-finite-objective penalty as a profile value (such grid points are -Inf, an all-undefined grid is an error) and n_seeds_tried counts every screened draw"),
    list("0.9.4.84", "likelihood:tpf",
         "the TPF closure draws mutation noise on demand unless capture_U = TRUE (rwmh_cpm), so for a given seed every non-CPM TPF loglik is a different draw from the same estimator; CPM (rwmh_cpm) results are unchanged where it ran (it failed with n_mh > 0 before)"),
    ## ---- 0.9.4.85 - 0.9.4.87: the 16 high-severity findings -------------------
    list("0.9.4.85", "diagnostics",
         "forecast_backtest() matches a named me_variance by name, and data and forecast columns with duplicate labels are refused rather than read by position"),
    list("0.9.4.86", c("smc", "chain_summaries"),
         "smc_model_tempered() keeps the first posterior's weights, summary() weights an SMC cloud, and an adaptive stage of zero length no longer repeats"),
    list("0.9.4.86", c("likelihood:tpf", "sampler:pmmh"),
         "a tempered particle filter period that does not reach phi = 1 is not scored, and correlated pseudo-marginal chains start from a likelihood their replays reproduce"),
    list("0.9.4.87", c("kalman_kappa", "student_t", "ms_struct"),
         "lik_init = \"kappa\" puts the diffuse variance on the unit-root subspace and the stationary covariance on its complement, so the likelihood no longer depends on the order of `var` (it went on states picked by eigenvalue position; Gaussian, Student-t and Markov-switching filters)"),
    list("0.9.4.87", "kalman_diffuse",
         "the exact diffuse initialisation reorders whole Schur blocks, so the likelihood no longer depends on the order of `var` when complex roots precede the unit root (0.25 nats on one model)"),
    list("0.9.4.87", "likelihood:cumulant",
         "declared shock skewness enters the third-cumulant target (it was ignored), and moments not implemented for skewed shocks are refused"),
    list("0.9.4.87", "mode:newrat",
         "newrat checks first-order optimality before it reports a mode and restarts from inside the bounds (it could stop on a prior bound 23 log points below the optimum with convergence 0)"),
    list("0.9.4.87", c("diagnostics", "chain_summaries"),
         "weighted SMC clouds are resampled before the posterior predictive check, the parent / child comparison and the plots, and get an importance-weight ESS instead of R-hat; marginal_likelihoods() puts every row on the prior renormalised to its bounds"),
    list("0.9.4.87", c("moments_irfs", "simulation", "cond_forecast"),
         "parameters assigned in steady_state_model reach stoch_simul(), dm_solve(), forecast_backtest(), bayesian_conditional_forecast() and solve_perturbation() with a missing or numeric steady state (the calibrated placeholder was used)"),
    list("0.9.4.87", "moments_irfs",
         "method_of_moments() adds measurement error to simulated moments, matches a named me_variance by name, uses declared shock skewness and enforces lower / upper; var_irf() returns the impact responses at horizon 1"),
    list("0.9.4.87", "girf",
         "a named initial_state is matched by name (it was read by position)"),
    list("0.9.4.87", "discretion",
         "discretionary_policy() drops the identified policy equation (a structural equation could be dropped when the rule's coefficients were large)"),
    list("0.9.4.87", c("planner_discount", "osr", "ramsey_obc"),
         "welfare comparisons use one discount factor on both sides, with no 0.99 or steady-state fallback, and ramsey_obc_welfare_cost() includes the continuation value"),
    ## ---- 0.9.4.88: the 30 high-severity findings -------------------
    list("0.9.4.88", c("kalman_diffuse", "grad_init", "likelihood:student_t", "ms_struct", "likelihood:pskf", "likelihood:tpf", "likelihood:cumulant", "moments_irfs"),
         "a unit root the shocks drive that rounding puts just below one (within 1e-10) counts as a unit root in solve_lyapunov(), so lik_init = \"auto\" takes the diffuse start at every such draw instead of a stationary variance near 1e15 (likelihood 18-19 nats too low at scattered draws, gradient off by 1e6); I(3) and higher models are initialised correctly"),
    list("0.9.4.88", c("ms_struct", "likelihood:tpf", "obc_ppf", "rfe_options"),
         "ms_spec, ms_struct_spec, tpf_options, obc_options and obc_filter of an estimation spec reach the target (they were stored and ignored); options the chosen likelihood does not read are refused"),
    list("0.9.4.88", "likelihood:tpf",
         "the mutation step (n_mh > 0) is fitted to the particle cloud and runs at every tempering stage; it used the shock prior at every other stage and lost up to thousands of log points on outliers"),
    list("0.9.4.88", "ms_struct",
         "structural Markov switching uses each regime's own shock covariance in the filter, smoother, IRFs and posterior (one common covariance was used)"),
    list("0.9.4.88", c("whittle_lik", "whittle_grad", "likelihood:whittle"),
         "a stochastically singular system or a unit root is -Inf under the Whittle likelihood (an eigenvalue clamp gave a large finite value)"),
    list("0.9.4.88", c("perturbation_ho", "mod_parser", "likelihood:pruned", "likelihood:cumulant"),
         "a long lead or a led shock inside a nonlinear term is lifted as a whole expression (AUX_NL_LEAD_*), so orders >= 2 keep its risk correction (fs2000: ghss had the wrong sign); order-1 rules are unchanged"),
    list("0.9.4.88", c("perturbation_ho", "moments_irfs"),
         "Sigma_e = is matched to the shocks by name, and loglinear = TRUE returns the rule of the model in logs at orders 1 to 3 (units were mixed beyond order 1, and solve_model() dropped it); dr$ys is then in logs"),
    list("0.9.4.88", "simulation",
         "simulate_model_order2() and simulate_model_order3() match shocks and init_state by name (they were read by position)"),
    list("0.9.4.88", c("mod_parser", "perfect_foresight", "obc_pf"),
         "perfect-foresight solvers use the .mod file's deterministic shocks and initval / endval exogenous levels when no path is given (they were ignored), initval / endval / histval / estimated_params entries are read across lines and from repeated blocks (they could be dropped), and path names are matched"),
    list("0.9.4.88", "perfect_foresight",
         "dynamic_path_perturbation() solves the lead of a variable that also has a lag from the state rule (it used the steady state)"),
    list("0.9.4.88", "proposal_hessian",
         "fd_safe_hessian() differences away from a lower bound (it stepped across it) and refuses entries it cannot compute instead of returning 0"),
    list("0.9.4.88", c("ramsey_foc", "planner_discount", "osr", "discretion"),
         "lags and leads in the planner objective are dated in the Ramsey conditions, multipliers, welfare and osr() (a lag was read as the current value); discretionary_policy(), ramsey_nn1() and conditional_welfare() with an initial state refuse them"),
    list("0.9.4.88", c("opp", "cond_forecast"),
         "optimal policy perturbation inputs, cooperative Nash weights, regime transition matrices and conditional_forecast(Q = ) are matched by name; a plan that mixes hard and soft conditions keeps the soft ones soft"),
    list("0.9.4.88", c("global_solution", "likelihood:global_pf"),
         "solve_global(), its simulator, accuracy checks and particle filter use the shock correlations (they were ignored)"),
    list("0.9.4.88", "hank_panel",
         "household-panel likelihoods that observe assets use the right asset-grid labels, and hank_mixture_laplace() returns NA at a mode on a support bound (it reported a standard deviation near zero)"),
    list("0.9.4.88", "diagnostics",
         "D20 / D26 use covariances between observables, D1 / D3 / D4 / D20 / D22 / D30 use the observables' autocovariances after estimation, D13 / D23 / D25 / D32 / D33 read the caller's params, and the passport, robust_confidence_set() and prior-sensitivity verdicts no longer report untested, unresolved or prior-determined parameters as identified"),
    list("0.9.4.88", c("chain_summaries", "diagnostics", "sampler:dime"),
         "DIME draws are split into one chain per walker before ESS and R-hat (they were read as one chain, which overstated ESS several times)"),
    ## ---- 0.9.4.89: open medium and low findings, and new ones ------
    list("0.9.4.89", c("mod_parser", "prior_corr_skew", "hetero_shocks"),
         "the .mod reader: a macro loop shares the scope it stands in (an accumulator defined outside kept its first value), a negative number raised to a power keeps its sign, helper constants in shock variances are re-evaluated at every draw, comment marks inside strings are text, and MATLAB statements no longer overwrite parameters"),
    list("0.9.4.89", c("mode:csminwel", "mode:newrat"),
         "mode searches use scaled coordinates and check that the result is an optimum, restarting when it is not (they could stop early when parameters differ greatly in size, or on a prior bound)"),
    list("0.9.4.89", c("sampler:nuts", "sampler:hmc", "sampler:chees"),
         "the missing one of M_inv and chol_M is computed from the other (a single supplied metric sampled the wrong distribution)"),
    list("0.9.4.89", "moments_irfs",
         "match_irfs() matches shocks, parameters, targets and bounds by name and solves at the steady_state_model parameters; var_irf_bootstrap() matches data columns by name"),
    list("0.9.4.89", "chain_summaries",
         "the printed THAMES evidence uses the prior renormalised to its bounds, as every other evidence figure does"),
    list("0.9.4.89", "diagnostics",
         "D5, D20, D27, D28, D31, D32, D34, D38, diag_data(), score_forecast() and the estimation passport: named inputs are matched by name, the identification exemption for shock parameters comes from the model, steady_state_model parameters are used, and verdict counts are right"),
    list("0.9.4.89", "girf",
         "GIRFs keep the correlations of a singular shock covariance (perfectly correlated shocks were treated as independent)"),
    list("0.9.4.89", "solve_units",
         "a badly scaled model is solved in balanced units and its rule refined (relative errors up to 1e-6, and a false Blanchard-Kahn violation at a ratio of 1e10)"),
    list("0.9.4.89", "discretion",
         "discretionary_policy() includes loss terms that multiply an instrument by another variable (they were dropped)"),
    list("0.9.4.89", c("ramsey_foc", "opp"),
         "nash_ramsey_openloop() solves the joint first-order conditions of all players (each player had a separate planner problem) and ramsey_nn1() solves the Ramsey conditions (it returned the rule of the model)"),
    list("0.9.4.89", "ramsey_obc",
         "ramsey_obc_pwlinear() and ramsey_obc_pf() pair a bound with the planner condition for the bounded variable (a structural equation was dropped while the bound was binding)"),
    list("0.9.4.89", c("planner_discount", "osr"),
         "welfare is evaluated at the solved Ramsey steady state and at the steady_state_model parameters, conditional_welfare() includes the expected effect of future shocks, and parameters computed from the policy instrument are taken at its Ramsey value"),
    list("0.9.4.89", c("moments_irfs", "obs_trends", "simulation"),
         "shock variances and observation trends read the parameters steady_state_model computes in every function that takes params (kalman_filter(), kalman_smoother(), compute_irfs(), compute_moments() used the placeholder)"),
    list("0.9.4.89", c("sampler:nuts", "sampler:hmc", "sampler:mala", "sampler:chees"),
         "the sampler-stage gradient has the posterior's own cumulant orders, weights and pruned order (it had the defaults), and per-observable measurement errors keep the exact gradient"),
    list("0.9.4.89", c("grad_init", "kalman_diffuse"),
         "exact-diffuse gradients of models with a unit root and complex roots"),
    list("0.9.4.89", c("exact_hessian_opt", "proposal_hessian"),
         "the exact Hessian includes the curvature of estimated shock correlations and of steady_state_model parameters"),
    list("0.9.4.89", "girf",
         "compute_girf() and stochastic_steady_state() use the full rule at orders 3 to 5 (they used its order-2 part) and the third moments of skewed shocks"),
    list("0.9.4.89", "cond_forecast",
         "bayesian_conditional_forecast() applies drawn shock standard deviations and correlations"),
    list("0.9.4.89", c("ms_struct", "ms_regime_ss"),
         "the stability test for three or more regimes"),
    list("0.9.4.89", c("obc_mcp", "obc_pf", "perfect_foresight", "global_solution"),
         "convergence tests of the nonlinear path solvers do not depend on the model's units; solve_global() uses the declared shock variances and steady_state_model parameters; dynamic_path_perturbation() averages over future shocks"),
    list("0.9.4.89", c("mod_parser", "shock_default_var"),
         "a shock assigned in steady_state_model keeps its variance (it was set to the assigned value, usually zero), and solve_steady(exo_init=) matches shock names"),
    list("0.9.4.89", "sampler:nuts",
         "metric = \"warmup_dense\" shrinks the correlation matrix instead of the covariance matrix, and parameters of spread below 1e-6 no longer stop the adaptation"),
    list("0.9.4.89", c("sampler:hmc", "sampler:chees"),
         "the mass matrix is adapted in the expanding warm-up windows of NUTS (one update at 70% of warm-up left badly scaled posteriors unexplored)"),
    list("0.9.4.89", "kalman",
         "the structured Kalman filter and the stationary starting covariance are accurate for models whose variables differ by many orders of magnitude, and the filters no longer settle on a steady state too early"),
    list("0.9.4.89", c("kalman", "cond_forecast"),
         "kalman_smoother() and conditional_forecast() use model$obs_aggregation, which they ignored"),
    list("0.9.4.89", c("obs_trends", "diagnostics"),
         "forecast_backtest() adds observation trends and balanced growth to its forecasts"),
    list("0.9.4.89", c("obc_mcp", "obc_pwl", "obc_filter", "obc_ppf"),
         "constraint bounds written with parameters follow the parameters (they stayed at the calibration); a shock in the last period of a path is not repeated after it; complementarity responses are deviations from the steady state; shock leads enter the paths; piecewise-linear paths treat later shocks as surprises; simulate_sep() draws future shocks with the model's covariance"),
    list("0.9.4.89", "hank_panel",
         "named me_variance is matched by name, aggregate risk scales productivity by the steady state's Z, contamination directions are no longer zero, hank_mixture_laplace() checks that its mode is stationary, hank_mpc() is 1 at the borrowing constraint, the reweighting basis is a function of wealth only, and hank_calibrate_weights() matches named totals"))
  data.frame(
    version     = vapply(rows, `[[`, "", 1L),
    components  = I(lapply(rows, `[[`, 2L)),
    description = vapply(rows, `[[`, "", 3L),
    stringsAsFactors = FALSE)
})

## A version string as a package_version, or NULL when it is not one.
.dynhr_as_version <- function(v) {
  if (inherits(v, "numeric_version")) return(v)
  if (!is.character(v) || length(v) != 1L || is.na(v)) return(NULL)
  pv <- package_version(v, strict = FALSE)
  if (is.na(pv)) NULL else pv
}

## Registered result changes between two dynhr versions that touch the
## `components` a run uses (tags from .est_component_tags(); NULL = unknown,
## every change counts). A change belongs to the interval when it shipped
## after the older version and no later than the newer one -- in either
## direction: going back across a fix changes results as much as going
## forward. An unreadable older version counts every change up to the newer
## one. Returns one line per change, "<version> [<tags hit>] <description>",
## oldest first; character(0) when none. `registry`: a table shaped like
## .dynhr_result_changes (tests pass synthetic ones).
.dynhr_result_changes_between <- function(v_old, v_new, components,
                                          registry = .dynhr_result_changes) {
  a <- .dynhr_as_version(as.character(v_old %||% NA_character_))
  b <- .dynhr_as_version(as.character(v_new %||% NA_character_))
  if (is.null(b)) return(character(0))
  if (!is.null(a) && a == b) return(character(0))
  reg <- registry
  if (!nrow(reg)) return(character(0))
  rv  <- package_version(reg$version)
  lo  <- if (is.null(a)) NULL else if (a < b) a else b
  hi  <- if (is.null(a) || a < b) b else a
  inside <- rv <= hi & (if (is.null(lo)) TRUE else rv > lo)
  hit <- lapply(reg$components, function(tg)
    if (is.null(components)) tg else intersect(tg, components))
  keep <- which(inside & lengths(hit) > 0L)
  keep <- keep[order(rv[keep])]
  vapply(keep, function(i)
    sprintf("%s [%s] %s", reg$version[[i]], paste(hit[[i]], collapse = ", "),
            reg$description[[i]]), character(1))
}

# ---------------------------------------------------------------------------
# The component tags a spec uses
# ---------------------------------------------------------------------------

## Mode methods whose serial stage uses the analytic posterior gradient, and
## the likelihoods make_posterior_grad() serves there (run-mode-finding.R).
.est_grad_mode_methods <- c("combined", "nelder", "cmaes_jade", "newrat",
                            "cmaes_newrat")
.est_grad_likelihoods  <- c("gaussian", "cumulant", "whittle")

## The component tags an estimation spec uses. Target tags (model, priors,
## data, likelihood) are always included; `stages` adds those of the mode
## stage, the sampler stage and the outputs. A checkpoint resume passes
## "sampler" only (the continued chain runs no mode stage; its target is
## covered by the target tags); dynhr_rerun() and dynhr_verify() pass all.
.est_component_tags <- function(spec, stages = c("mode", "sampler", "outputs")) {
  lik <- spec$likelihood
  mod <- spec$model$mod
  sl  <- .spec_sampler_list(spec$sampler)
  obc_on <- .spec_obc_active(spec)
  eff <- if (obc_on) lik$obc_filter else lik$type
  pw_or_sp <- !isTRUE(all.equal(lik$power_posterior, 1)) ||
    !is.null(lik$system_priors)
  ep <- mod$estimated_params
  prior_col <- if (is.data.frame(ep)) as.character(ep$prior) else character(0)
  shocks_listed <- mod$shocks$variances$name
  eq_txt <- unlist(lapply(mod$equations, `[[`, "text"), use.names = FALSE)
  po <- mod$planner_objective
  ramsey_model <- is.list(po) && length(po$text) == 1L && !is.na(po$text) &&
    nzchar(po$text)
  hs <- mod$heteroskedastic_shocks$scales
  me_pos <- any(lik$me_variance > 0)
  data_na <- if (is.null(spec$data$value)) NA else anyNA(spec$data$value)

  tg <- c(
    paste0("likelihood:", eff),
    if (obc_on) c(paste0("obc:", lik$obc_filter), "obc_pwl",
                  if (identical(lik$obc_filter, "pkf")) "obc_filter" else "obc_ppf"),
    if (.spec_has_mcp(mod)) "obc_mcp",
    "prior_rules", "bk_rank", "ghu_solve",
    if (any(grepl("uniform", prior_col, fixed = TRUE))) "prior_uniform",
    if (is.data.frame(ep) && any(ep$type %in% c("stderr", "var"))) "prior_stderr",
    if (is.data.frame(ep) && any(ep$type %in% c("corr", "skew"))) "prior_corr_skew",
    if (length(setdiff(mod$varexo_names, shocks_listed))) "shock_default_var",
    if (any(grepl("normcdf|normpdf|erf|steady_state\\(", eq_txt))) "deriv_special",
    if (!is.null(mod$observation_trends)) "obs_trends",
    if ((is.data.frame(hs) && nrow(hs) > 0L) || !is.null(lik$heteroskedastic_shocks) ||
        !is.null(lik$plan)) "hetero_shocks",
    if (eff %in% c("pruned", "tpf", "global_pf") ||
        isTRUE(spec$model$max_order > 1L)) "perturbation_ho",
    if (isTRUE(mod$model_options$linear)) "ss_linear",
    if (identical(eff, "gaussian")) c("kalman", "kalman_singular_F",
      if (isTRUE(lik$lik_init %in% c("auto", "diffuse"))) "kalman_diffuse",
      if (identical(lik$lik_init, "kappa")) "kalman_kappa",
      if (identical(lik$lik_init, "fixed_unknown")) "kalman_fixed_unknown"),
    if (identical(eff, "gaussian") && me_pos && !isFALSE(data_na)) "dare_missing",
    if (identical(eff, "whittle")) "whittle_lik",
    if (identical(eff, "student_t")) "student_t",
    if (identical(eff, "pskf")) c("pskf_order1", "pskf_mean", "pskf_cdf"),
    if (!is.null(lik$ms_struct_spec)) c("ms_struct", "ms_regime_ss"),
    if (ramsey_model) c("ramsey_mult", "ramsey_foc", "planner_discount"))

  ## the analytic-gradient tags of one gradient use with `grad_method`
  grad_tags <- function(grad_method)
    c("grad_intercept", "grad_init", if (pw_or_sp) "grad_power",
      if (!identical(grad_method, "hybrid")) "grad_eqmap",
      if (identical(eff, "whittle")) "whittle_grad")
  full_form <- identical(.est_form(spec), "full")

  if ("mode" %in% stages) {
    md <- spec$mode
    tg <- c(tg, paste0("mode:", md$method))
    if (!obc_on && md$method %in% .est_grad_mode_methods &&
        lik$type %in% .est_grad_likelihoods &&
        !isFALSE(md$options$use_analytic_grad))
      tg <- c(tg, grad_tags(.dynhr_option_registry[["grad_method"]]$default))
    if (isTRUE(md$exact_hessian)) tg <- c(tg, "exact_hessian_opt")
    tg <- c(tg, "proposal_bounds", "proposal_hessian")
    if (full_form && (!isTRUE(md$transform_params) || isTRUE(md$exact_hessian) ||
                      !identical(md$proposal_cov, "diagonal")))
      tg <- c(tg, "rfe_options")
  }
  if ("sampler" %in% stages && length(sl)) {
    ms <- vapply(sl, `[[`, "", "method")
    tg <- c(tg, paste0("sampler:", ms))
    if (any(ms %in% c("nuts", "hmc", "chees"))) tg <- c(tg, "nuts_mass")
    if ("hmc" %in% ms) tg <- c(tg, "hmc_jitter")
    if ("chees" %in% ms) tg <- c(tg, "chees_mass")
    if ("dsmh" %in% ms) tg <- c(tg, "dsmh_streams")
    if ("smc" %in% ms) tg <- c(tg, "smc")
    if (anyDuplicated(ms)) tg <- c(tg, "sampler_repeat")
    grad_ok <- !obc_on && .ctx_allows_analytic_gradient(
      list(gradient_policy = lik$gradient_policy, likelihood = lik$type,
           me_variance = lik$me_variance))
    for (s in sl) {
      if (grad_ok && isTRUE(s$analytic_grad))
        tg <- c(tg, grad_tags(s$grad_method %||% "auto"))
      if (full_form && (isFALSE(s$transform_params) || isTRUE(s$adapt_cov) ||
                        isTRUE((s$n_blocks %||% 1L) != 1L)))
        tg <- c(tg, "rfe_options")
    }
    seed <- spec$compute$seed
    if (isTRUE(spec$compute$parallel) && !is.null(seed) && !identical(as.integer(seed), 42L) &&
        any(ms %in% c("rwmh", "pmmh", "nuts", "smc", "dime")))
      tg <- c(tg, "parallel_seed")
    ## per-chain / per-task seeds are children of the seed since 0.9.4.80
    multi <- vapply(sl, function(s) s$method %in% c("rwmh", "pmmh", "nuts") &&
                      isTRUE(s$n_chains > 1L), logical(1))
    if (any(multi) || (isTRUE(spec$compute$parallel) && any(ms %in% c("smc", "dime"))))
      tg <- c(tg, "child_seeds")
  }
  if ("outputs" %in% stages) {
    out <- spec$outputs
    ## the chains' ESS / R-hat / THAMES summaries are computed after sampling
    ## from all draws, so they belong to the outputs: a checkpoint resume
    ## ("sampler" only) is not refused over them
    if (length(sl)) tg <- c(tg, "chain_summaries")
    if (isTRUE(out$stoch_simul)) tg <- c(tg, "posterior_outputs")
    if (isTRUE(out$diagnostics)) tg <- c(tg, "diagnostics")
    if (isTRUE(out$ramsey)) tg <- c(tg, "ramsey_mult", "ramsey_foc", "planner_discount")
  }
  unique(tg)
}
