# Tokenised glmnet backend

`Learner_hal(..., backend = "tokglmnet")` fits an L1-penalised Poisson HAL
model without constructing a dense or sparse HAL design matrix. The backend
uses the same numerical cutpoints, categorical indicators, interaction order,
knot caps, empty-column filtering, column ordering, and node-main-effect
penalties as the existing `glmnet` backend.

The specialised solver retains Poisson offsets, observation weights,
coefficient-specific penalty factors, intercept control, warm starts, IRLS,
cyclic coordinate descent, active-set optimisation, sequential strong rules,
full KKT checks, glmnet-style penalty/weight normalisation, automatic geometric
lambda paths, and glmnet's default explained-deviance path stopping. It omits
other response families, generic matrix interfaces, elastic-net mixing below
one, coefficient bounds, standardisation, and cross-validation.

Supported low-level arguments are `weights`, `alpha = 1`, `lambda`, `nlambda`,
`lambda.min.ratio`, `penalty.factor`, `intercept`, `standardize = FALSE`,
`thresh`, and `maxit`. Requests for `standardize = TRUE`, `alpha != 1`, or
`cross_validation = TRUE` are rejected explicitly.

The implementation borrows the path/IRLS/WLS structure of glmnet's
`glmnetpp` Poisson solver, simplified for binary HAL columns. Source headers
retain attribution. The adaptation is distributed under this package's
GPL (>= 2) licence and glmnet's GPL-2 licence terms.

In the bundled deterministic validation, supplied-path linear predictors differ
from glmnet by at most `6.8e-5`, maximum KKT violations are below `9e-10`, and
the automatic `lambda_max` differs relatively by about `1.0e-5`. On the
end-to-end competing-risks example, cumulative-incidence predictions differ by
at most `4.93e-5` and Brier scores agree to about `1e-6`. Individual hazards or
coefficients can differ more when redundant HAL columns admit multiple nearly
equivalent coefficient allocations.

The included smoke benchmark shows the intended memory trade-off rather than a
universal speed-up: at 2,000 rows, 10 covariates, and 1,582 bases, the sparse
matrix occupied about 16.4 MB versus about 2.35 MB for the R tokens plus native
index. Token prediction allocated less memory and was modestly faster, while
the current token optimiser was substantially slower than glmnet. Further
coordinate-kernel optimisation remains future work.

Use `inst/validation/validate_tokglmnet.R` for low-level numerical comparisons,
`inst/validation/validate_tokglmnet_learner.R` for hazards, cumulative incidence,
and Brier scores, and `benchmark/benchmark-tokglmnet.R` for construction,
optimisation, prediction, total-runtime, and memory benchmarks.
