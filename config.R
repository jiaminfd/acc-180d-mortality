options(rf.cores = 1L, stringsAsFactors = FALSE)
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
invisible(Sys.setlocale("LC_COLLATE", "C"))

raw_path <- file.path("data_raw", "ACC_index_SEER17_2000_2023_formatted.csv")
dest <- function(file) file.path("results", chartr("_", "-", file))
csv <- function(x, name) {
  write.csv(x, dest(paste0(name, ".csv")), row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}

load_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the following R packages: ", paste(missing, collapse = ", "))
}
logistic_packages <- c("detectseparation", "lpSolveAPI", "brglm2")
model_packages <- c(logistic_packages, "glmnet", "survival", "randomForestSRC", "xgboost")

master_seed <- 180042L
B <- 2000L
seed <- 180043L
shap_seeds <- 180044:180048
seed_for <- function(o, i, g, j = 0L) as.integer(721 + 10000 * o + 100 * i + 10 * g + j)

organs <- c("bone", "brain", "liver", "lung")
fields <- c(age = "Age recode with single ages and 85+", sex = "Sex (no total)",
  marital = "Marital status at diagnosis", size = "Tumor Size Over Time Recode (1988+)",
  stage = "Combined Summary Stage with Expanded Regional Codes (2004+)",
  setNames(paste0("SEER Combined Mets at DX-", organs, " (2010+)"), organs))
levels_fixed <- list(sex = c("Female", "Male", "Unknown"),
  marital = c("Married", "Single", "Divorced", "Widowed", "Separated", "Partner", "Unknown"),
  stage = c("Localized", "Regional", "Distant", "Unknown"),
  bone = c("No", "Yes", "Unknown"), brain = c("No", "Yes", "Unknown"),
  liver = c("No", "Yes", "Unknown"), lung = c("No", "Yes", "Unknown"))
normalize_cat <- function(x, allowed) {
  x <- as.character(x)
  x[!x %in% allowed] <- "Unknown"
  x
}

parse_integer <- function(x) {
  ok <- !is.na(x) & grepl('^[0-9]+$', x)
  z <- rep(NA_real_, length(x))
  z[ok] <- as.numeric(x[ok])
  z
}

classify_cause <- function(vital, cause, other) {
  z <- rep('contradiction', length(vital))
  a <- cause == 'Alive or dead of other cause'
  b <- cause == 'Dead (attributable to this cancer dx)'
  u <- cause == 'Dead (missing/unknown COD)'
  oa <- other == 'Alive or dead due to cancer'
  ob <- other == 'Dead (attributable to causes other than this cancer dx)'
  ou <- other == 'Dead (missing/unknown COD)'
  z[vital == 'Alive' & a & oa] <- 'alive'
  z[vital == 'Dead' & b & oa] <- 'acc'
  z[vital == 'Dead' & a & ob] <- 'other'
  z[vital == 'Dead' & u & ou] <- 'unknown'
  z
}

make_endpoint <- function(days, cause, horizon = 180L) {
  valid <- is.finite(days) & days >= 0 & days == floor(days)
  unknown_early <- valid & days <= horizon & cause == 'unknown'
  contradiction <- cause == 'contradiction'
  eligible <- valid & !unknown_early & !contradiction
  time <- rep(NA_real_, length(days))
  status <- rep(NA_integer_, length(days))
  time[eligible] <- pmin(days[eligible], horizon)
  status[eligible] <- 0L
  status[eligible & days <= horizon & cause == 'acc'] <- 1L
  status[eligible & days <= horizon & cause == 'other'] <- 2L
  early <- eligible & cause == 'alive' & days < horizon
  y <- rep(NA_integer_, length(days))
  known <- eligible & !early
  y[known] <- as.integer(status[known] == 1L)
  data.frame(time_days = time, status = status, early_censored = early, y180 = y,
    eligible = eligible, invalid_days = !valid, unknown_cause_early = unknown_early,
    contradiction = contradiction)
}

map_size <- function(x) {
  v <- parse_integer(x)
  measured <- !is.na(v) & v >= 1 & v <= 300
  z <- rep(NA_real_, length(x))
  z[measured] <- v[measured]
  reason <- rep('Unrecognized', length(x))
  reason[measured] <- 'Recorded_mm'
  reason[x == '000 (no evidence of primary tumor)' | (!is.na(v) & v == 0)] <- 'No_primary_tumor_evidence'
  reason[x == '990 (microscopic focus)' | (!is.na(v) & v == 990)] <- 'Microscopic_focus'
  reason[x == 'Unknown or size unreasonable (includes any tumor sizes 401-989)' | (!is.na(v) & v == 999)] <-
    'Unknown_or_unreasonable'
  reason[x %in% c('', 'Blank(s)')] <- 'Blank'
  data.frame(tumor_size_mm = z, tumor_size_missing = is.na(z), tumor_size_status = reason)
}

rcs_terms <- function(x, knots) {
  if (length(knots) != 3L) return(matrix(x, ncol = 1, dimnames = list(NULL, 'linear')))
  a <- knots[1]
  b <- knots[2]
  c <- knots[3]
  nonlin <- (pmax(x - a, 0)^3 - (c - a) / (c - b) * pmax(x - b, 0)^3 + (b - a) / (c - b) * pmax(x - c,
    0)^3) / (c - a)^2
  cbind(linear = x, nonlinear = nonlin)
}

assert_probability <- function(p, n = NULL) {
  if (!is.numeric(p) || (!is.null(n) && length(p) != n) || any(!is.finite(p)) || any(p < 0 |
    p > 1)) stop('Invalid probability; no clipping is permitted')
  as.numeric(p)
}

protected_logit <- function(p, epsilon = 1e-6) {
  p <- assert_probability(p)
  # Bound the logit input only.
  qlogis(ifelse(p < epsilon, epsilon, ifelse(p > 1 - epsilon, 1 - epsilon, p)))
}

# Detect separation on the support, then estimate with normalized weights.
safe_logit <- function(x, y, w, offset = rep(0, length(y)), benchmark = FALSE) {
  stopifnot(is.matrix(x), nrow(x) == length(y), length(y) == length(w), length(y) == length(offset),
    all(is.finite(w)), all(w >= 0))
  use <- !is.na(y) & w > 0
  x <- x[use,, drop = FALSE]
  y <- y[use]
  w <- w[use] / mean(w[use])
  offset <- offset[use]
  stopifnot(length(y) > 0, all(y %in% 0:1), all(is.finite(x)), all(is.finite(offset)),
    all(is.finite(w)), all(w > 0), qr(x)$rank == ncol(x))
  # Primal LP status (bounded vs unbounded), never coefficient magnitude.
  ds <- detectseparation::detect_separation(x, y, family = binomial(), singular.ok = FALSE,
    control = list(implementation = "lpSolveAPI", linear_program = "primal",
    purpose = "test", separation_type = TRUE))
  stopifnot(isTRUE(ds$outcome) || isFALSE(ds$outcome))
  sep <- ds$outcome
  if (sep) stopifnot(isTRUE(ds$complete) || isFALSE(ds$complete))
  kind <- if (!sep) "none" else if (ds$complete) "complete" else "quasi"
  fit <- withCallingHandlers({
    if (sep) {
      # Give the intercept a unique name for name-based coefficient alignment.
      labels <- colnames(x)
      if (is.null(labels)) labels <- paste0("term", seq_len(ncol(x)))
      labels[1] <- "(Intercept)"
      colnames(x) <- make.unique(labels)
      brglm2::brglmFit(start = numeric(ncol(x)), x = x, y = y, weights = w, offset = offset,
        family = binomial("logit"),
        singular.ok = FALSE, control = list(type = "AS_mean", epsilon = 1e-10, maxit = 500L, slowit = .5))
    } else if (benchmark) {
      glm.fit(x, y, weights = w, family = quasibinomial("logit"))
    } else glm.fit(x = x, y = y, weights = w, family = binomial(), offset = offset)
  }, warning = function(z) {
    if (grepl("non-integer #successes", conditionMessage(z), fixed = TRUE)) invokeRestart("muffleWarning")
  })
  beta <- fit$coefficients
  stopifnot(isTRUE(fit$converged), !isTRUE(fit$boundary), length(beta) == ncol(x),
    all(is.finite(beta)), all(as.numeric(fit$prior.weights) == as.numeric(w)))
  pr <- assert_probability(plogis(drop(x %*% beta) + offset), length(y))
  if (sep) {
    # Independent adjusted-score residual. The Jeffreys term uses weighted leverage.
    h <- rowSums(qr.Q(qr(x * sqrt(w * pr * (1 - pr))))^2)
    residual <- drop(crossprod(x, w * (y - pr) + h * (.5 - pr)))
    stopifnot(max(abs(residual) / pmax(1, colSums(abs(x)))) < 1e-7)
  }
  list(coefficients = beta, fit_info = list(mle = !sep, separated = sep, type = kind, firth = sep,
    converged = TRUE, finite = TRUE, n = length(y)))
}

fit_calibrator <- function(p, y, w, method = "none", epsilon = 1e-6) {
  p <- assert_probability(p, length(y))
  stopifnot(method %in% c("none", "intercept", "intercept_slope"))
  if (method == "none") return(list(method = method, coefficients = c(intercept = 0, slope = 1),
    epsilon = epsilon))
  z <- protected_logit(p, epsilon)
  fixed <- method == "intercept"
  fit <- safe_logit(if (fixed) matrix(1, length(p), 1) else cbind(1, z), y, w,
    if (fixed) z else numeric(length(y)))
  beta <- setNames(if (fixed) c(fit$coefficients, 1) else fit$coefficients, c("intercept", "slope"))
  list(method = method, coefficients = beta, epsilon = epsilon, fit_info = fit$fit_info, converged = TRUE)
}

apply_calibrator <- function(calibrator, p) {
  p <- assert_probability(p)
  if (calibrator$method == 'none') return(p)
  assert_probability(plogis(calibrator$coefficients[['intercept']] +
    calibrator$coefficients[['slope']] * protected_logit(p, calibrator$epsilon)))
}

joint_exponential_cif <- function(acc, other, trace = FALSE, tolerance = 1e-10) {
  if (!is.matrix(acc) || !identical(dim(acc), dim(other)) || any(!is.finite(acc)) ||
    any(!is.finite(other)) || any(acc < 0) ||
    any(other < 0)) stop('Cause-specific increments must be finite and nonnegative')
  n <- nrow(acc)
  s <- rep(1, n)
  f1 <- f2 <- numeric(n)
  maxD <- numeric(n)
  path <- if (trace) array(0, c(n, ncol(acc) + 1L, 3L), dimnames = list(NULL, NULL, c('survival', 'acc',
    'other'))) else NULL
  if (trace) path[, 1, 1] <- 1
  for (j in seq_len(ncol(acc))) {
    D <- acc[, j] + other[, j]
    if (any(!is.finite(D))) stop('Nonfinite combined hazard increment; no cap permitted')
    maxD <- pmax(maxD, D)
    positive <- D > 0
    mass <- s * (-expm1(-D))
    share1 <- share2 <- numeric(n)
    share1[positive] <- acc[positive, j] / D[positive]
    share2[positive] <- other[positive, j] / D[positive]
    f1 <- f1 + mass * share1
    f2 <- f2 + mass * share2
    s <- s * exp(-D)
    assert_probability(s, n)
    assert_probability(f1, n)
    assert_probability(f2, n)
    if (any(abs(s + f1 + f2 - 1) > tolerance)) stop('Joint exponential CIF failed probability conservation')
    if (trace) {
      path[, j + 1L, 1] <- s
      path[, j + 1L, 2] <- f1
      path[, j + 1L, 3] <- f2
    }
  }
  list(acc = f1, other = f2, survival = s, max_increment = maxD, path = path)
}

validate_endpoint_data <- function(d, horizon = 180) {
  required <- c('time_days', 'status', 'early_censored', 'y180')
  if (!all(required %in% names(d))) stop('Explicit endpoint fields are required')
  if (any(!is.finite(d$time_days)) || any(d$time_days < 0 | d$time_days > horizon) ||
    any(!d$status %in% 0:2) || anyNA(d$early_censored)) stop('Invalid endpoint fields')
  if (any(d$early_censored & (d$status != 0 | d$time_days >= horizon)) ||
    any(d$status == 0 & !d$early_censored & d$time_days != horizon) ||
    any(is.na(d$y180) != d$early_censored) ||
    any(d$y180[!d$early_censored] != as.integer(d$status[!d$early_censored] == 1))) stop('Endpoint label/censoring contradiction')
  invisible(TRUE)
}

# Reverse Kaplan-Meier estimation and inverse censoring weights.
fit_censoring <- function(d, horizon = 180) {
  validate_endpoint_data(d, horizon)
  times <- sort(unique(d$time_days[d$early_censored]))
  g <- 1
  rows <- list()
  for (t in times) {
    nr <- sum(d$time_days >= t)
    clinical_events <- sum(d$time_days == t & d$status != 0)
    nc <- sum(d$time_days == t & d$early_censored)
    # Within each day, remove clinical events before censoring.
    denom <- nr - clinical_events
    if (denom <= 0 || nc > denom) stop('Invalid censoring risk set')
    before <- g
    g <- g * (1 - nc / denom)
    rows[[length(rows) + 1L]] <- data.frame(time = t, nrisk = nr, clinical_events = clinical_events,
      censored = nc,
      censor_risk = denom, g_before = before, g_after = g)
  }
  list(table = if (length(rows)) do.call(rbind, rows) else data.frame(time = numeric(),
    g_after = numeric()), horizon = horizon,
    convention = 'events before same-day censoring; administrative 180-day end is not loss to follow-up')
}

censor_survival <- function(object, t, left = FALSE) {
  vapply(t, function(z) {
    tab <- object$table
    ix <- if (left) which(tab$time < z) else which(tab$time <= z)
    if (!length(ix)) 1 else tail(tab$g_after[ix], 1)
  }, numeric(1))
}

ipcw_labels <- function(d, censoring = NULL, horizon = 180, normalize_training = FALSE) {
  validate_endpoint_data(d, horizon)
  if (is.null(censoring)) censoring <- fit_censoring(d, horizon)
  w <- numeric(nrow(d))
  event <- d$status != 0
  complete <- d$status == 0 & !d$early_censored
  ge <- censor_survival(censoring, d$time_days[event], left = TRUE)
  gh <- censor_survival(censoring, horizon, left = FALSE)
  if (any(ge <= 0) || any(!is.finite(ge)) || (any(complete) && (!is.finite(gh) ||
    gh <= 0))) stop('Zero censoring support for required contribution; weights are not clipped')
  w[event] <- 1 / ge
  w[complete] <- 1 / gh
  known <- !is.na(d$y180)
  train_w <- w
  if (normalize_training) {
    if (!any(known) || mean(w[known]) <= 0) stop('No identifiable training labels')
    train_w[known] <- w[known] / mean(w[known])
  }
  list(y = d$y180, known = known, raw_weights = w, training_weights = train_w, censoring = censoring)
}

# Aalen-Johansen cumulative incidence.
training_aj <- function(d, horizon = 180) {
  validate_endpoint_data(d, horizon)
  s <- 1
  f <- c(acc = 0, other = 0)
  for (t in sort(unique(d$time_days[d$status != 0 & d$time_days <= horizon]))) {
    y <- sum(d$time_days >= t)
    de <- c(sum(d$time_days == t & d$status == 1), sum(d$time_days == t & d$status == 2))
    f <- f + s * de / y
    s <- s * (1 - sum(de) / y)
  }
  if (any(!is.finite(f)) || any(f < 0) || sum(f) > 1 +
    1e-12) stop('Invalid joint Aalen-Johansen probabilities')
  list(risk = unname(f['acc']), other = unname(f['other']), survival = s, horizon = horizon,
    training_n = nrow(d))
}

grouped_folds <- function(ids, strata, k = 3L, seed = 1L) {
  if (length(ids) != length(strata) || anyNA(ids) || k < 2L) stop('Invalid fold input')
  ids <- as.character(ids)
  g <- split(seq_along(ids), ids)
  if (any(vapply(g, function(ix) length(unique(strata[ix])) != 1L,
    logical(1)))) stop('Patient copies have inconsistent strata')
  u <- names(g)
  s <- vapply(g, function(ix) as.character(strata[ix[1]]), character(1))
  map <- integer(length(g))
  names(map) <- u
  set.seed(seed)
  for (v in unique(s)) {
    ix <- which(s == v)
    order <- sample(seq_len(k))
    map[ix] <- rep(order, length.out = length(ix))[sample.int(length(ix))]
  }
  unname(map[ids])
}

bootstrap_ci <- function(x) {
  ok <- is.finite(x)
  c(lower = if (any(ok)) unname(quantile(x[ok], 0.025, type = 7)) else NA_real_,
    upper = if (any(ok)) unname(quantile(x[ok], 0.975, type = 7)) else NA_real_,
    valid = sum(ok), failed = sum(!ok))
}

net_benefit <- function(lab, P, thresholds) {
  k <- lab$known
  y <- lab$y[k]
  w <- lab$raw_weights[k]
  N <- nrow(P)
  vapply(seq_len(ncol(P)), function(j) vapply(thresholds, function(t) sum(w * (P[k, j] >= t) * (y - (1 -
    y) * t / (1 - t))) / N, 0), numeric(length(thresholds)))
}
