source("cohort.R", local = TRUE)

check_dev <- function(d) {
  stopifnot(nrow(d) > 0L, all(c("id", "year", "period") %in% names(d)), !anyDuplicated(d$id),
    all(d$period == "Development"), all(d$year %in% 2010:2017), all(d$id %in% plan$ids))
  validate_endpoint_data(d)
}

take <- function(keys) {
  stopifnot(!anyDuplicated(keys), all(keys %in% plan$ids))
  d <- dev[match(keys, dev$id),, drop = FALSE]
  check_dev(d)
  stopifnot(identical(d$id, keys))
  d
}
methods_cal <- c("none", "intercept", "intercept_slope")
eval_weights <- function(train, v) {
  check_dev(train)
  check_dev(v)
  stopifnot(!any(train$id %in% v$id))
  z <- ipcw_labels(v, fit_censoring(train))
  stopifnot(all(z$known == !v$early_censored), all(z$raw_weights[v$early_censored] == 0),
    all(z$raw_weights[z$known] > 0), all(z$y[v$status == 2] == 0), all(is.na(z$y[v$early_censored])))
  z$raw_weights
}

brier <- function(y, p, w) {
  ok <- !is.na(y)
  assert_probability(p, length(y))
  stopifnot(length(w) == length(y), all(is.finite(w)), all(w[!ok] == 0), all(w[ok] > 0))
  sum(w[ok] * (y[ok] - p[ok])^2) / length(y)
}

families <- c("stage", "clinical", "linear", "spline", "finegray", "dual", "xgb", "forest")
grid_for <- function(f) {
  stopifnot(f %in% families)
  switch(f, stage = list(list()), clinical = list(list()),
    xgb = lapply(1:4, function(i) list(depth = c(2L, 3L, 2L, 3L)[i], rounds = c(60L, 60L, 120L, 120L)[i])),
    forest = lapply(1:4, function(i) list(mtry = c(3L, 6L, 3L, 6L)[i], nodesize = c(25L, 25L, 10L, 10L)[i],
    ntree = 1000L)),
    lapply(c(1, 0.1, 0.01, 0.001), function(x) list(lambda = x)))
}

design <- function(pp, d) {
  stopifnot(all(pp$vars %in% names(d)), nrow(d) > 0)
  m <- list()
  for (v in pp$vars) {
    z <- d[[v]]
    if (v %in% names(levels_fixed)) {
      lev <- levels_fixed[[v]]
      z <- normalize_cat(z, lev)
      for (l in lev[-1]) m[[paste0(v, "_", l)]] <- as.numeric(z == l)
    } else {
      if (v == "size") {
        m$size_missing <- as.numeric(is.na(z))
        z[is.na(z)] <- pp$median
      }
      stopifnot(is.numeric(z), all(is.finite(z)))
      m[[v]] <- z
      if (pp$f == "spline") m[[paste0(v, "_rcs")]] <- rcs_terms(z, pp$knots[[v]])[, 2]
    }
  }
  do.call(cbind, m)
}

prep <- function(f, d) {
  stopifnot(f %in% families)
  vars <- switch(f, stage = "stage", clinical = c("age", "size", "stage"), names(fields))
  pp <- list(f = f, vars = vars, levels = levels_fixed[intersect(vars, names(levels_fixed))])
  if ("size" %in% vars) {
    pp$median <- median(d$size, na.rm = TRUE)
    stopifnot(is.finite(pp$median))
  }
  if (f == "spline") for (v in c("age", "size")) {
    z <- d[[v]]
    if (v == "size") z[is.na(z)] <- pp$median
    k <- quantile(z, c(.10, .50, .90), type = 7, names = FALSE)
    if (any(diff(k) <= 0)) stop("Non-distinct knots")
    pp$knots[[v]] <- k
  }
  x <- design(pp, d)
  sd0 <- apply(x, 2, sd)
  pp$active <- names(sd0)[sd0 > 0]
  pp$inactive <- names(sd0)[sd0 == 0]
  if (!length(pp$active)) stop("No variable columns")
  if (f %in% c("linear", "spline", "finegray", "dual")) {
    pp$center <- colMeans(x)[pp$active]
    pp$scale <- sd0[pp$active]
  }
  pp
}

bake <- function(pp, d) {
  x <- design(pp, d)[, pp$active, drop = FALSE]
  if (!is.null(pp$scale)) x <- scale(x, pp$center, pp$scale)
  stopifnot(all(is.finite(x)))
  x
}

# Breslow partial likelihood with optional censoring-weighted subdistribution risk sets.
risk_sets <- function(d, cause, fg) {
  t <- d$time_days
  events <- d$status == cause
  u <- sort(unique(t[events]))
  if (!length(u)) stop("No events for cause")
  A <- outer(u, t, "<=") * 1
  if (fg) {
    stopifnot(cause == 1)
    G <- fit_censoring(d)
    g <- censor_survival(G, u, TRUE)
    j <- which(d$status == 2)
    if (any(g <= 0)) stop("No support for subdistribution weights")
    if (length(j)) {
      ratio <- outer(g, censor_survival(G, t[j], TRUE), "/")
      A[, j] <- ifelse(A[, j, drop = FALSE] == 1, 1, ratio)
    }
  }
  list(A = A, u = u, count = tabulate(match(t[events], u), length(u)), event = events)
}

hazard_fit <- function(d, x, cause, lambda, fg = FALSE) {
  rs <- risk_sets(d, cause, fg)
  n <- nrow(x)
  stopifnot(lambda > 0)
  sx <- colSums(x[rs$event,, drop = FALSE])
  obj <- function(b, gradient = FALSE) {
    eta <- drop(x %*% b)
    h <- max(eta)
    e <- exp(eta - h)
    denom <- drop(rs$A %*% e)
    if (any(denom <= 0)) stop("Risk denominator underflow")
    if (gradient) return((drop(crossprod(x, e * drop(crossprod(rs$A, rs$count / denom)))) - sx) / n +
      lambda * b)
    (sum(rs$count * (log(denom) + h)) - sum(sx * b)) / n + lambda * sum(b^2) / 2
  }
  opt <- optim(rep(0, ncol(x)), obj, function(b) obj(b, TRUE), method = "BFGS",
    control = list(maxit = 2000, reltol = 1e-13))
  b <- opt$par
  err <- max(abs(obj(b, TRUE)))
  if (opt$convergence != 0 || err > 1e-6) stop("Penalized hazard convergence failure")
  jumps <- rs$count / drop(rs$A %*% exp(x %*% b))
  stopifnot(all(is.finite(jumps)), all(jumps > 0))
  list(beta = setNames(b, colnames(x)), times = rs$u, jumps = jumps, error = err)
}

fit_candidate <- function(d, f, hp = grid_for(f)[[1]], seed = 721L) {
  check_dev(d)
  fit_info <- NULL
  stopifnot(f %in% families, !anyDuplicated(d$id), !anyNA(d$id),
    length(d$period) == nrow(d), length(d$id) == nrow(d))
  validate_endpoint_data(d)
  set.seed(seed)
  pp <- prep(f, d)
  x <- bake(pp, d)
  if (f %in% c("stage", "clinical", "linear", "spline", "xgb")) {
    lab <- ipcw_labels(d, normalize_training = TRUE)
    ix <- lab$known
    a <- x[ix,, drop = FALSE]
    y <- lab$y[ix]
    w <- lab$training_weights[ix]
    if (!f %in% c("stage", "clinical")) stopifnot(length(unique(y)) == 2)
    if (f %in% c("stage", "clinical")) {
      fit <- safe_logit(cbind(1, a), y, lab$raw_weights[ix], benchmark = TRUE)
      fit_info <- fit$fit_info
      model <- fit$coefficients
    } else if (f == "xgb") {
      dm <- xgboost::xgb.DMatrix(a, label = y, weight = w, nthread = 1L)
      fit <- xgboost::xgb.train(params = list(objective = "binary:logistic", max_depth = hp$depth,
        tree_method = "hist", eta = .05, lambda = 1, min_child_weight = 5, subsample = 1,
        colsample_bytree = 1,
        nthread = 1L, seed = seed), data = dm, nrounds = hp$rounds, verbose = 0)
      model <- xgboost::xgb.save.raw(fit, raw_format = "ubj")
    } else {
      fit <- glmnet::glmnet(a, y, weights = w, family = "binomial", alpha = 0, lambda = hp$lambda,
        standardize = FALSE, intercept = TRUE, control = list(thresh = 1e-12, maxit = 100000L))
      stopifnot(fit$jerr == 0)
      model <- as.numeric(coef(fit))
      p <- plogis(drop(cbind(1, a) %*% model))
      score <- drop(crossprod(cbind(1, a), w * (p - y))) / sum(w) + hp$lambda * c(0, model[-1])
      stopifnot(max(abs(score)) < 1e-5)
    }
  } else if (f == "forest") {
    Surv <- survival::Surv
    dat <- data.frame(t = d$time_days, status = d$status, x)
    fit <- randomForestSRC::rfsrc(Surv(t, status) ~ ., data = dat, ntree = hp$ntree,
      mtry = min(ncol(x), hp$mtry), nodesize = hp$nodesize, splitrule = "logrankCR",
      ntime = 0, na.action = "na.omit", seed = -as.integer(seed), importance = FALSE,
      perf.type = "none", forest = TRUE)
    stopifnot(fit$n == nrow(d), fit$family == "surv-CR", setequal(fit$event.info$event.type, 1:2),
      all(unique(d$time_days[d$status > 0]) %in% fit$time.interest))
    model <- fit
  } else {
    model <- list(hazard_fit(d, x, 1, hp$lambda, f == "finegray"))
    if (f == "dual") model[[2]] <- hazard_fit(d, x, 2, hp$lambda)
  }
  list(f = f, hp = hp, seed = seed, pp = pp, fit_info = fit_info, model = model,
    cal = list(method = "none"))
}

predict_candidate <- function(object, newdata) {
  x <- bake(object$pp, newdata)
  m <- object$model
  f <- object$f
  if (f %in% c("stage", "clinical", "linear", "spline")) {
    p <- plogis(drop(cbind(1, x) %*% m))
  } else if (f == "xgb") {
    booster <- xgboost::xgb.load.raw(m)
    p <- as.numeric(predict(booster, x))
  } else if (f == "forest") {
    stopifnot(requireNamespace("randomForestSRC", quietly = TRUE))
    z <- predict(m, newdata = as.data.frame(x), outcome = "train", perf.type = "none",
      na.action = "na.omit", importance = FALSE)
    j <- match(1, m$event.info$event.type)
    p <- z$cif[, max(which(z$time.interest <= 180)), j]
  } else if (f == "finegray") {
    p <- -expm1(-sum(m[[1]]$jumps) * exp(drop(x %*% m[[1]]$beta)))
  } else {
    stopifnot(f == "dual")
    u <- sort(unique(c(m[[1]]$times, m[[2]]$times)))
    inc <- lapply(m, function(z) {
      baseline <- numeric(length(u))
      baseline[match(z$times, u)] <- z$jumps
      outer(exp(drop(x %*% z$beta)), baseline)
    })
    p <- joint_exponential_cif(inc[[1]], inc[[2]])$acc
  }
  apply_calibrator(object$cal, assert_probability(p, nrow(x)))
}

# A single cross-fit supplies the three calibration choices. Only the
# selected calibration method is fitted in the outer and full refits.
one_outer <- function(f, o) {
  stopifnot(o %in% 1:51, f %in% families)
  full <- o == 51L
  b <- splits[[o]]
  pool <- take(if (full) plan$ids else b$train)
  grid <- grid_for(f)
  log <- list()
  record <- function(a, i, g, j, what) {
    if (is.null(a)) return(invisible(NULL))
    phase <- if (full) "refit" else if (i > 0) "inner" else "outer"
    log[[length(log) + 1L]] <<- c(list(family = f, stage = phase, outer = o, inner = i, grid = g,
      subfold = j, seed = seed_for(o, i, g, j), component = what), a)
  }
  run_grid <- function(z, d, v, i, g, opts) {
    hp <- grid[[g]]
    p <- w <- rep(NA_real_, nrow(d))
    base_fit <- function(a, j) {
      fit <- fit_candidate(a, f, hp, seed_for(o, i, g, j))
      record(fit$fit_info, i, g, j, "base")
      fit
    }
    for (j in 1:3) {
      s <- z$calibration[[j]]
      a <- take(s$train)
      h <- take(s$assess)
      ix <- match(h$id, d$id)
      stopifnot(!anyNA(ix), all(is.na(p[ix])), all(a$id %in% d$id))
      w[ix] <- eval_weights(a, h)
      obj <- base_fit(a, j)
      p[ix] <- predict_candidate(obj, h[names(fields)])
      rm(obj)
    }
    assert_probability(p, nrow(d))
    stopifnot(all(is.finite(w)))
    cal <- lapply(opts, function(m) {
      ans <- fit_calibrator(p, d$y180, w, m)
      record(ans$fit_info, i, g, 0L, m)
      ans
    })
    fit <- base_fit(d, 0L)
    if (i == 0L) fit$cal <- cal[[1L]]
    if (is.null(v)) return(fit)
    check_dev(v)
    stopifnot(!any(v$id %in% d$id))
    pred <- predict_candidate(fit, v[names(fields)])
    if (i == 0L) return(list(p = pred, cal = fit$cal))
    vapply(cal, apply_calibrator, numeric(nrow(v)), p = pred)
  }
  pr <- array(NA_real_, c(nrow(pool), 3L, length(grid), 3L))
  wt <- matrix(NA_real_, nrow(pool), 3L)
  for (i in 1:9) {
    z <- inner(b)[[i]]
    a <- take(z$train)
    h <- take(z$assess)
    ix <- match(h$id, pool$id)
    r <- (i - 1L) %/% 3L + 1L
    stopifnot(!anyNA(ix), all(is.na(wt[ix, r])), all(a$id %in% pool$id))
    wt[ix, r] <- eval_weights(a, h)
    for (g in seq_along(grid)) pr[ix, r, g,] <- run_grid(z, a, h, i, g, methods_cal)
  }
  assert_probability(pr)
  scores <- expand.grid(grid = seq_along(grid), method = methods_cal, stringsAsFactors = FALSE)
  scores$brier <- vapply(seq_len(nrow(scores)), function(k) {
    m <- match(scores$method[k], methods_cal)
    mean(vapply(1:3, function(r) brier(pool$y180, pr[, r, scores$grid[k], m], wt[, r]), 0))
  }, 0)
  stopifnot(all(is.finite(scores$brier)))
  # expand.grid varies grid index first, giving calibration priority for exact ties.
  pick <- scores[which.min(scores$brier),]
  v <- if (!full) take(b$assess) else NULL
  out <- run_grid(b, pool, v, 0L, pick$grid, pick$method)
  fit_info <- do.call(rbind, lapply(log, as.data.frame, stringsAsFactors = FALSE))
  rownames(fit_info) <- NULL
  expected_n <- length(grid) * 9L * 2L + (pick$method != "none") +
    (f %in% c("stage", "clinical")) * (length(grid) * 9L * 4L + 4L)
  stopifnot(nrow(fit_info) == expected_n, all(fit_info$converged & fit_info$finite))
  meta <- list(family = f, split = o, choice = pick, calibration = out$cal, fit_info = fit_info)
  if (full) return(c(meta, list(fit = out)))
  c(meta, list(oof = data.frame(family = f, replicate = (o - 1L) %/% 5L + 1L, fold = (o - 1L) %% 5L + 1L,
    id = v$id, p = out$p, w = eval_weights(pool, v))))
}

bind_parts <- function(x, name) do.call(rbind, lapply(x, "[[", name))
fallback_counts <- function(a) {
  aggregate(cbind(fits = rep(1, nrow(a)), mle = as.integer(a$mle), firth = as.integer(a$firth),
    complete = as.integer(a$type == "complete"), quasi = as.integer(a$type == "quasi")) ~
    family + stage + component, data = a, FUN = sum)
}

score_repeat <- function(r, d, q) {
  check_dev(d)
  stopifnot(nrow(q) == 716L, identical(q$id, d$id), all(q$replicate == r))
  for (j in 1:5) {
    z <- outer[[(r - 1L) * 5L + j]]
    ix <- q$fold == j
    stopifnot(identical(q$id[ix], z$assess), identical(q$w[ix], eval_weights(take(z$train),
      take(z$assess))))
  }
  p <- q$p
  w <- q$w
  y <- d$y180
  case <- which(y == 1)
  control <- which(y == 0)
  delta <- outer(p[case], p[control], "-")
  auc <- sum(((delta > 0) + .5 * (delta == 0)) * outer(w[case],
    w[control])) / (sum(w[case]) * sum(w[control]))
  aj <- training_aj(d)$risk
  inter <- fit_calibrator(p, y, w, "intercept")
  joint <- fit_calibrator(p, y, w, "intercept_slope")
  af <- list(intercept = inter$fit_info, intercept_slope = joint$fit_info)
  z <- protected_logit(p)
  k <- quantile(z, c(.1, .5, .9), type = 7, names = FALSE)
  if (any(diff(k) <= 0)) {
    val <- sort(unique(p))
    curve <- data.frame(p = val, obs = vapply(val, function(v) training_aj(d[p == v,])$risk, 0))
  } else {
    x <- cbind(1, rcs_terms(z, k))
    mod <- safe_logit(x, y, w)
    af$flexible <- mod$fit_info
    curve <- data.frame(p = p, obs = plogis(drop(x %*% mod$coefficients)))
    curve <- unique(curve[order(p),])
  }
  assert_probability(curve$obs)
  metrics <- data.frame(family = q$family[1], replicate = r, brier = brier(y, p, w), auc = auc,
    intercept = unname(inter$coefficients[1]), joint_intercept = unname(joint$coefficients[1]),
    slope = unname(joint$coefficients[2]), oe = aj / mean(p), mean_risk = mean(p), observed = aj)
  stopifnot(all(is.finite(as.matrix(metrics[, -1]))))
  list(metrics = metrics, curve = curve, knots = k, diagnostics = af)
}

compare_all <- function(parts) {
  stopifnot(length(parts) == 400L)
  q <- bind_parts(parts, "oof")
  stopifnot(nrow(q) == 8 * 716 * 10, !anyDuplicated(q[c("family", "id", "replicate")]),
    all(q$id %in% plan$ids))
  d <- take(plan$ids)
  support <- setNames(lapply(families, function(f) lapply(1:10, function(r) {
    v <- q[q$family == f & q$replicate == r,]
    stopifnot(nrow(v) == 716L, setequal(v$id, d$id))
    score_repeat(r, d, v[match(d$id, v$id),])
  })), families)
  reps <- do.call(rbind, lapply(support, bind_parts, name = "metrics"))
  tab <- do.call(rbind, lapply(families, function(f) {
    z <- reps[reps$family == f,]
    data.frame(candidate = f, mean_brier = mean(z$brier), sd = sd(z$brier), se = sd(z$brier) / sqrt(10),
      mean_auc = mean(z$auc), intercept = mean(z$intercept), joint_intercept = mean(z$joint_intercept),
      slope = mean(z$slope), oe = mean(z$oe))
  }))
  # The candidate order resolves the one-standard-error choice.
  win <- which.min(tab$mean_brier)
  limit <- tab$mean_brier[win] + tab$se[win]
  tab$delta <- tab$mean_brier - tab$mean_brier[win]
  tab$retained <- tab$mean_brier <= limit
  chosen <- which(tab$retained)[1]
  tab$selected <- seq_len(nrow(tab)) == chosen
  fit_info <- bind_parts(parts, "fit_info")
  choices <- do.call(rbind, lapply(parts, function(a) data.frame(family = a$family, split = a$split,
    a$choice, intercept = a$calibration$coefficients[1], slope = a$calibration$coefficients[2],
    row.names = NULL)))
  list(oof = q, repeat_scores = reps, support = support, choices = choices, selection = tab,
    winner = families[win],
    threshold = limit, retained = families[tab$retained], selected = families[chosen],
    grids = setNames(lapply(families, grid_for), families),
    tuning_frequency = with(choices, table(family, grid)), calibration_frequency = with(choices,
    table(family, method)),
    component_fit_info = fit_info, fallback = fallback_counts(fit_info))
}

if (sys.nframe() == 0L) {
  load_packages(model_packages)
  dev <- subset(readRDS(dest("cohort.rds")), year %in% 2010:2017)
  plan <- readRDS(dest("resampling.rds"))
  check_dev(dev)
  stopifnot(nrow(dev) == 716L, sum(dev$status == 1) == 163L, sum(dev$status == 2) == 35L,
    sum(dev$early_censored) == 5L, sum(dev$status == 0 & !dev$early_censored) == 513L,
    plan$seed == 180042L, identical(families, c("stage", "clinical", "linear", "spline", "finegray", "dual",
    "xgb", "forest")))
  validate_plan(plan, dev)
  outer <- do.call(c, plan$outer)
  splits <- c(outer, list(plan$refit))
  inner <- function(b) do.call(c, b$inner)
  nc <- sum(vapply(splits, function(b) length(b$calibration) + sum(vapply(inner(b),
    function(i) length(i$calibration), 0)), 0))
  counts <- c(outer = length(outer), inner = sum(vapply(outer, function(b) length(inner(b)), 0)),
    refit = length(inner(plan$refit)), calibration = nc)
  stopifnot(all(counts == c(50, 450, 9, 1530)))

  parts <- unlist(lapply(families, function(f) {
    lapply(1:50, function(o) one_outer(f, o))
  }), recursive = FALSE)
  result <- compare_all(parts)
  chosen <- unique(c(result$selected, "stage", "clinical"))
  refits <- setNames(lapply(chosen, one_outer, o = 51L), chosen)
  result$refit <- lapply(refits, function(b) b[setdiff(names(b), c("fit", "fit_info"))])
  result$component_fit_info <- rbind(result$component_fit_info, bind_parts(refits, "fit_info"))
  result$fallback <- fallback_counts(result$component_fit_info)
  result$fits <- lapply(refits, "[[", "fit")
  csv(result$selection, "development_selection")
  csv(result$repeat_scores, "development_repeats")
  csv(result$choices, "development_choices")
  csv(result$fallback, "separation_counts")
  saveRDS(result, dest("development.rds"))
}
