source("development.R", local = TRUE)

models <- c("spline", "stage", "clinical")
tn <- c(models, "spline-stage", "spline-clinical")
threshold <- (1:40) / 100

# Rank-based weighted concordance with all competing deaths in the controls.
auc180 <- function(y, w, p) {
  k <- w > 0
  groups <- match(p[k], sort(unique(p[k])))
  s <- rowsum(cbind(w[k] * y[k], w[k] * (1 - y[k])), groups)
  a <- s[, 1]
  b <- s[, 2]
  if (!sum(a) || !sum(b)) return(NA_real_)
  sum(a * (cumsum(b) - b / 2)) / (sum(a) * sum(b))
}

interval <- function(x) {
  stopifnot(length(x) == B)
  ok <- is.finite(x)
  if (sum(!ok) > .05 * B) return(c(lower = NA, upper = NA, valid = sum(ok), failed = sum(!ok)))
  bootstrap_ci(x)
}
# A single patient draw is shared by all models, contrasts, scores and curves.
evaluate <- function(d, P, knots, grids, point = FALSE) {
  n <- nrow(d)
  lab <- ipcw_labels(d)
  w <- lab$raw_weights
  y <- lab$y
  aj <- training_aj(d)
  stopifnot(all(w[d$early_censored] == 0), all(w[!d$early_censored] > 0), all(y[d$status == 2] == 0),
    abs(sum(w[lab$known] * y[lab$known]) / n - aj$risk) < 1e-10, abs(sum(w) / n - 1) < 1e-10)
  metrics <- matrix(NA_real_, 8, 3, dimnames = list(c("Brier", "AUC", "intercept", "joint_intercept",
    "slope", "OE", "mean_risk", "AJ"), models))
  status <- matrix("undefined", 3, 3, dimnames = list(c("intercept", "joint", "curve"), models))
  curves <- vector("list", 3L)
  errors <- character()
  for (j in seq_along(models)) {
    p <- P[, j]
    z <- protected_logit(p)
    ok <- lab$known
    metrics[c(1, 2, 6, 7, 8), j] <- c(sum(w[ok] * (y[ok] - p[ok])^2) / n, auc180(y, w, p),
      aj$risk / mean(p), mean(p), aj$risk)
    curves[[j]] <- rep(NA_real_, length(grids[[j]]))
    for (m in 1:3) {
      if (m == 3L && length(unique(knots[[j]])) < 3L) {
        curves[[j]] <- vapply(grids[[j]], function(v) {
          use <- p == v
          if (!any(use)) return(NA_real_)
          training_aj(d[use,])$risk
        }, 0)
        status[m, j] <- "discrete_AJ"
        next
      }
      x <- switch(m, matrix(1, n, 1), cbind(1, z), cbind(1, rcs_terms(z, knots[[j]])))
      # A draw can lack support for a diagnostic. Record affected cells only.
      fit <- tryCatch(safe_logit(x, y, w, if (m == 1L) z else numeric(n)), error = function(e) e)
      if (inherits(fit, "error")) {
        if (point) stop(conditionMessage(fit))
        errors <- c(errors, paste(models[j], rownames(status)[m], conditionMessage(fit)))
        next
      }
      status[m, j] <- fit$fit_info$type
      if (m == 1L) metrics[3, j] <- fit$coefficients[1]
      if (m == 2L) metrics[4:5, j] <- fit$coefficients
      if (m == 3L) {
        X <- cbind(1, rcs_terms(protected_logit(grids[[j]]), knots[[j]]))
        curves[[j]] <- assert_probability(plogis(drop(X %*% fit$coefficients)))
      }
    }
  }
  names(curves) <- models
  nb <- net_benefit(lab, cbind(P, all = 1, none = 0), threshold)
  colnames(nb) <- c(models, "all", "none")
  stopifnot(max(abs(nb[, 4] - (aj$risk - (1 - aj$risk) * threshold / (1 - threshold)))) < 1e-10,
    all(nb[, 5] == 0))
  list(metrics = metrics, net = nb, curves = curves, diagnostics = status, errors = errors,
    minG = censor_survival(lab$censoring, 180), loss = sum(d$early_censored))
}

summarize_matrix <- function(obs, boot, tag, at, contrasts = TRUE) {
  labels <- colnames(obs)
  if (contrasts) labels <- c(labels, tn[4:5])
  do.call(rbind, lapply(seq_along(labels), function(j) {
    if (j <= ncol(obs)) {
      est <- obs[, j]
      vals <- boot[, j,]
    } else {
      idx <- j - ncol(obs) + 1L
      est <- obs[, 1] - obs[, idx]
      vals <- boot[, 1,] - boot[, idx,]
    }
    ci <- t(apply(vals, 1, interval))
    data.frame(measure = tag, series = labels[j], at = at, estimate = unname(est), ci, row.names = NULL)
  }))
}

# Development tertiles use the ten held-out risks for each patient.
risk_tertiles <- function() {
  by_id <- split(primary_oof, primary_oof$id)
  risk <- vapply(plan$ids, function(id) {
    z <- by_id[[as.character(id)]]
    stopifnot(identical(sort(z$replicate), 1:10))
    mean(z$p[order(z$replicate)])
  }, 0)
  cuts <- quantile(risk, c(1 / 3, 2 / 3), type = 7, names = FALSE)
  labels <- paste(c("Lower", "Middle", "Higher"), "predicted-risk tertile")
  group <- function(p) cut(p, c(-Inf, cuts, Inf), right = TRUE, labels = labels)
  if (cuts[1] >= cuts[2] || any(table(group(risk)) == 0L)) {
    cat("Omitted because distinct developmental tertiles cannot be formed.\n")
    return(invisible(NULL))
  }
  strata <- function(d, p) {
    g <- group(p)
    stopifnot(!anyNA(g))
    do.call(rbind, lapply(labels, function(a) {
      u <- g == a
      z <- d[u,]
      data.frame(period = unique(d$period), tertile = a, upper_lower_tertile = sprintf("%.17g", cuts[1]),
        upper_middle_tertile = sprintf("%.17g", cuts[2]), n = sum(u), percent = 100 * mean(u),
        mean_predicted = mean(p[u]), median_predicted = median(p[u]), ACC = sum(z$status == 1),
        competing = sum(z$status == 2), early = sum(z$early_censored), AJ_180 = training_aj(z)$risk)
    }))
  }
  ans <- rbind(strata(take(plan$ids), risk), strata(valid, T0$predictions$spline))
  stopifnot(all(tapply(ans$n, ans$period, sum) == c(716, 584)), sum(ans$ACC) == 291L,
    sum(ans$competing) == 56L, sum(ans$early) == 10L)
  ans
}

if (sys.nframe() == 0L) {
  load_packages(logistic_packages)
  cohort <- readRDS(dest("cohort.rds"))
  plan <- readRDS(dest("resampling.rds"))
  result <- readRDS(dest("development.rds"))
  fits <- result$fits
  stopifnot(identical(names(fits), models), result$selected == "spline")
  vv <- names(fields)
  stopifnot(!anyDuplicated(cohort$id), nrow(cohort) == 1300L)
  development <- subset(cohort, year %in% 2010:2017)
  stopifnot(identical(sort(development$id), plan$ids), nrow(development) == 716L)

  # Estimate diagnostic knots on development predictions before temporal scoring.
  knots <- lapply(fits, function(model) {
    pr <- predict_candidate(model, development[vv])
    quantile(protected_logit(pr), c(.1, .5, .9), type = 7, names = FALSE)
  })
  temporal <- subset(cohort, year %in% 2018:2022)
  stopifnot(nrow(temporal) == 584L, all(temporal$period == "Temporal"),
    !any(temporal$id %in% plan$ids), sum(temporal$status == 1) == 128L,
    sum(temporal$status == 2) == 21L, sum(temporal$early_censored) == 5L,
    sum(temporal$status == 0 & !temporal$early_censored) == 430L)
  validate_endpoint_data(temporal)
  d <- temporal[c("id", "time_days", "status", "early_censored", "y180")]
  P <- vapply(fits, function(model) predict_candidate(model, temporal[vv]), numeric(nrow(d)))
  stopifnot(identical(colnames(P), models), all(is.finite(P)), all(P >= 0 & P <= 1))
  grids <- setNames(lapply(1:3, function(j) {
    r <- range(P[, j])
    if (length(unique(knots[[j]])) < 3L) sort(unique(P[, j])) else seq(r[1], r[2], length.out = 151L)
  }), models)
  point <- evaluate(d, P, knots, grids, TRUE)
  stopifnot(all(is.finite(point$metrics)))
  set.seed(seed)
  ix <- replicate(B, sample.int(nrow(d), nrow(d), replace = TRUE))
  results <- vector("list", B)
  for (i in seq_len(B)) {
    b <- ix[, i]
    results[[i]] <- evaluate(d[b,, drop = FALSE], P[b,, drop = FALSE], knots, grids)
  }
  getmat <- function(k) simplify2array(lapply(results, "[[", k))
  boot <- list(metrics = getmat("metrics"), net = getmat("net"), diagnostics = getmat("diagnostics"),
    loss = getmat("loss"), minG = getmat("minG"), errors = lapply(results, "[[", "errors"))
  m <- summarize_matrix(point$metrics, boot$metrics, rownames(point$metrics), NA_real_)
  m <- m[!(m$series %in% tn[4:5] & m$measure %in% c("AJ", "mean_risk")),]
  net <- summarize_matrix(point$net, boot$net, "net_benefit", threshold)
  cal <- do.call(rbind, lapply(1:3, function(j) {
    vals <- vapply(results, function(x) x$curves[[j]], numeric(length(grids[[j]])))
    data.frame(measure = "calibration", series = models[j], at = grids[[j]], estimate = point$curves[[j]],
      t(apply(vals, 1, interval)), row.names = NULL)
  }))
  curves <- rbind(net, cal)
  stopifnot(all(m$valid + m$failed == B), all(curves$valid + curves$failed == B))
  T0 <- list(predictions = data.frame(id = d$id, P), knots = knots, point = point,
    summary = m, curves = curves, thresholds = threshold, seed = seed,
    rng = RNGkind(), B = B, bootstrap = boot, draws = ix)
  saveRDS(T0, dest("temporal.rds"))
  csv(m, "temporal_metrics")
  csv(curves, "temporal_curves")
  csv(data.frame(model = models, do.call(rbind, knots)), "calibration_knots")

  dev <- development
  valid <- v <- temporal
  primary_oof <- subset(result$oof, family == "spline")
  strata <- risk_tertiles()
  csv(strata, "risk_strata")
  cuts <- as.numeric(unlist(strata[1, 3:4], use.names = FALSE))

  # Classification uses strict inequalities at the two development boundaries.
  # Net benefit uses inclusive thresholds across the entire grid.
  th <- sort(c(cuts, c(5, 10, 15, 20, 25, 30, 40) / 100))
  tt <- sort(c(threshold, cuts))
  gn <- c("Lower", "Intermediate", "Higher")
  gr <- cut(P[, 1], c(-Inf, cuts, Inf), labels = FALSE)
  rocgrid <- lapply(models, function(j) sort(unique(P[!v$early_censored, j]), decreasing = TRUE))
  rg <- lapply(1:3, function(j) match(P[, j], rocgrid[[j]]))
  calgrid <- lapply(models, function(j) subset(T0$curves, measure == "calibration" & series == j))
  Xs <- lapply(1:3, function(j) cbind(1, rcs_terms(protected_logit(P[, j]), T0$knots[[j]])))
  aj <- function(z) {
    t <- z$time_days + 1L
    nr <- rev(cumsum(rev(tabulate(t, 181))))
    a <- tabulate(t[z$status == 1], 181)
    b <- tabulate(t[z$status == 2], 181)
    s <- c(1, cumprod(1 - (a + b) / pmax(nr, 1)))[1:181]
    data.frame(risk = cumsum(s * a / pmax(nr, 1)), nr = nr)
  }
  divide <- function(x, y) ifelse(y > 0, x / y, NA_real_)
  performance_draw <- function(i, b = 0) {
    z <- v[i,]
    p <- P[i,]
    n <- nrow(z)
    lab <- ipcw_labels(z)
    w <- lab$raw_weights
    y <- as.integer(z$status == 1)
    A <- w * y
    C <- w * (1 - y)
    stopifnot(abs(sum(w) - n) < 1e-9, abs(sum(A) / n - training_aj(z)$risk) < 1e-12)
    ref <- if (!b) T0$point$metrics else T0$bootstrap$metrics[,, b]
    roc <- cal <- vector("list", 3)
    errors <- character()
    for (j in 1:3) {
      r <- rg[[j]][i]
      L <- length(rocgrid[[j]])
      acc <- function(u) {
        a <- numeric(L)
        k <- u > 0
        if (!any(k)) return(rep(NA_real_, L + 1))
        m <- rowsum(u[k], r[k], reorder = FALSE)
        a[as.integer(rownames(m))] <- m[, 1]
        c(0, cumsum(a) / sum(a))
      }
      f <- acc(C)
      s <- acc(A)
      area <- sum(diff(f) * (s[-1] + s[-length(s)]) / 2)
      err <- abs(area - ref["AUC", j])
      stopifnot(err < 1e-12, abs(sum(w * (y - p[, j])^2) / n - ref["Brier", j]) < 1e-12)
      roc[[j]] <- c(f, s, area, err)
      X <- Xs[[j]][i,]
      fit <- tryCatch(safe_logit(X, lab$y, w), error = function(e) e)
      if (inherits(fit, "error")) {
        if (!b) stop(fit)
        errors <- c(errors, paste(j, conditionMessage(fit)))
        cal[[j]] <- rep(NA_real_, 3)
      } else {
        if (!b) {
          cg <- calgrid[[j]]
          xx <- cbind(1, rcs_terms(protected_logit(cg$at), T0$knots[[j]]))
          stopifnot(nrow(cg) == 151, max(abs(plogis(xx %*% fit$coefficients) - cg$estimate)) < 1e-12)
        }
        dif <- abs(plogis(drop(X %*% fit$coefficients)) - p[, j])
        cal[[j]] <- c(mean(dif), quantile(dif, c(.5, .9), names = FALSE))
      }
    }
    cls <- t(vapply(th, function(t) {
      h <- if (t %in% cuts) p[, 1] > t else p[, 1] >= t
      a <- sum(A[h])
      f <- sum(C[h])
      u <- sum(C[!h])
      m <- sum(A[!h])
      se <- divide(a, a + m)
      sp <- divide(u, u + f)
      c(positive = sum(h), fraction = mean(h), ties = sum(p[, 1] == t), observed_above = sum(y[h]),
        observed_below = sum(y[!h]),
        captured = divide(sum(y[h]), sum(y)), sensitivity = se, specificity = sp, PPV = divide(a, a + f),
        NPV = divide(u, u + m),
        LRplus = divide(se, 1 - sp), LRminus = divide(1 - se, sp), TP100 = 100 * a / n, FP100 = 100 * f / n,
        TN100 = 100 * u / n, FN100 = 100 * m / n)
    }, numeric(16)))
    nb <- net_benefit(lab, cbind(p, all = 1, none = 0), tt)
    colnames(nb) <- c(models, "all", "none")
    orig <- if (!b) T0$point$net else T0$bootstrap$net[,, b]
    stopifnot(max(abs(nb[match(threshold, tt),] - orig)) < 1e-12)
    nb <- cbind(nb, vs_all = nb[, 1] - nb[, 4], vs_stage = nb[, 1] - nb[, 2], vs_clinical = nb[, 1] - nb[,
      3])
    gp <- cur <- list()
    for (j in 1:3) {
      h <- gr[i] == j
      zz <- z[h,]
      a <- aj(zz)
      risk <- a$risk[181]
      m <- mean(p[h, 1])
      if (!b) stopifnot(abs(training_aj(zz)$risk - risk) < 1e-12)
      gp[[j]] <- c(n = sum(h), ACC = sum(y[h]), competing = sum(zz$status == 2),
        early = sum(zz$early_censored), predicted = m,
        AJ = risk, gap = risk - m, absolute_gap = abs(risk - m), share = divide(sum(y[h]), sum(y)))
      cur[[j]] <- a$risk
    }
    list(cls = cls, group = do.call(rbind, gp), cur = do.call(cbind, cur), nb = nb, roc = roc,
      cal = do.call(rbind, cal), errors = errors)
  }
  pt <- performance_draw(seq_len(nrow(v)))
  check <- strata[4:6, c("n", "ACC", "competing", "early", "mean_predicted", "AJ_180")]
  stopifnot(max(abs(pt$group[, 1:6] - as.matrix(check))) < 1e-12)
  bs <- lapply(seq_len(B), function(b) performance_draw(ix[, b], b))
  getarr <- function(n) simplify2array(lapply(bs, "[[", n))
  tab <- function(id, xx, bb) {
    for (j in seq_len(ncol(xx))) {
      k <- colnames(xx)[j]
      u <- t(apply(bb[, j,], 1, interval))
      id[[k]] <- xx[, j]
      id[paste(k, colnames(u), sep = "_")] <- as.data.frame(u)
    }
    id
  }
  cl <- tab(data.frame(threshold = sprintf("%.17g", th), rule = ifelse(th %in% cuts, ">", ">=")), pt$cls,
    getarr("cls"))
  group <- tab(data.frame(group = gn), pt$group, getarr("group"))
  net <- tab(data.frame(threshold = sprintf("%.17g", tt)), pt$nb, getarr("nb"))
  for (k in colnames(pt$nb)) for (s in c("", "_lower", "_upper")) net[[paste0(k, "100", s)]] <-
    100 * net[[paste0(k, s)]]
  cal <- tab(data.frame(model = models), setNames(as.data.frame(pt$cal), c("ICI", "E50", "E90")),
    getarr("cal"))
  curves <- tab(data.frame(day = 0:180), setNames(as.data.frame(pt$cur), gn), getarr("cur"))
  for (j in 1:3) curves[[paste0(gn[j], "_at_risk")]] <- aj(v[gr == j,])$nr
  rocs <- list()
  err <- auc <- numeric()
  for (j in 1:3) {
    n <- length(rocgrid[[j]]) + 1L
    mat <- vapply(bs, function(x) x$roc[[j]], numeric(n * 2 + 2))
    err[j] <- max(pt$roc[[j]][2 * n + 2], mat[2 * n + 2,])
    auc[j] <- pt$roc[[j]][2 * n + 1]
    rocs[[j]] <- tab(data.frame(model = models[j], cutoff = c(Inf, rocgrid[[j]])),
      matrix(pt$roc[[j]][1:(2 * n)], n, 2, dimnames = list(NULL, c("FPR", "TPR"))), array(mat[1:(2 * n),],
      c(n, 2, B)))
  }
  pairs <- do.call(rbind, lapply(list(c(1, 3), c(1, 2), c(3, 2)), function(a) {
    x <- T0$bootstrap$metrics["AUC", a,]
    data.frame(contrast = paste(models[a], collapse = "-"), estimate = -diff(T0$point$metrics["AUC", a]),
      t(interval(x[1,] - x[2,])), row.names = NULL)
  }))
  fail <- lapply(bs, "[[", "errors")
  res <- list(threshold_metrics = cl, risk_group_validation = group, decision_curve_extensions = net,
    calibration_errors = cal,
    risk_curves = curves, roc_coordinates = do.call(rbind, rocs), auc_pairs = pairs,
    auc_check = data.frame(models, auc, err))
  for (k in names(res)) csv(res[[k]], k)
  saveRDS(list(summary = res, point = pt, bootstrap = bs, errors = fail, cuts = cuts),
    dest("additional_performance.rds"))
}
