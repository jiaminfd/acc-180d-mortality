source("validation.R", local = TRUE)

# The omission analysis retains the primary splits and all three calibration options.
brain_analysis <- function() {
  s <- new.env(parent = environment())
  sys.source("development.R", envir = s)
  s$fields <- fields[names(fields) != "brain"]
  s$levels_fixed <- levels_fixed[names(levels_fixed) != "brain"]
  s$dev <- dev[setdiff(names(dev), "brain")]
  s$outer <- do.call(c, plan$outer)
  s$splits <- c(s$outer, list(plan$refit))
  s$inner <- function(b) do.call(c, b$inner)
  s$check_dev <- function(d) {
    stopifnot(nrow(d) > 0L, !anyDuplicated(d$id), !any("brain" %in% names(d)),
      all(d$period == "Development"), all(d$year %in% 2010:2017), all(d$id %in% plan$ids))
    validate_endpoint_data(d)
  }
  stopifnot(identical(s$grid_for("spline"), development$grids$spline), length(s$fields) == 8L,
    identical(names(s$fields), setdiff(development$fits$spline$pp$vars, "brain")))
  primary_oof <- subset(development$oof, family == "spline")
  stopifnot(nrow(primary_oof) == 7160L, !anyDuplicated(primary_oof[c("id", "replicate")]),
    all(primary_oof$id %in% plan$ids), all(table(primary_oof$id) == 10L))
  assert_probability(primary_oof$p, 7160L)
  parts <- vector("list", 50L)
  for (o in 1:50) {
    parts[[o]] <- s$one_outer("spline", o)
    a <- parts[[o]]$oof
    b <- primary_oof[primary_oof$replicate == (o - 1L) %/% 5L + 1L & primary_oof$fold == (o - 1L) %% 5L +
      1L,]
    stopifnot(identical(a$id, b$id), identical(a$w, b$w))
    assert_probability(a$p, nrow(b))
  }
  q <- s$bind_parts(parts, "oof")
  stopifnot(nrow(q) == 7160L, !anyDuplicated(q[c("id", "replicate")]),
    identical(q$id, primary_oof$id), identical(q$replicate, primary_oof$replicate),
    identical(q$fold, primary_oof$fold), identical(q$w, primary_oof$w))
  d <- s$take(plan$ids)
  scores <- lapply(1:10, function(r) {
    a <- q[q$replicate == r,]
    stopifnot(nrow(a) == 716L, setequal(a$id, d$id), sum(a$w == 0) == 5L)
    s$score_repeat(r, d, a[match(d$id, a$id),])
  })
  metrics <- s$bind_parts(scores, "metrics")
  stopifnot(nrow(metrics) == 10L, all(is.finite(as.matrix(metrics[, -1]))))
  avg <- colMeans(metrics[, -(1:2)])
  avg <- c(avg, sd_brier = sd(metrics$brier), se_brier = sd(metrics$brier) / sqrt(10))
  choices <- do.call(rbind, lapply(parts, function(z)
    data.frame(outer = z$split, z$choice, lambda = s$grid_for("spline")[[z$choice$grid]]$lambda,
    intercept = unname(z$calibration$coefficients[1]), slope = unname(z$calibration$coefficients[2]))))
  refit <- s$one_outer("spline", 51L)
  log <- rbind(s$bind_parts(parts, "fit_info"), refit$fit_info)
  stopifnot(all(log$finite & log$converged))
  ans <- list(oof = q, repeat_scores = metrics, summary = avg, diagnostics = scores, choices = choices,
    lambda_frequency = table(factor(choices$lambda, levels = c(1, .1, .01, .001))),
    calibration_frequency = table(factor(choices$method, levels = s$methods_cal)), refit = refit$choice,
    grid = s$grid_for("spline"), component_fit_info = log)
  f <- refit$fit
  vars <- f$pp$vars
  stopifnot(identical(vars, names(s$fields)), !("brain" %in% vars))
  dl <- s$predict_candidate(f, dev[vars])
  k <- quantile(protected_logit(dl), c(.1, .5, .9), type = 7, names = FALSE)
  stopifnot(length(unique(k)) == 3L)
  p <- s$predict_candidate(f, valid[vars])
  assert_probability(p, 584L)
  grid <- seq(min(p), max(p), length.out = 151L)
  X <- cbind(1, rcs_terms(protected_logit(grid), k))
  original <- reference$point$metrics[, "spline"]
  d <- valid[c("id", "time_days", "status", "early_censored", "y180")]
  pt <- sensitivity_scores(d, p, k, X, original)
  ref <- reference$bootstrap$metrics[, "spline",]
  boot <- vector("list", reference$B)
  for (i in seq_len(reference$B)) {
    ids <- ix[, i]
    z <- sensitivity_scores(d[ids,, drop = FALSE], p[ids], k, X, ref[, i])
    stopifnot(z$loss == reference$bootstrap$loss[i], abs(z$minG - reference$bootstrap$minG[i]) < 1e-12)
    boot[[i]] <- z
  }
  b <- vapply(boot, "[[", pt$metrics, "metrics")
  diff <- b - ref
  summary_table <- function(estimate, replicates) data.frame(metric = names(estimate),
    estimate = unname(estimate),
    t(apply(replicates, 1, interval)), row.names = NULL)
  scores <- summary_table(pt$metrics, b)
  paired <- summary_table(pt$metrics - original, diff)
  band <- data.frame(predicted = grid, estimate = pt$curve,
    t(apply(vapply(boot, "[[", pt$curve, "curve"), 1, interval)))
  stopifnot(all(scores$failed == 0), all(paired$failed == 0), all(band$failed == 0))
  diagnostics <- lapply(boot, "[[", "diagnostics")
  temporal <- list(predictions = data.frame(id = d$id, risk = p), point = pt,
    metrics = scores, primary = original, paired = paired, curve = band, knots = k, bootstrap = list(
    seed = reference$seed, B = reference$B, rng = reference$rng, metrics = b,
    differences = diff, diagnostics = diagnostics))
  csv(scores, "brain_metrics")
  csv(paired, "brain_paired")
  csv(as.data.frame(t(avg)), "brain_development")
  list(development = ans, fit = f, temporal = temporal, coefficients = coefficient_table(f))
}

sensitivity_scores <- function(d, p, k, X, original) {
  lab <- ipcw_labels(d)
  aj <- training_aj(d)$risk
  y <- lab$y
  w <- lab$raw_weights
  ok <- lab$known
  stopifnot(all(w[!ok] == 0), all(w[ok] > 0), all(y[d$status == 2] == 0), abs(aj - original["AJ"]) < 1e-12,
    abs(sum(w[ok] * y[ok]) / nrow(d) - aj) < 1e-10)
  z <- protected_logit(p)
  a <- safe_logit(matrix(1, nrow(d), 1), y, w, z)
  b <- safe_logit(cbind(1, z), y, w)
  cfit <- safe_logit(cbind(1, rcs_terms(z, k)), y, w)
  risk <- assert_probability(plogis(drop(X %*% cfit$coefficients)))
  m <- setNames(c(sum(w[ok] * (y[ok] - p[ok])^2) / nrow(d), auc180(y, w, p),
    a$coefficients[1], b$coefficients[1:2], aj / mean(p), mean(p), aj), names(original))
  stopifnot(all(is.finite(m)))
  list(metrics = m, curve = risk, minG = censor_survival(lab$censoring, 180), loss = sum(!ok),
    diagnostics = list(intercept = a$fit_info, joint = b$fit_info, curve = cfit$fit_info))
}

coefficient_table <- function(fit) {
  slopes <- function(x) setNames(x$model, c("(Intercept)", x$pp$active))
  main <- slopes(development$fits$spline)
  alt <- slopes(fit)
  stopifnot(identical(setdiff(names(main), names(alt)), c("brain_Yes", "brain_Unknown")),
    !length(setdiff(names(alt), names(main))))
  data.frame(term = names(main), primary = unname(main), omitted = unname(alt[names(main)]),
    change = unname(alt[names(main)] - main))
}

treatment_levels <- list(surgery = c("documented_no", "recorded", "unknown"),
  radiotherapy = c("none_or_unknown", "recorded", "refused", "recommended_unknown"),
  chemotherapy = c("no_or_unknown", "recorded"))
treatment_sources <- c(surgery = "RX Summ--Surg Prim Site (1998-2022) | Reason no cancer-directed surgery",
  radiotherapy = "Radiation recode", chemotherapy = "Chemotherapy recode (yes, no/unk)")

# First-course treatment is used only in the retrospective analysis.
code_treatment <- function(cohort) {
  a <- read.csv(raw_path, fileEncoding = "UTF-8-BOM", colClasses = "character", check.names = FALSE,
    na.strings = character(), comment.char = "", fill = FALSE, blank.lines.skip = FALSE)
  id <- trimws(a[["Patient ID"]])
  key <- match(id, unique(id))
  year <- parse_integer(a[["Year of diagnosis"]])
  sq <- a[["Sequence number"]]
  seqno <- parse_integer(sub("^(\\d+)(st|nd|rd|th).*", "\\1", sq))
  seqno[sq == "One primary only"] <- 0
  record <- parse_integer(a[["Record number recode"]])
  o <- order(year, seqno, record)
  i <- o[match(paste(cohort$id, cohort$year), paste(key[o], year[o]))]
  stopifnot(!anyNA(i), !anyDuplicated(i), identical(key[i], cohort$id),
    all(year[i] == cohort$year), all(diff(i) > 0))
  raw <- a[i,, drop = FALSE]
  stopifnot(all(raw[[fields["sex"]]] == cohort$sex),
    all(as.integer(substr(raw[[fields["age"]]], 1, 2)) == cohort$age),
    all(raw[["Type of Reporting Source"]] %in% setdiff(unique(a[["Type of Reporting Source"]]),
    c("Autopsy only", "Death certificate only"))))
  for (v in organs) stopifnot(all(raw[[fields[v]]] == cohort[[v]]))
  site <- "RX Summ--Surg Prim Site (1998-2022)"
  next_site <- "RX Summ--Surg Prim Site 2023 (2023+)"
  reason <- "Reason no cancer-directed surgery"
  rad <- "Radiation recode"
  chemo <- "Chemotherapy recode (yes, no/unk)"
  stopifnot(all(c(site, next_site, reason, rad, chemo) %in% names(raw)),
    all(raw[[next_site]] == "Blank(s)"))
  # Character labels are exact export strings. Dictionary codes for recodes are from SEER.
  rx <- c("0" = "Surgery performed", "1" = "Not recommended",
    "2" = "Not recommended, contraindicated due to other cond; autopsy only (1973-2002)",
    "5" = "Not performed, patient died prior to recommended surgery",
    "6" = "Recommended but not performed, unknown reason",
    "7" = "Recommended but not performed, patient refused", "8" = "Recommended, unknown if performed",
    "9" = "Unknown; death certificate; or autopsy only (2003+)")
  rt <- c("0" = "None/Unknown", "1" = "Beam radiation", "3" = "Radioisotopes (1988+)",
    "5" = "Radiation, NOS  method or source not specified", "7" = "Refused (1988+)",
    "8" = "Recommended, unknown if administered")
  ct <- c("0" = "No/Unknown", "1" = "Yes")
  procedure <- c("00" = "No procedure recorded, check reason", "20" = "Local excision NOS",
    "25" = "Laser excision", "27" = "Excisional biopsy", "30" = "Simple or partial removal",
    "40" = "Total removal", "50" = "Debulking", "60" = "Radical surgery",
    "90" = "Surgery NOS", "99" = "Unknown surgery status")
  surg <- c("recorded", "documented_no", "unknown")
  sl <- setNames(surg[c(1, 2, 2, 2, 2, 2, 3, 3)], names(rx))
  rl <- setNames(c("none_or_unknown", rep("recorded", 3), "refused", "recommended_unknown"), names(rt))
  cl <- setNames(c("no_or_unknown", "recorded"), names(ct))
  decode <- function(field, dict) {
    z <- names(dict)[match(raw[[field]], dict)]
    stopifnot(!anyNA(z), !anyDuplicated(dict))
    z
  }
  p <- raw[[site]]
  r <- decode(reason, rx)
  a1 <- decode(rad, rt)
  a2 <- decode(chemo, ct)
  stopifnot(all(p %in% names(procedure)), all((p == "99") == (r == "9")),
    all((p == "00") == r %in% c("1", "2", "5", "6", "7", "8")),
    all((!p %in% c("00", "99")) == (r == "0")))
  levels_out <- list(surgery = unname(sl[r]), radiotherapy = unname(rl[a1]), chemotherapy = unname(cl[a2]))
  z <- as.data.frame(levels_out)
  for (v in names(treatment_levels)) stopifnot(setequal(z[[v]], treatment_levels[[v]]))
  z
}

# Tune the ridge penalty with joint recalibration in every split.
treatment_analysis <- function() {
  tx <- list(data = code_treatment(cohort))
  s <- new.env(parent = environment())
  sys.source("development.R", envir = s)
  s$fields <- c(fields, treatment_sources)
  s$levels_fixed <- c(levels_fixed, treatment_levels)
  s$dev <- cbind(dev, tx$data[match(dev$id, cohort$id),, drop = FALSE])
  s$outer <- do.call(c, plan$outer)
  s$splits <- c(s$outer, list(plan$refit))
  s$inner <- function(b) do.call(c, b$inner)
  s$check_dev <- function(d) {
    stopifnot(nrow(d) > 0L, !anyDuplicated(d$id), all(d$period == "Development"),
      all(d$year %in% 2010:2017), all(d$id %in% plan$ids))
    validate_endpoint_data(d)
  }
  s$normalize_cat <- function(x, allowed) {
    x <- as.character(x)
    if (!"Unknown" %in% allowed) stopifnot(all(x %in% allowed))
    x[!x %in% allowed] <- "Unknown"
    x
  }
  gr <- s$grid_for("spline")
  stopifnot(identical(gr, development$grids$spline), identical(vapply(gr, "[[", 0, "lambda"), c(1, .1, .01,
    .001)),
    identical(names(fields), development$fits$spline$pp$vars), identical(levels_fixed,
    development$fits$spline$pp$levels))
  original_oof <- subset(development$oof, family == "spline")
  stopifnot(nrow(original_oof) == 7160L, !anyDuplicated(original_oof[c("id", "replicate")]),
    all(table(original_oof$id) == 10L), all(original_oof$id %in% plan$ids))

  one_outer <- function(f, o) {
    methods_cal <- "intercept_slope"
    stopifnot(f == "spline")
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
    pr <- array(NA_real_, c(nrow(pool), 3L, length(grid), 1L))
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
    for (r in 1:3) scores[[paste0("repeat", r)]] <- vapply(scores$grid, function(g)
      brier(pool$y180, pr[, r, g, 1], wt[, r]), 0)
    scores$brier <- apply(scores[3:5], 1, mean)
    scores$lambda <- vapply(grid, "[[", 0, "lambda")
    stopifnot(all(is.finite(scores$brier)))
    pick <- scores[which.min(scores$brier),]
    v <- if (!full) take(b$assess) else NULL
    out <- run_grid(b, pool, v, 0L, pick$grid, pick$method)
    fit_info <- do.call(rbind, lapply(log, as.data.frame, stringsAsFactors = FALSE))
    rownames(fit_info) <- NULL
    expected_n <- length(grid) * 9L + 1L
    stopifnot(all(fit_info$component == "intercept_slope"))
    stopifnot(nrow(fit_info) == expected_n, all(fit_info$converged & fit_info$finite))
    meta <- list(inner_scores = cbind(outer = o, scores), family = f, split = o, choice = pick,
      calibration = out$cal, fit_info = fit_info)
    if (full) return(c(meta, list(fit = out)))
    c(meta, list(oof = data.frame(family = f, replicate = (o - 1L) %/% 5L + 1L, fold = (o - 1L) %% 5L + 1L,
      id = v$id, p = out$p, w = eval_weights(pool, v))))
  }

  environment(one_outer) <- s

  parts <- vector("list", 50)
  for (o in 1:50) {
    parts[[o]] <- one_outer("spline", o)
    a <- parts[[o]]$oof
    b <- subset(original_oof, replicate == (o - 1) %/% 5 + 1 & fold == (o - 1) %% 5 + 1)
    stopifnot(identical(a$id, b$id), identical(a$w, b$w))
    assert_probability(a$p, nrow(b))
  }
  q <- s$bind_parts(parts, "oof")
  y <- function(d, k) d$y180[match(k, d$id)]
  stopifnot(nrow(q) == 7160L, !anyDuplicated(q[c("id", "replicate")]),
    all(vapply(c("id", "replicate", "fold", "w"), function(k) identical(q[[k]], original_oof[[k]]), TRUE)),
    identical(y(s$dev, q$id), y(dev, original_oof$id)), !any(q$id %in% valid$id))
  q$y180 <- y(s$dev, q$id)
  d <- s$take(plan$ids)
  score <- lapply(1:10, function(r) {
    a <- q[q$replicate == r,]
    stopifnot(nrow(a) == 716L, setequal(a$id, d$id), sum(a$w == 0) == 5L, sum(is.na(a$y180)) == 5L)
    s$score_repeat(r, d, a[match(d$id, a$id),])
  })
  metrics <- s$bind_parts(score, "metrics")
  orig <- subset(development$repeat_scores, family == "spline")
  orig <- orig[match(metrics$replicate, orig$replicate),]
  stopifnot(identical(orig$replicate, metrics$replicate), all(is.finite(as.matrix(metrics[, -1]))))
  delta <- metrics[-(1:2)] - orig[-(1:2)]
  summary <- function(m) c(colMeans(m), sd_brier = sd(m$brier), se_brier = sd(m$brier) / sqrt(10))
  avg <- rbind(primary = summary(orig[-(1:2)]), augmented = summary(metrics[-(1:2)]),
    difference = summary(delta))
  choices <- do.call(rbind, lapply(parts, function(z)
    data.frame(outer = z$split, z$choice, intercept = unname(z$calibration$coefficients[1]),
    slope = unname(z$calibration$coefficients[2]))))
  refit <- one_outer("spline", 51L)
  fit_info <- rbind(s$bind_parts(parts, "fit_info"), refit$fit_info)
  scores <- rbind(s$bind_parts(parts, "inner_scores"), refit$inner_scores)
  stopifnot(nrow(fit_info) == 51L * 37L, all(fit_info$converged & fit_info$finite), nrow(scores) == 204L,
    all(vapply(split(scores, scores$outer), function(z) which.min(z$brier), 1L) ==
    c(choices$grid, refit$choice$grid)))
  obj <- list(oof = q, repeat_scores = metrics, primary = orig,
    differences = cbind(replicate = metrics$replicate, delta),
    summary = avg, diagnostics = score, choices = choices, inner_scores = scores, refit = refit$choice,
    lambda_frequency = table(factor(choices$lambda, levels = c(1, .1, .01, .001))),
    component_fit_info = fit_info,
    grid = gr)
  f <- refit$fit
  vars <- f$pp$vars
  pr <- s$predict_candidate(f, s$dev[vars])
  knots <- list(primary = reference$knots$spline,
    augmented = quantile(protected_logit(pr), c(.1, .5, .9), type = 7, names = FALSE))
  v <- cbind(valid[names(fields)], tx$data[match(valid$id, cohort$id),, drop = FALSE])
  stopifnot(identical(names(v), vars))
  p <- s$predict_candidate(f, v)
  assert_probability(p, 584L)
  P <- cbind(primary = reference$predictions$spline, augmented = p)
  grids <- lapply(names(knots), function(j) if (length(unique(knots[[j]])) < 3L) sort(unique(P[, j]))
    else seq(min(P[, j]), max(P[, j]), length.out = 151L))
  d <- valid[c("id", "time_days", "status", "early_censored", "y180")]
  pt <- evaluate_treatment(d, P, knots, grids, TRUE)
  stopifnot(all(is.finite(pt$metrics)), identical(pt$metrics[, 1], reference$point$metrics[, "spline"]),
    identical(pt$curves$primary, reference$point$curves$spline))
  boot <- vector("list", reference$B)
  for (i in seq_len(reference$B)) {
    ids <- ix[, i]
    z <- evaluate_treatment(d[ids,, drop = FALSE], P[ids,, drop = FALSE], knots, grids)
    stopifnot(identical(z$metrics[, 1], reference$bootstrap$metrics[, "spline", i]),
      z$loss == reference$bootstrap$loss[i], z$minG == reference$bootstrap$minG[i])
    boot[[i]] <- z
  }
  b <- vapply(boot, function(z) z$metrics[, 2], pt$metrics[, 2])
  ref <- vapply(boot, function(z) z$metrics[, 1], pt$metrics[, 1])
  delta <- b - ref
  summarize <- function(est, reps) data.frame(metric = names(est), estimate = unname(est),
    t(apply(reps, 1, interval)), row.names = NULL)
  metrics <- summarize(pt$metrics[, 2], b)
  base <- summarize(pt$metrics[, 1], ref)
  paired <- summarize(pt$metrics[, 2] - pt$metrics[, 1], delta)
  curves <- lapply(1:2, function(j) {
    vals <- vapply(boot, function(z) z$curves[[j]], pt$curves[[j]])
    list(values = vals, summary = data.frame(predicted = grids[[j]], estimate = pt$curves[[j]],
      t(apply(vals, 1, interval))))
  })
  names(curves) <- names(knots)
  failures <- c(metrics$failed, base$failed, paired$failed, unlist(lapply(curves,
    function(x) x$summary$failed)))
  stopifnot(max(failures) <= .05 * reference$B)
  diagnostics <- vapply(boot, "[[", pt$diagnostics, "diagnostics")
  temporal <- list(predictions = data.frame(id = d$id, risk = p), point = pt, metrics = metrics,
    primary = base, paired = paired, knots = knots, curve = curves$augmented$summary,
    primary_curve = curves$primary$summary, bootstrap = list(seed = reference$seed, B = reference$B,
    rng = reference$rng, metrics = b, primary = ref, differences = delta,
    curves = curves$augmented$values, diagnostics = diagnostics, errors = lapply(boot, "[[", "errors"),
    loss = vapply(boot, "[[", 0, "loss"), minG = vapply(boot, "[[", 0, "minG")))
  coef <- data.frame(term = c("(Intercept)", f$pp$active), coefficient = f$model,
    center = c(NA, f$pp$center), scale = c(NA, f$pp$scale), row.names = NULL)
  summary <- obj$summary
  series <- c("primary", "augmented", "augmented_minus_primary")
  dm <- do.call(rbind, lapply(1:3, function(j) data.frame(period = "Development_OOF", series = series[j],
    metric = rownames(b), estimate = summary[j, 1:8], lower = NA_real_, upper = NA_real_,
    valid = NA_integer_,
    failed = NA_integer_, repeat_SD = c(summary[j, 9], rep(NA_real_, 7)), repeat_SE = c(summary[j, 10],
    rep(NA_real_, 7)),
    row.names = NULL)))
  tm <- do.call(rbind, lapply(1:3, function(j) data.frame(period = "Temporal", series = series[j],
    list(base, metrics, paired)[[j]], repeat_SD = NA_real_, repeat_SE = NA_real_)))
  table_out <- rbind(dm, tm)
  table_out$series[table_out$metric == "AJ" & table_out$series == "primary"] <- "cohort"
  table_out <- subset(table_out, metric != "AJ" | series == "cohort")
  csv(table_out, "treatment_augmented_metrics")
  csv(paired, "treatment_paired")
  list(development = obj, fit = f, coefficients = coef, temporal = temporal)
}

evaluate_treatment <- function(d, P, knots, grids, point = FALSE) {
  models <- c("primary", "augmented")
  n <- nrow(d)
  lab <- ipcw_labels(d)
  w <- lab$raw_weights
  y <- lab$y
  aj <- training_aj(d)
  stopifnot(all(w[d$early_censored] == 0), all(w[!d$early_censored] > 0), all(y[d$status == 2] == 0),
    abs(sum(w[lab$known] * y[lab$known]) / n - aj$risk) < 1e-10, abs(sum(w) / n - 1) < 1e-10)
  metrics <- matrix(NA_real_, 8, 2, dimnames = list(c("Brier", "AUC", "intercept", "joint_intercept",
    "slope", "OE", "mean_risk", "AJ"), models))
  status <- matrix("undefined", 3, 2, dimnames = list(c("intercept", "joint", "curve"), models))
  curves <- vector("list", 2L)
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
  list(metrics = metrics, curves = curves, diagnostics = status, errors = errors,
    minG = censor_survival(lab$censoring, 180), loss = sum(d$early_censored))
}

if (sys.nframe() == 0L) {
  load_packages(c(logistic_packages, "glmnet"))
  cohort <- readRDS(dest("cohort.rds"))
  dev <- subset(cohort, year %in% 2010:2017)
  valid <- subset(cohort, year %in% 2018:2022)
  plan <- readRDS(dest("resampling.rds"))
  development <- readRDS(dest("development.rds"))
  reference <- readRDS(dest("temporal.rds"))
  ix <- reference$draws
  stopifnot(identical(valid$id, reference$predictions$id), identical(dim(ix), c(nrow(valid), B)))
  saveRDS(brain_analysis(), dest("brain_sensitivity.rds"))
  saveRDS(treatment_analysis(), dest("treatment_augmented.rds"))
}
