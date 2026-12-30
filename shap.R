source("development.R", local = TRUE)

if (sys.nframe() == 0L) {
  cohort <- readRDS(dest("cohort.rds"))
  d <- subset(cohort, period == "Development")
  v <- subset(cohort, period == "Temporal")
  temporal <- readRDS(dest("temporal.rds"))
  stopifnot(nrow(d) == 716L, nrow(v) == 584L, identical(v$id, temporal$predictions$id))
  P <- as.matrix(temporal$predictions[c("spline", "stage", "clinical")])
  fits <- readRDS(dest("development.rds"))$fits
  m <- fits$spline
  vars <- m$pp$vars
  syn <- data.frame(age = c(45, 70), sex = c("Female", "Male"), marital = "Married", size = c(70, 150),
    stage = c("Localized", "Distant"), bone = "No", brain = "No", liver = c("No", "Yes"), lung = c("No",
    "Yes"))
  xx <- rbind(v[vars], syn[vars])
  pred <- predict_candidate(m, xx)
  stopifnot(identical(pred[1:584], P[, 1]), length(vars) == 9, length(m$model) == 24)

  # Keep both spline terms and the missing-size indicator with their parent variables.
  terms <- function(x) {
    z <- bake(m$pp, x)
    g <- sub("_.*", "", colnames(z))
    stopifnot(setequal(g, vars), sum(g == "size") == 3, sum(g == "age") == 2)
    vapply(vars, function(j) drop(z[, g == j, drop = FALSE] %*% m$model[-1][g == j]), numeric(nrow(x)))
  }
  X <- terms(xx)
  bg <- terms(d)
  base <- predict_candidate(m, d)
  link <- function(u) apply_calibrator(m$cal, plogis(m$model[1] + u))
  stopifnot(max(abs(link(rowSums(X)) - pred), abs(link(rowSums(bg)) - base)) < 1e-13)

  # Enumerate all coalitions and average on the calibrated probability scale.
  M <- as.matrix(expand.grid(rep(list(0:1), 9)))
  colnames(M) <- vars
  k <- rowSums(M)
  W <- sapply(1:9, function(j) ifelse(M[, j] == 1, 1, -1) / (9 * choose(8, k - M[, j])))
  sets <- c(list(full = seq_len(nrow(d))), setNames(lapply(shap_seeds, function(s) {
    set.seed(s)
    sample.int(nrow(d), 100)
  }), paste0("seed", shap_seeds)))
  wt <- vapply(sets, function(s) as.numeric(1:nrow(d) %in% s) / length(s), numeric(nrow(d)))
  baseline <- drop(crossprod(wt, base))
  omitted <- (1 - M) %*% t(bg)
  phi <- array(0, c(nrow(X), 9, 6), dimnames = list(NULL, vars, names(sets)))
  for (i in 1:nrow(X)) {
    a <- matrix(link(as.numeric(omitted + drop(M %*% X[i,]))), 512)
    val <- a %*% wt
    phi[i,,] <- crossprod(W, val)
  }
  err <- sweep(apply(phi, c(1, 3), sum), 2, baseline, "+") - pred
  stopifnot(max(abs(err)) < 1e-8)
  sh <- phi[1:584,, 1]
  imp <- apply(abs(phi[1:584,,]), c(2, 3), mean) * 100
  ranks <- apply(-imp, 2, rank)
  st <- data.frame(background = names(sets), baseline = baseline, rank_rho = cor(ranks)[, 1],
    max_error = apply(abs(err), 2, max), t(imp))
  s <- data.frame(variable = vars, rank = ranks[, 1], mean_absolute_pp = imp[, 1],
    mean_pp = colMeans(sh) * 100,
    t(apply(sh * 100, 2, quantile, c(0, .05, .25, .5, .75, .95, 1))), subset_min = apply(imp[, -1], 1, min),
    subset_max = apply(imp[, -1], 1, max),
    rank_min = apply(ranks, 1, min), rank_max = apply(ranks, 1, max))
  s <- s[order(s$rank),]
  csv(s, "shap_importance")
  csv(st, "shap_stability")
  ex <- data.frame(syn, baseline = baseline[[1]], risk = pred[585:586], error = err[585:586, 1],
    setNames(as.data.frame(phi[585:586,, 1] * 100), paste0(vars, "_pp")))
  csv(ex, "synthetic_examples")
  saveRDS(list(values = sh, backgrounds = sets, baseline = baseline, risks = pred[1:584], all_values = phi,
    errors = err, importance = s, stability = st, examples = ex,
    row_order = "temporal.rds predictions, then synthetic examples for all_values"),
    dest("shap_values.rds"))
}
