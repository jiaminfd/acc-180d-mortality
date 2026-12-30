source("config.R", local = TRUE)

build_cohort <- function() {
  a <- read.csv(raw_path, fileEncoding = "UTF-8-BOM", colClasses = "character", check.names = FALSE,
    na.strings = character(), comment.char = "", fill = FALSE, blank.lines.skip = FALSE)
  stopifnot(!anyDuplicated(names(a)), all(fields %in% names(a)))
  id <- trimws(a[["Patient ID"]])
  year <- parse_integer(a[["Year of diagnosis"]])
  rec <- parse_integer(a[["Record number recode"]])
  sq <- a[["Sequence number"]]
  seqno <- parse_integer(sub("^(\\d+)(st|nd|rd|th).*", "\\1", sq))
  seqno[sq == "One primary only"] <- 0
  stopifnot(all(nzchar(id)), !anyNA(year), !anyNA(rec), !anyNA(seqno))
  age_raw <- a[[fields["age"]]]
  age <- parse_integer(sub(" years$", "", age_raw))
  top <- age_raw == "85+ years"
  age[top] <- 85
  stopifnot(all(is.na(age) | age <= 85))
  days <- parse_integer(a[["Survival Days"]])
  cause <- classify_cause(a[["Vital status recode (study cutoff used)"]],
    a[["SEER cause-specific death classification"]], a[["SEER other cause of death classification"]])
  ep <- make_endpoint(days, cause)
  report <- a[["Type of Reporting Source"]]
  n <- nrow(a)
  keep <- rep(TRUE, n)
  flow <- data.frame(step = "Raw", excluded = 0L, records = n, patients = length(unique(id)))
  screen <- function(label, ok) {
    stopifnot(length(ok) == n, !anyNA(ok))
    removed <- sum(keep & !ok)
    keep <<- keep & ok
    flow <<- rbind(flow, data.frame(step = label, excluded = removed, records = sum(keep),
      patients = length(unique(id[keep]))))
  }
  screen("Adrenal primary", grepl("^C74\\.[09]-", a[["Primary Site - labeled"]]))
  screen("Malignant ACC 8370/3", a[["Histologic Type ICD-O-3"]] == "8370" &
    a[["Behavior code ICD-O-3"]] == "Malignant" & grepl("^8370/3:", a[["ICD-O-3 Hist/behav"]]))
  screen("Year 2010-2022", year %in% 2010:2022)
  screen("Adult", !is.na(age) & age >= 18)
  screen("Exclude autopsy only", report != "Autopsy only")
  screen("Exclude death certificate only", report != "Death certificate only")
  screen("Valid official days", !ep$invalid_days)
  screen("Coherent vital and cause codes", !ep$contradiction)
  screen("Evaluable cause through day 180", !ep$unknown_cause_early)
  ix <- which(keep)
  ix <- ix[order(year[ix], seqno[ix], rec[ix])]
  stopifnot(!anyDuplicated(data.frame(id, year, seqno, rec)[ix,]))
  first <- ix[!duplicated(id[ix])]
  screen("First eligible record", seq_len(n) %in% first)
  ix <- which(keep)
  x <- a[ix, fields]
  names(x) <- names(fields)
  st <- c("Localized only" = "Localized", "Regional by direct extension only" = "Regional",
    "Regional by both direct extension and lymph node involvement" = "Regional",
    "Regional lymph nodes involved only" = "Regional", "Distant site(s)/node(s) involved" = "Distant",
    "Unknown/unstaged/unspecified/DCO" = "Unknown")
  mar <- c("Married (including common law)" = "Married", "Single (never married)" = "Single",
    "Unmarried or Domestic Partner" = "Partner", "Divorced" = "Divorced", "Widowed" = "Widowed",
    "Separated" = "Separated", "Unknown" = "Unknown")
  size <- map_size(x$size)
  stopifnot(!any(size$tumor_size_status == "Unrecognized"))
  d <- data.frame(id = match(id[ix], unique(id)), year = year[ix],
    period = ifelse(year[ix] <= 2017, "Development", "Temporal"),
    age = age[ix], top85 = top[ix], sex = x$sex, marital = unname(mar[x$marital]),
    size = size$tumor_size_mm, size_code = size$tumor_size_status, stage = unname(st[x$stage]), x[organs],
    days = days[ix], cause = cause[ix], ep[ix, c("time_days", "status", "early_censored", "y180")],
    row.names = NULL)
  for (v in names(levels_fixed)) {
    blank <- x[[v]] %in% c("", "Blank(s)")
    stopifnot(all(blank | d[[v]] %in% levels_fixed[[v]]))
    d[[v]] <- normalize_cat(d[[v]], levels_fixed[[v]])
  }
  validate_endpoint_data(d)
  stopifnot(!anyDuplicated(d$id), all(ep$eligible[ix]), all(d$time_days == pmin(180, d$days)),
    all(d$status == ifelse(d$days > 180, 0L, match(d$cause, c("alive", "acc", "other")) - 1L)),
    all(d$early_censored == (d$cause == "alive" & d$days < 180)), setequal(d$year, 2010:2022))
  list(d = d, flow = flow)
}

# Stratify by 180-day ACC death within development patients.
make_plan <- function(d) {
  stopifnot(nrow(d) > 0, all(d$period == "Development"), all(d$year %in% 2010:2017),
    !anyDuplicated(d$id), !anyNA(d$id))
  ids <- sort(d$id)
  strata <- as.integer(d$status[match(ids, d$id)] == 1)
  names(strata) <- ids
  seed <- master_seed
  split_ids <- function(pool, k) {
    seed <<- seed + 1L
    y <- strata[as.character(pool)]
    g <- grouped_folds(pool, y, k, seed)
    stopifnot(setequal(g, seq_len(k)), all(apply(table(g, y), 2, function(t) diff(range(t)) <= 1)))
    lapply(seq_len(k), function(j) list(train = pool[g != j], assess = pool[g == j]))
  }
  tuning <- function(pool) {
    folds <- lapply(1:3, function(r) lapply(split_ids(pool, 3L), function(b) {
      b$calibration <- split_ids(b$train, 3L)
      b
    }))
    list(inner = folds, calibration = split_ids(pool, 3L))
  }
  outer <- lapply(1:10, function(r) lapply(split_ids(ids, 5L), function(b) {
    c(b, tuning(b$train))
  }))
  list(seed = master_seed, last_seed = seed, ids = ids, outer = outer, refit = tuning(ids))
}

validate_plan <- function(plan, d) {
  ids <- sort(d$id[d$period == "Development"])
  stopifnot(identical(plan$ids, ids), length(plan$outer) == 10L,
    !any(ids %in% d$id[d$period == "Temporal"]))
  check <- function(splits, pool, k) {
    stopifnot(length(splits) == k, identical(sort(unlist(lapply(splits, "[[", "assess"))), pool))
    for (b in splits) stopifnot(identical(sort(c(b$train, b$assess)), pool),
      !any(b$train %in% b$assess), length(b$assess) > 0)
  }
  nested <- function(b, pool) {
    stopifnot(length(b$inner) == 3L)
    check(b$calibration, pool, 3L)
    for (r in b$inner) {
      check(r, pool, 3L)
      for (i in r) check(i$calibration, i$train, 3L)
    }
  }
  for (r in plan$outer) {
    check(r, ids, 5L)
    for (b in r) nested(b, b$train)
  }
  nested(plan$refit, ids)
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  if (!file.exists(raw_path)) stop("Missing case listing: ", raw_path)
  study <- build_cohort()
  dev <- subset(study$d, period == "Development")
  plan <- make_plan(dev)
  validate_plan(plan, study$d)
  dir.create("results", showWarnings = FALSE)
  csv(study$flow, "cohort_flow")
  saveRDS(study$d, dest("cohort.rds"))
  saveRDS(plan, dest("resampling.rds"))
}
