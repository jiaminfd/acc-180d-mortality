# Supply age in years and measured tumor size in mm. Use NA for unmeasured size.
predict_acc180 <- function(newdata) {
  h <- read.csv("parameters.csv", colClasses = "character", check.names = FALSE)
  theta <- setNames(as.numeric(h$value), h$term)
  lev <- list(sex = c("Female", "Male", "Unknown"),
    marital = c("Married", "Single", "Divorced", "Widowed", "Separated", "Partner", "Unknown"),
    stage = c("Localized", "Regional", "Distant", "Unknown"), bone = c("No", "Yes", "Unknown"),
    brain = c("No", "Yes", "Unknown"), liver = c("No", "Yes", "Unknown"), lung = c("No", "Yes", "Unknown"))
  stopifnot(is.data.frame(newdata), nrow(newdata) > 0, !anyDuplicated(names(newdata)),
    all(c("age", "size", names(lev)) %in% names(newdata)), is.numeric(newdata$age),
    all(is.finite(newdata$age) & newdata$age >= 18), is.numeric(newdata$size) || all(is.na(newdata$size)))
  age <- pmin(newdata$age, 85)
  size <- as.numeric(newdata$size)
  stopifnot(all(is.na(size) | (is.finite(size) & size >= 1 & size <= 300)))
  missing <- is.na(size)
  size[missing] <- theta[["size_median"]]
  spline <- function(x, key) {
    k <- theta[paste0(key, "_k", 1:3)]
    a <- k[[1]]
    b <- k[[2]]
    c <- k[[3]]
    (pmax(x - a, 0)^3 - (c - a) / (c - b) * pmax(x - b, 0)^3 + (b - a) / (c - b) * pmax(x - c, 0)^3) / (c -
      a)^2
  }
  X <- list(age = age, age_rcs = spline(age, "age"), size = size, size_rcs = spline(size, "size"),
    size_missing = as.numeric(missing))
  for (n in names(lev)) {
    val <- as.character(newdata[[n]])
    val[!val %in% lev[[n]]] <- "Unknown"
    for (k in lev[[n]][-1]) X[[paste0(n, "_", k)]] <- as.numeric(val == k)
  }
  r <- h[h$role == "ridge_slope",]
  stopifnot(nrow(r) == 23L, all(r$term %in% names(X)), !anyDuplicated(h$term))
  Z <- scale(do.call(cbind, X[r$term]), as.numeric(r$center), as.numeric(r$scale))
  q <- plogis(drop(cbind(1, Z) %*% c(theta[["base_intercept"]], as.numeric(r$value))))
  e <- theta[["epsilon"]]
  logodds <- qlogis(ifelse(q < e, e, ifelse(q > 1 - e, 1 - e, q)))
  as.numeric(plogis(theta[["calibration_intercept"]] + theta[["calibration_slope"]] * logodds))
}
