## =====================================================================
##  Benchmark forecasts for Section 5 (same rolling-origin design as
##  dengue_forecast.m): seasonal naive, SARIMA and a quantile random forest
##
##  Output: forecasts_benchmarks.csv, in the same format as
##  forecasts_mechanistic.csv (month = 0 rows are annual totals)
## =====================================================================
## install.packages(c("forecast", "ranger", "tidyverse"))
library(forecast)
library(ranger)
library(tidyverse)
set.seed(2030)

dat <- read_csv("thailand_monthly_dengue_2010_2025.csv",
                col_types = cols(month_start = col_date(), cases = col_double())) |>
  mutate(year = as.integer(format(month_start, "%Y")),
         month = as.integer(format(month_start, "%m")))
y <- dat$cases
origins <- 2018:2024
qlev <- c(0.025, 0.1, 0.25, 0.5, 0.75, 0.9, 0.975)
qnames <- c("q0025","q010","q025","q050","q075","q090","q0975")

make_rows <- function(model, o, tgt, Q, tot_q = NULL) {
  out <- data.frame(origin = o, year = dat$year[tgt], month = dat$month[tgt],
                    horizon = seq_along(tgt), observed = y[tgt], Q, model = model)
  names(out)[6:12] <- qnames
  if (!is.null(tot_q) && length(tgt) == 12) {
    tr <- data.frame(origin = o, year = o + 1, month = 0, horizon = 12,
                     observed = sum(y[tgt]), t(tot_q), model = model)
    names(tr)[6:12] <- qnames
    out <- rbind(out, tr)
  }
  out
}

rows <- list()
for (o in origins) {
  fit_idx <- which(dat$year <= o)
  tgt     <- which(dat$year == o + 1)
  H       <- length(tgt)
  ytr     <- y[fit_idx]
  ly      <- log1p(ytr)
  n       <- length(ytr)

  ## --- 1. seasonal naive: same month last year, with the empirical
  ##        distribution of year-on-year log changes in the training data
  e <- ly[13:n] - ly[1:(n - 12)]
  base <- ly[n - 12 + seq_len(H)]
  paths <- sapply(seq_len(H), function(h) expm1(base[h] + sample(e, 4000, replace = TRUE)))
  Q <- t(apply(paths, 2, quantile, probs = qlev))
  tot_q <- quantile(rowSums(paths), qlev)
  rows[[length(rows) + 1]] <- make_rows("seasonal naive", o, tgt, Q, tot_q)

  ## --- 2. SARIMA on log(1 + cases), orders chosen by AICc
  fit <- auto.arima(ts(ly, frequency = 12), seasonal = TRUE,
                    stepwise = FALSE, approximation = FALSE)
  sims <- replicate(4000, expm1(as.numeric(simulate(fit, nsim = H, future = TRUE))))
  sims <- pmax(sims, 0)
  if (H == 1) sims <- matrix(sims, nrow = 1)
  Q <- t(apply(sims, 1, quantile, probs = qlev))
  tot_q <- quantile(colSums(sims), qlev)
  rows[[length(rows) + 1]] <- make_rows("SARIMA", o, tgt, Q, tot_q)

  ## --- 3. quantile random forest, one model per horizon (direct strategy).
  ##        Predictors at time t: log cases at t, t-1 and t-2, log cases in
  ##        the same month a year before the target (t + h - 12), and the
  ##        calendar month of the target. Response: log cases at t + h.
  Q <- matrix(NA, H, length(qlev))
  for (h in seq_len(H)) {
    tt <- 12:(n - h)
    X <- data.frame(l0 = ly[tt], l1 = ly[tt - 1], l2 = ly[tt - 2], lseas = ly[tt + h - 12],
                    mon = factor(((tt + h - 1) %% 12) + 1, levels = 1:12),
                    resp = ly[tt + h])
    rf <- ranger(resp ~ ., data = X, quantreg = TRUE, num.trees = 1000,
                 min.node.size = 5)
    Xo <- data.frame(l0 = ly[n], l1 = ly[n - 1], l2 = ly[n - 2], lseas = ly[n + h - 12],
                     mon = factor(((n + h - 1) %% 12) + 1, levels = 1:12))
    Q[h, ] <- expm1(predict(rf, Xo, type = "quantiles", quantiles = qlev)$predictions)
  }
  rows[[length(rows) + 1]] <- make_rows("quantile random forest", o, tgt, Q)  # monthly only
  cat("Origin end of", o, "done\n")
}

out <- bind_rows(rows)
write_csv(out, "forecasts_benchmarks.csv")
cat("Saved forecasts_benchmarks.csv\n")
