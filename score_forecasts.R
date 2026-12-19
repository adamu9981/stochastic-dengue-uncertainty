## =====================================================================
##  Scoring of the forecasts (Section 5)
##  Reads forecasts_mechanistic.csv and forecasts_benchmarks.csv and
##  computes, for every model:
##    WIS     weighted interval score (Bracher et al. 2021), on the count
##            scale and on the log scale, from the 50%, 80% and 95% intervals
##            and the median
##    MAE     absolute error of the median
##    cov50, cov95   empirical coverage of the 50% and 95% intervals
##  Output: scores_by_model.csv, scores_by_origin.csv, scores_annual.csv,
##          Fig_forecasts.pdf
## =====================================================================
library(tidyverse)

fc <- bind_rows(read_csv("forecasts_mechanistic.csv", show_col_types = FALSE),
                read_csv("forecasts_benchmarks.csv",  show_col_types = FALSE))

wis_one <- function(y, q) {
  ## q: named vector q0025, q010, q025, q050, q075, q090, q0975
  is <- function(l, u, a) (u - l) + 2/a * pmax(l - y, 0) + 2/a * pmax(y - u, 0)
  K <- 3
  (0.5 * abs(y - q["q050"]) +
     0.05/2 * is(q["q0025"], q["q0975"], 0.05) +
     0.20/2 * is(q["q010"],  q["q090"],  0.20) +
     0.50/2 * is(q["q025"],  q["q075"],  0.50)) / (K + 0.5)
}
qcols <- c("q0025","q010","q025","q050","q075","q090","q0975")

score <- function(d) {
  Q  <- as.matrix(d[, qcols])
  lQ <- log1p(Q)
  d$wis     <- sapply(seq_len(nrow(d)), function(i) wis_one(d$observed[i], Q[i, ]))
  d$wis_log <- sapply(seq_len(nrow(d)), function(i) wis_one(log1p(d$observed[i]), lQ[i, ]))
  d$ae      <- abs(d$observed - d$q050)
  d$in50    <- d$observed >= d$q025  & d$observed <= d$q075
  d$in95    <- d$observed >= d$q0025 & d$observed <= d$q0975
  d
}

monthly <- fc |> filter(month > 0) |> score()
annual  <- fc |> filter(month == 0) |> score()

## main comparison: the six complete seasons 2019-2024 (origins 2018-2023)
main <- monthly |> filter(origin <= 2023)
by_model <- main |> group_by(model) |>
  summarise(WIS = mean(wis), WIS_log = mean(wis_log), MAE = mean(ae),
            cov50 = mean(in50), cov95 = mean(in95), n = n(), .groups = "drop")
ref <- by_model$WIS[by_model$model == "seasonal naive"]
ref_log <- by_model$WIS_log[by_model$model == "seasonal naive"]
by_model <- by_model |> mutate(rel_WIS = WIS / ref, rel_WIS_log = WIS_log / ref_log) |>
  arrange(WIS_log)
print(by_model)
write_csv(by_model, "scores_by_model.csv")

by_origin <- monthly |> group_by(model, origin) |>
  summarise(WIS = mean(wis), WIS_log = mean(wis_log), MAE = mean(ae),
            cov95 = mean(in95), n = n(), .groups = "drop")
write_csv(by_origin, "scores_by_origin.csv")
print(by_origin |> select(model, origin, WIS_log) |>
        pivot_wider(names_from = model, values_from = WIS_log))

by_annual <- annual |> group_by(model) |>
  summarise(WIS = mean(wis), MAE = mean(ae), cov50 = mean(in50), cov95 = mean(in95),
            n = n(), .groups = "drop")
print(by_annual)
write_csv(annual |> select(model, origin, year, observed, q0025, q050, q0975, wis),
          "scores_annual.csv")

## short-horizon check: January-March 2025 (origin 2024)
print(monthly |> filter(origin == 2024) |> group_by(model) |>
        summarise(WIS_log = mean(wis_log), MAE = mean(ae), cov95 = mean(in95)))

## --- log-scale WIS by season, and season-block bootstrap of the differences
by_season <- monthly |> group_by(model, season = origin + 1) |>
  summarise(WIS_log = mean(wis_log), .groups = "drop") |>
  pivot_wider(names_from = model, values_from = WIS_log)
print(by_season)
write_csv(by_season, "scores_by_season.csv")
set.seed(1)
boot_diff <- function(a, b, B = 20000) {
  d <- main |> filter(model %in% c(a, b)) |>
    select(model, origin, year, month, wis_log) |>
    pivot_wider(names_from = model, values_from = wis_log) |>
    mutate(diff = .data[[a]] - .data[[b]])
  seasons <- unique(d$origin)
  stat <- replicate(B, {
    s <- sample(seasons, length(seasons), replace = TRUE)
    mean(unlist(lapply(s, function(o) d$diff[d$origin == o])))
  })
  c(mean = mean(d$diff), lo = unname(quantile(stat, 0.025)), hi = unname(quantile(stat, 0.975)))
}
print(rbind(
  "stochastic - SARIMA"          = boot_diff("mechanistic", "SARIMA"),
  "stochastic - seasonal naive"  = boot_diff("mechanistic", "seasonal naive"),
  "SARIMA - seasonal naive"      = boot_diff("SARIMA", "seasonal naive")))

## --- exploratory ensemble: equal-weight average of the predictive quantiles
##     of the stochastic model and SARIMA on the log scale (no fitted weights)
ens <- monthly |> filter(model %in% c("mechanistic", "SARIMA")) |>
  select(model, origin, year, month, horizon, observed, all_of(qcols)) |>
  pivot_longer(all_of(qcols), names_to = "q", values_to = "value") |>
  group_by(origin, year, month, horizon, observed, q) |>
  summarise(value = expm1(mean(log1p(value))), .groups = "drop") |>
  pivot_wider(names_from = q, values_from = value) |>
  mutate(model = "ensemble (exploratory)") |> score()
print(ens |> filter(origin <= 2023) |>
        summarise(WIS = mean(wis), WIS_log = mean(wis_log),
                  cov50 = mean(in50), cov95 = mean(in95)))

## --- further statistics quoted in Section 5.4 of the paper
##     (ensemble MAE, ensemble bootstrap, errors by horizon, bias of the median)
print(ens |> filter(origin <= 2023) |> summarise(MAE = mean(ae)))
main <- bind_rows(main, ens |> filter(origin <= 2023))
ens_season <- main |>
  filter(model %in% c("mechanistic", "SARIMA", "ensemble (exploratory)")) |>
  group_by(model, origin) |> summarise(WIS_log = mean(wis_log), .groups = "drop") |>
  pivot_wider(names_from = model, values_from = WIS_log)
cat("Seasons in which the ensemble beats the stochastic model:",
    sum(ens_season[["ensemble (exploratory)"]] < ens_season$mechanistic),
    " and SARIMA:", sum(ens_season[["ensemble (exploratory)"]] < ens_season$SARIMA), "\n")
print(rbind(
  "ensemble - stochastic" = boot_diff("ensemble (exploratory)", "mechanistic"),
  "ensemble - SARIMA"     = boot_diff("ensemble (exploratory)", "SARIMA")))
cat("Absolute error of the median on the log scale, by horizon (months):\n")
print(main |> filter(model %in% c("mechanistic", "SARIMA")) |>
        mutate(h = cut(horizon, c(0, 3, 6, 12), labels = c("1-3", "4-6", "7-12")),
               lae = abs(log1p(observed) - log1p(q050))) |>
        group_by(model, h) |> summarise(lae = mean(lae), .groups = "drop") |>
        pivot_wider(names_from = h, values_from = lae))
mech <- main |> filter(model == "mechanistic")
cat("Stochastic model: median below the observed count in",
    round(100 * mean(mech$q050 < mech$observed)), "% of months;",
    "geometric mean of observed / median =",
    round(exp(mean(log(mech$observed / mech$q050))), 2), "\n")

## --- figure: monthly forecasts of the stochastic model and SARIMA
fd <- monthly |> filter(model %in% c("mechanistic", "SARIMA")) |>
  mutate(date = as.Date(sprintf("%d-%02d-15", year, month)),
         panel = factor(ifelse(model == "mechanistic", "Stochastic model", "SARIMA"),
                        levels = c("Stochastic model", "SARIMA")))
obs <- read_csv("thailand_monthly_dengue_2010_2025.csv", show_col_types = FALSE) |>
  filter(month_start >= as.Date("2018-01-01"))
obs2 <- bind_rows(obs |> mutate(panel = "Stochastic model"),
                  obs |> mutate(panel = "SARIMA")) |>
  mutate(panel = factor(panel, levels = c("Stochastic model", "SARIMA")))
origin_lines <- data.frame(x = as.Date(sprintf("%d-12-31", 2018:2024)))

p <- ggplot() +
  geom_vline(data = origin_lines, aes(xintercept = x), colour = "grey75",
             linetype = "dotted", linewidth = 0.3) +
  geom_ribbon(data = fd, aes(date, ymin = q0025, ymax = q0975,
                             group = interaction(model, origin),
                             fill = "95% predictive interval"), alpha = 0.35) +
  geom_ribbon(data = fd, aes(date, ymin = q025, ymax = q075,
                             group = interaction(model, origin),
                             fill = "50% predictive interval"), alpha = 0.45) +
  geom_line(data = fd, aes(date, q050, group = interaction(model, origin),
                           colour = "Predictive median"), linewidth = 0.7) +
  geom_line(data = obs2, aes(month_start, cases, colour = "Notified cases"),
            linewidth = 0.35) +
  geom_point(data = obs2, aes(month_start, cases, colour = "Notified cases"),
             size = 0.8) +
  scale_fill_manual(name = NULL,
                    values = c("95% predictive interval" = "#9ecae1",
                               "50% predictive interval" = "#4292c6"),
                    breaks = c("95% predictive interval", "50% predictive interval")) +
  scale_colour_manual(name = NULL,
                      values = c("Predictive median" = "#08519c",
                                 "Notified cases" = "black"),
                      breaks = c("Predictive median", "Notified cases")) +
  guides(colour = guide_legend(override.aes = list(linetype = c(1, 1), shape = c(NA, 16),
                                                   linewidth = c(0.7, 0.35)))) +
  facet_wrap(~ panel, ncol = 1) +
  coord_cartesian(ylim = c(0, 60000)) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  labs(x = NULL, y = "Cases per month") +
  theme_bw() +
  theme(legend.position = "bottom", legend.box = "horizontal",
        strip.text = element_text(face = "bold"))
ggsave("Fig_forecasts.pdf", p, width = 8, height = 6.5)
cat("Saved scores_*.csv and Fig_forecasts.pdf\n")
