# Regenerates the figures in figures/ (used in the README).
# Run from the repository root:  Rscript R/make_figures.R
# Needs data/raw/Karadi-Jaronski-Data/ for the spread comparison.
suppressMessages({library(dplyr); library(readr); library(ggplot2)})
source("R/proxy_svar.R")

B <- 1000; H <- 36; shock <- 0.25; policy <- "de1y"
d  <- read_csv("data/data_var.csv", show_col_types = FALSE)
jk <- read_csv("data/raw/jk_shocks_ecb_m.csv", show_col_types = FALSE) |>
  mutate(date = as.Date(sprintf("%d-%02d-01", year, month))) |>
  dplyr::select(date, pc1_hf, MP_pm)
d <- d |> left_join(jk, by = "date")

run_spec <- function(df, spread, instrument, label, p = 12) {
  Y <- as.matrix(df[, c("IP", "HICP", "de1y", "eurostoxx50", spread)])
  colnames(Y)[5] <- "spread"
  e <- proxy_svar(Y, df[[instrument]], policy, p, H = H, shock = shock)
  irf_table(e, bootstrap_svar(e, B = B, method = "mbb", seed = 123)) |> mutate(spec = label)
}
plot_compare <- function(tab, title, single = FALSE) {
  g <- ggplot(tab, aes(horizon, estimate))
  g <- if (single) {
    g + geom_ribbon(aes(ymin = lo90, ymax = hi90), fill = "grey85") +
      geom_ribbon(aes(ymin = lo68, ymax = hi68), fill = "grey65") +
      geom_line(colour = "firebrick", linewidth = 0.8)
  } else {
    g + geom_ribbon(aes(ymin = lo68, ymax = hi68, fill = spec), alpha = 0.15) +
      geom_line(aes(colour = spec), linewidth = 0.8)
  }
  g + geom_hline(yintercept = 0, linetype = "dashed") +
    facet_wrap(~ variable, scales = "free_y", ncol = 2) +
    labs(title = title, x = "Months", y = NULL, colour = NULL, fill = NULL,
         subtitle = if (single) "68% and 90% moving block bootstrap bands" else "68% moving block bootstrap bands") +
    theme_minimal() + theme(legend.position = "bottom")
}

base <- run_spec(d, "corp_spread", "ois_1y", "OIS 1Y")
ggsave("figures/irf_p12.png", width = 10, height = 9, dpi = 110,
       plot_compare(base, "25bp monetary policy shock, VAR(12), 1999-2025 (instrument: 1y OIS surprise)", single = TRUE))

info <- bind_rows(
  base |> mutate(spec = "OIS 1Y surprise (baseline)"),
  run_spec(d, "corp_spread", "pc1_hf", "JK policy surprise (pc1)"),
  run_spec(d, "corp_spread", "MP_pm",  "JK pure monetary policy shock (MP_pm)"))
ggsave("figures/info_effect.png", width = 10, height = 9, dpi = 110,
       plot_compare(info, "25bp shock, VAR(12), 1999-2025: removing the information effect"))

jk_file <- "data/raw/Karadi-Jaronski-Data/data/data_var/us_ea_variables_shocks/ea_variables.csv"
if (file.exists(jk_file)) {
  bbb <- read_csv(jk_file, show_col_types = FALSE) |>
    mutate(date = as.Date(sprintf("%d-%02d-01", year, month))) |>
    dplyr::select(date, bbb_oas = ea_bbb_oas_all_fred)
  d16 <- d |> left_join(bbb, by = "date") |> filter(date <= as.Date("2016-12-01"))
  sp <- bind_rows(run_spec(d16, "corp_spread", "ois_1y", "German corporate spread (Bundesbank)"),
                  run_spec(d16, "bbb_oas", "ois_1y", "Euro BBB OAS (JK 2020 / FRED)"))
  ggsave("figures/robust_spread.png", width = 10, height = 9, dpi = 110,
         plot_compare(sp, "25bp shock, VAR(12), 1999-2016: German corporate spread vs euro BBB OAS"))
}
# VAR vs local projections (Robustness 5)
Y <- as.matrix(d[, c("IP", "HICP", "de1y", "eurostoxx50", "corp_spread")])
lp_compare <- function(inst, label) {
  e  <- proxy_svar(Y, d[[inst]], policy, 12, H = H, shock = shock)
  bt <- bootstrap_svar(e, B = B, method = "mbb", seed = 123, keep_data = TRUE)
  bind_rows(irf_table(e, bt) |> mutate(method = "VAR"),
            irf_table(e, lp_bootstrap(e, bt)) |> mutate(method = "Local projection")) |>
    mutate(instrument = label)
}
lp_tab <- bind_rows(lp_compare("ois_1y", "OIS 1Y surprise"),
                    lp_compare("MP_pm", "JK pure monetary policy shock (MP_pm)"))
g <- ggplot(lp_tab, aes(horizon, estimate, colour = method, fill = method)) +
  geom_ribbon(aes(ymin = lo68, ymax = hi68), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.8) + geom_hline(yintercept = 0, linetype = "dashed") +
  facet_grid(variable ~ instrument, scales = "free_y") +
  labs(title = "VAR vs local projections, 25bp shock, 12 lags, 1999-2025",
       subtitle = "68% moving block bootstrap bands", x = "Months", y = NULL, colour = NULL, fill = NULL) +
  theme_minimal() + theme(legend.position = "bottom")
ggsave("figures/lp_vs_var.png", g, width = 10, height = 12, dpi = 110)

# Anderson-Rubin sets vs bootstrap (Robustness 6) and LP-IV (Robustness 7)
ar_lpiv <- lapply(c("ois_1y", "MP_pm"), \(inst) {
  label <- if (inst == "ois_1y") "OIS 1Y surprise" else "JK pure monetary policy shock (MP_pm)"
  e  <- proxy_svar(Y, d[[inst]], policy, 12, H = H, shock = shock)
  bt <- bootstrap_svar(e, B = B, method = "mbb", seed = 123)
  ar <- ar_confidence_set(e)
  li <- lp_iv(Y, d[[inst]], policy, 12, H = H, shock = shock)
  list(ar = irf_table(e, bt) |> left_join(ar[, c("horizon", "variable", "lower90", "upper90")],
                                           by = c("horizon", "variable")) |> mutate(instrument = label),
       lpiv = li |> left_join(irf_table(e, bt)[, c("horizon", "variable", "estimate")] |>
                                rename(var_irf = estimate), by = c("horizon", "variable")) |>
         mutate(instrument = label))
})
g <- bind_rows(lapply(ar_lpiv, `[[`, "ar")) |>
  ggplot(aes(horizon, estimate)) +
  geom_ribbon(aes(ymin = lo90, ymax = hi90), fill = "grey80") +
  geom_line(aes(y = lower90), colour = "#1f5fa8", linetype = "dashed") +
  geom_line(aes(y = upper90), colour = "#1f5fa8", linetype = "dashed") +
  geom_line(linewidth = 0.8) + geom_hline(yintercept = 0, linetype = "dotted") +
  facet_grid(variable ~ instrument, scales = "free_y") +
  labs(title = "90% bands: moving block bootstrap (grey) vs Anderson-Rubin set (dashed)",
       subtitle = "25bp shock, VAR(12), 1999-2025", x = "Months", y = NULL) +
  theme_minimal(base_size = 12)
ggsave("figures/ar_sets.png", g, width = 10, height = 12, dpi = 110)
g <- bind_rows(lapply(ar_lpiv, `[[`, "lpiv")) |>
  ggplot(aes(horizon)) +
  geom_ribbon(aes(ymin = lower90, ymax = upper90), fill = "#f2c38b", alpha = 0.5) +
  geom_ribbon(aes(ymin = lower68, ymax = upper68), fill = "#e08a2c", alpha = 0.5) +
  geom_line(aes(y = estimate), colour = "#a0520f", linewidth = 0.8) +
  geom_line(aes(y = var_irf), colour = "black", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  facet_grid(variable ~ instrument, scales = "free_y") +
  labs(title = "LP-IV (orange, 68% and 90% bands) vs proxy VAR (black)",
       subtitle = "25bp shock, 12 lags of all variables as controls, 1999-2025", x = "Months", y = NULL) +
  theme_minimal(base_size = 12)
ggsave("figures/lp_iv.png", g, width = 10, height = 12, dpi = 110)

# Heteroskedasticity (Robustness 8): daily 1-year yield changes, meeting vs control days
hd <- read_csv("data/hetero_days.csv", show_col_types = FALSE) |>
  mutate(type = factor(type, c("meeting", "control"),
                       c("ECB meeting days (n = 315)", "Control days, one week earlier (n = 309)")))
vr <- with(hd, var(change_bp[grepl("meeting", type)]) / var(change_bp[grepl("Control", type)]))
dev <- with(hd, abs(change_bp - ave(change_bp, type, FUN = median)))
bf_p <- anova(lm(dev ~ hd$type))[["Pr(>F)"]][1]
g <- ggplot(hd, aes(change_bp, colour = type)) +
  geom_density(linewidth = 0.9, adjust = 1.2) +
  scale_colour_manual(values = c("#1f5fa8", "#e08a2c")) +
  coord_cartesian(xlim = c(-15, 15)) +
  annotate("text", x = -14.5, y = Inf, hjust = 0, vjust = 1.5, size = 4,
           label = sprintf("Variance ratio %.2f\nBrown-Forsythe p = %.2f", vr, bf_p)) +
  labs(title = "Meeting days are barely more volatile than control days",
       subtitle = "Daily change in the 1-year Bund yield (Bundesbank), 1999-2025",
       x = "Daily change (bp)", y = "Density", colour = NULL) +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")
ggsave("figures/hetero.png", g, width = 8, height = 5, dpi = 110)

cat("figures written\n")
