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

cat("figures written\n")
