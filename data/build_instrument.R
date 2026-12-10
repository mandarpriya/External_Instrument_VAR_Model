# Build the monthly high-frequency instruments from the EA-MPD database
# Source: Altavilla, Brugnolini, Gurkaynak, Motto, Ragusa (2019), "Measuring euro
#         area monetary policy", JME. File: data/raw/Dataset_EA-MPD-update.xlsx
# Sheet:  "Monetary Event Window" (press release + press conference), changes in bp
#
# Output: data/instrument_monthly.csv with one row for EVERY month:
#   ois_1y   : sum of OIS 1Y surprises in the month (bp), 0 if no meeting
#   ois_6m   : same for OIS 6M (the thesis' alternative instrument)
#   stoxx50  : sum of Euro Stoxx 50 surprises in the month, 0 if no meeting
#   meetings : number of Governing Council meetings in the month

library(dplyr)
library(readr)
library(readxl)

mew <- read_excel("data/raw/Dataset_EA-MPD-update.xlsx",
                  sheet = "Monetary Event Window", col_types = "text")

# The date column mixes Excel serial numbers (to 2023) and dd/mm/yyyy text (from 2023-12)
parse_mpd_date <- function(x) {
  out <- as.Date(rep(NA_real_), origin = "1970-01-01")
  serial <- grepl("^[0-9.]+$", x)
  out[serial]  <- as.Date(as.numeric(x[serial]), origin = "1899-12-30")
  out[!serial] <- as.Date(x[!serial], format = "%d/%m/%Y")
  out
}

events <- mew |>
  transmute(day     = parse_mpd_date(date),
            ois_1y  = as.numeric(OIS_1Y),
            ois_6m  = as.numeric(OIS_6M),
            stoxx50 = as.numeric(STOXX50)) |>
  filter(!is.na(day))

stopifnot(!anyNA(events$day), !anyDuplicated(events$day))

monthly <- events |>
  mutate(date = as.Date(format(day, "%Y-%m-01"))) |>
  group_by(date) |>
  summarise(ois_1y   = sum(ois_1y, na.rm = TRUE),
            ois_6m   = sum(ois_6m, na.rm = TRUE),
            stoxx50  = sum(stoxx50, na.rm = TRUE),
            meetings = n(), .groups = "drop")

# Complete monthly grid: months without a meeting get a zero surprise
grid <- tibble(date = seq(min(monthly$date), max(monthly$date), by = "month"))
instrument <- grid |>
  left_join(monthly, by = "date") |>
  mutate(across(c(ois_1y, ois_6m, stoxx50, meetings), \(v) coalesce(v, 0)))

write_csv(instrument, "data/instrument_monthly.csv")

cat("Meetings:", nrow(events), " Months:", nrow(instrument),
    " Months without a meeting:", sum(instrument$meetings == 0), "\n")
cat("Range:", format(min(instrument$date)), "to", format(max(instrument$date)), "\n")
