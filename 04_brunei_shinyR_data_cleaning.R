# Data Cleaning & Preprocessing Script
# Project: Maximum Likelihood Modelling of Daily Climate Variables in Brunei Darussalam (1985-2014)
# Group S (Yang Benar Belaka) - STS3409 Computational Statistics, Universiti Putra Malaysia (UPM)

read_climate <- function(path = "data/climate.csv") {
  x <- readLines(path, warn = FALSE, encoding = "UTF-8")
  # Skip metadata header rows until the 'date' column header
  d <- read.csv(text = x[grep('^"?date"?,', x)[1]:length(x)], check.names = FALSE)
  pick <- function(p) as.numeric(d[[grep(p, names(d))[1]]])

  # Unit conversions:
  # 1. tasmax: Kelvin (K) -> Degrees Celsius (°C) via T_C = T_K - 273.15
  # 2. pr: kg m^-2 s^-1 -> mm/day via P_mm = P_flux * 86400
  # 3. sfcWind: retained in m/s
  o <- data.frame(
    date  = as.Date(d[[1]]),
    tmax  = pick("tasmax") - 273.15,
    rain  = pick("_pr\\[") * 86400,
    wind  = pick("sfcWind")
  )
  o$year  <- as.integer(format(o$date, "%Y"))
  o$month <- as.integer(format(o$date, "%m"))
  o$doy   <- as.integer(format(o$date, "%j"))
  return(o)
}

shinyApp(ui, server)

# Example standalone execution:
# clim <- read_climate("data/climate.csv")
# write.csv(clim, "data/brunei_cleaned_climate.csv", row.names = FALSE)
