# Brunei Weather Explorer (STS3409 — Computational Statistics)

**Group S (Yang Benar Belaka)** | Bachelor of Science in Statistics with Honours  
Faculty of Science, Universiti Putra Malaysia (UPM)  
**Lecturer:** Dr. Ahmad Hakiim Jamaluddin  

---

## Team Members
1. **Athilah Dayana Binti Harman Yadi** (`228863`)
2. **Muhammad Adriel Ilhan Bin Mohd Khairur** (`229216`)
3. **Muhammad Ilham Hidayat Bin Sulaiman** (`229418`)

---

## Repository Structure
* `global.R` — Shared packages (`shiny`, `bslib`, `plotly`, `DT`, `leaflet`), data loader, candidate probability distributions (`GEV`, `Gumbel`, `Gamma`, `Weibull`, `Lognormal`, `Normal`), numerical MLE engine (`optim()`, `optimHess()`), Newton–Raphson score solver, and profile likelihood CI functions.
* `ui.R` — Multi-tab `bslib` dashboard interface (`Home`, `1. Data Explorer`, `2. MLE Engine`, `3. Likelihood Surfaces`, `4. Inference & Diagnostics`, `Extreme days`, `Beat the computer`, `Data lab`, `Words explained`, and `About Us`).
* `server.R` — Reactive statistical engine, interactive Plotly visualisations, Leaflet spatial map, and CSV export handlers.
* `data_cleaning.R` — Standalone preprocessing script converting raw NASA NEX-GDDP-CMIP6 (`ACCESS-CM2`) units into interpretable meteorological units.
* `Final 3.R` — Complete single-file reference script (`app.R` equivalent).

---

## Data Dictionary
Source: **NASA NEX-GDDP-CMIP6 (`ACCESS-CM2`)**, Bandar Seri Begawan, Brunei Darussalam (`4.90°N, 114.93°E`), 1 January 1985 – 31 December 2014 ($n = 10,957$ daily observations).

| Variable Name | Raw NASA Variable | Data Type | Unit | Conversion / Formula | Description |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `date` | `date` | `Date` | `YYYY-MM-DD` | `as.Date(date)` | Calendar date of daily observation (1985–2014) |
| `tmax` | `tasmax` | `numeric` | `°C` | `tasmax - 273.15` | Daily maximum near-surface air temperature |
| `rain` | `pr` | `numeric` | `mm/day` | `pr * 86400` | Daily precipitation accumulation |
| `wind` | `sfcWind` | `numeric` | `m/s` | Retained in original unit | Daily near-surface wind speed |
| `year` | Derived | `integer` | Year | `format(date, "%Y")` | Calendar year (1985–2014), used for annual maxima |
| `month` | Derived | `integer` | `1–12` | `format(date, "%m")` | Month index, used for seasonal monsoon filtering |
| `doy` | Derived | `integer` | `1–366` | `format(date, "%j")` | Day of year, used for calendar heatmap visualisation |

---

## How to Run Locally in R / RStudio
1. Install required packages:
   ```r
   install.packages(c("shiny", "bslib", "plotly", "DT", "leaflet"))
   ```
2. Place your NASA climate CSV file as `climate.csv` (or `data/climate.csv`) inside the project folder.
3. Open `ui.R` or `server.R` in RStudio and click **Run App** (or run `shiny::runApp()` in the R console).
