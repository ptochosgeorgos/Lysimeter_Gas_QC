# Lysimeter Gas Flux QC & Reproducible Processing Pipeline

Decoupled, reproducible quality-control (QC) and flux-slope estimation system for the Agroscope 32-Lysimeter closed-chamber Picarro campaign, replacing the legacy monolithic Quarto (`server: shiny`) document (`app_old.qmd`).

---

## 1. Architecture Overview

The pipeline separates **scientific calculation** from **interactive visualization** so every gas flux in the master database is deterministically reproducible from plain-text inputs even without running the GUI:

```text
  Raw LabView (.csv/.txt) + Picarro (.dat) + Nachschlagtabelle.xlsx
                 │
                 ▼   scripts/01_prepare_data.R
      per-day prepared RDS files (prepared_days/YYYY-MM-DD.rds, ~1 MB/day)
                 │
        ┌────────┴────────┐
        ▼                 ▼
  Interactive QC       Headless Batch Rebuild
  (app.R, bslib/DT)    (scripts/02_calculate_fluxes.R)
        │                 │
        ├── edits ──▶ GUI.csv (validated schema + note/user/timestamp)
        │                 │
        └── shares ──▶ R/flux_engine.R (single calculation engine)
                          │
                          ▼
                   emissions.csv (atomic write + rotating backups)
```

### Core Modules
- [`R/config.R`](R/config.R): Portable path resolution (`LYSI_DATA_ROOT`, `LYSI_APP_MODE` = `sandbox` | `mp` | `production`), physical constants (`TIME_POINTS`, `MIN_POINTS_PER_BAG = 5`), and canonical 32-lysimeter design metadata (`LYSI_METADATA`).
- [`R/io_safe.R`](R/io_safe.R): Safe CIFS/SMB atomic writes (`write_csv_atomic()`, `save_rds_atomic()`) with rotating backups, strict ISO-8601 date parsing (`parse_iso_date_strict()`), `chamber_size` extraction from `Gasemission_Probenahmen.xlsx`, and lazy per-day `.rds` caching (`sync_daily_rds_cache()`).
- [`R/settings_schema.R`](R/settings_schema.R): Backwards-compatible `GUI.csv` migration (14-column legacy -> 22-column schema with explicit `exclude_b1..4`, `reject_chamber`, `note`, `updated_by`, `updated_at`) and strict permutation validation on `bag_pos1..4`.
- [`R/flux_engine.R`](R/flux_engine.R): Shared interval trimming (`data.table::foverlaps()`), minimum retained points guard, OLS regression diagnostics (`fit_bag_ols()`), single-chamber UI evaluation (`evaluate_single_chamber()`), full-day calculation (`calculate_day_fluxes()`), and ghost-row-free atomic upserts (`upsert_emissions()`).
- [`R/anomaly_screening.R`](R/anomaly_screening.R): Automated day-level anomaly screening (`screen_day_chambers()`) prioritizing flagged chambers (`POSSIBLE SWAP`, `CO2 R2 <= 0.90`, `< 3 BAGS`, `INVALID BAG ORDER`).
- [`R/plotting.R`](R/plotting.R): Diagnostic 4-gas stacked QC plot driven directly by `evaluate_single_chamber()`, guaranteeing Plot = Live Preview = Batch Export.
- [`app.R`](app.R): Standalone `bslib` + `DT` Shiny application (no Quarto runtime) with anomaly-first navigation, one-click bag exclusions/swaps, live OLS readout, and expandable time-trim sliders.

---

## 2. Methodological Rationale & Empirical Validation (79 Days, 2,499 Chamber-Runs)

To evaluate whether visual manual lag-trimming can be simplified into an automated estimator—and whether symmetric value-based trimmed means (`mean(C, trim = α)` with $\alpha \in [0.30, 0.40]$) are equivalent to causal time-domain trimming—all **79 measurement days** (`2025-08-06` to `2026-11-24`, `2,499` chamber-runs, `2.47M` Picarro readings) were analyzed reproducibly via [`scripts/04_benchmark_trimming_methods.R`](scripts/04_benchmark_trimming_methods.R).

### 2.1 Physical Data-Generating Process
Inside each 180 s multiplexer bag window, spectrometer readings reflect dead-time transport ($t_0$) and first-order cavity washout ($\tau$) from the preceding bag concentration ($C_{\text{prev}}$) onto the true bag concentration ($\mu_k$) with plateau noise ($\varepsilon(t)$; empirically median SD = `7.66 ppm` CO₂ and `6.73 ppb` N₂O over $t \in [60, 175]\text{ s}$):

$$C(t) = \mu_k + (C_{\text{prev}} - \mu_k)\,e^{-(t - t_0)/\tau}\,\mathbb{I}(t > t_0) + \varepsilon(t), \qquad t \in [0, 180]\text{ s}.$$

Because $t_0$ and $\tau$ are governed by pump flow rate and manifold/cavity volume, washout duration is physically near-constant; visual differences across chambers primarily reflect step magnitude $|C_{\text{prev}} - \mu_k|$ relative to $\sigma_\varepsilon$, rather than slower cavity equilibration.

### 2.2 Why Symmetric Order-Statistic Trimming (`mean(C, trim = α)`) Introduces Directional Slope Bias
A symmetric $\alpha$-trimmed mean on $C$ is unbiased only under symmetric contamination. Carryover in sequential chamber bags is **one-sided**, and **its sign reverses systematically between Bag 1 and Bags 2–4**:

- If a fraction $p$ of the 180 s window contains one-sided lower carryover ($C_{\text{prev}} < \mu_k$, typical for Bags 2–4 during gas accumulation), keeping sample quantiles $[\alpha,\, 1-\alpha]$ of the mixture maps onto quantiles $[\frac{\alpha - p}{1 - p},\, \frac{1 - \alpha - p}{1 - p}]$ of the clean plateau distribution—pulling the estimate down toward $C_{\text{prev}}$.
- Conversely, **Bag 1** follows Bag 4 of the previous chamber ($C_{\text{prev}} > \mu_1$), placing carryover in the **upper** tail and pulling Bag 1 *up*, while Bags 2–4 are pulled *down*, creating systematic **slope attenuation**.

Across `n = 9,572` unmodified clean bags (`manuscript_table2_bag_order_stat_bias.csv`), the empirical bias of `mean(C, trim = 0.35)` relative to causal plateau trimming ($t \in [60, 175]\text{ s}$) confirms the theoretical sign flip in every bag position:

| Bag Position | Upstream Context | `vtrim_35 − time_60_175` CO₂ [ppm] | `vtrim_35 − time_60_175` N₂O [ppb] |
| :---: | :--- | :---: | :---: |
| **Bag 1** ($n = 2,402$) | Follows prior chamber's high Bag 4 | **`+1.8038`** | **`+0.2001`** |
| **Bag 2** ($n = 2,417$) | Follows chamber's own Bag 1 | **`-1.4052`** | **`-0.0866`** |
| **Bag 3** ($n = 2,415$) | Follows chamber's own Bag 2 | **`-1.4797`** | **`-0.1514`** |
| **Bag 4** ($n = 2,338$) | Follows chamber's own Bag 3 | **`-1.3939`** | **`-0.1904`** |

### 2.3 Empirical Comparison of Human QC vs. Automated Trimming Rules
Of `2,499` chamber-runs, `305` (`12.20%`) were customized in legacy `GUI.csv` (`manuscript_table1_gui_intervention_anatomy.csv`):
- **Hardware/operator faults (`205` valid regression chambers; `214` total fault rows):** `176` (`7.04%`) partial bag exclusions (1–3 leaked/unopened bags), `14` (`0.56%`) whole-chamber rejections, and `38` (`1.52%`) bag/tubing order swaps (`bag_pos != 1:4`).
- **Pure lag/tail slider adjustments (`56` runs = `2.24%`):** Tweaked `< 180 s` without any bag swap or exclusion (`26` further rows were saved with unmodified `40 s / 0 s` defaults).

Comparing flux slopes against the manual human reference (`manuscript_table3_flux_method_comparison.csv`):

| Subset | Estimator | CO₂ $R^2$ | CO₂ Bias [%] | N₂O $R^2$ | N₂O Bias [%] | N₂O MAE [ppb/min] |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **All Chambers, Pure Lag Isolated** ($n = 2,482$, keeping human swaps & exclusions) | `time_40_180` | `0.9993` | `-0.028%` | `0.9999` | `-0.114%` | `0.0044` |
| | **`time_60_175`** | **`0.9995`** | **`+0.028%`** | **`0.9999`** | **`-0.103%`** | **`0.0532`** |
| | `vtrim_35` | `0.9994` | `-1.548%` | `0.9996` | `-2.124%` | `0.0939` |
| | `vmedian` | `0.9995` | `-1.468%` | `0.9996` | `-2.081%` | `0.0979` |
| **Only Pure Lag-Tweaked Subset** ($n = 56$) | `raw_0_180` (no cut) | `0.9447` | `-18.231%` | `0.9650` | `-16.613%` | `0.7604` |
| | `time_40_180` | `0.9796` | `-1.786%` | `0.9982` | `-2.470%` | `0.1674` |
| | **`time_60_175`** | **`0.9864`** | **`-0.900%`** | **`0.9990`** | **`-1.793%`** | **`0.1395`** |
| | `vtrim_35` | `0.9907` | `-2.802%` | `0.9970` | `-4.245%` | `0.2365` |
| **Faults Subset: Leaks or Swaps** ($n = 205$, unassisted) | `time_60_175` | `0.0400` | `-51.337%` | `0.5723` | `-49.952%` | `1.6211` |
| | `vtrim_35` | `0.0431` | `-51.784%` | `0.5762` | `-49.851%` | `1.6103` |

**Design conclusion:** Causal time-domain trimming (`[40, 180] s` or `[60, 175] s`) captures essentially 100% of manual lag-trimming signal without attenuation bias, whereas **human QC remains irreplaceable for identifying leaked bags and reversed tubing** (`CO₂ R² = 0.04` unassisted). Consequently, `app.R` promotes anomaly screening, bag exclusions, and order swaps to primary controls while keeping fine sliders secondary.

---

## 3. Legacy Failure Modes Fixed & Production Audit

Running [`scripts/03_audit_production.R`](scripts/03_audit_production.R) (read-only against `05_Database_Aug25/emissions.csv` and `emissions_qc.csv`) identified five production bugs resolved by this refactor:

| Issue | Legacy Mechanism in `app_old.qmd` | Audited Production Impact | Resolution in New Pipeline |
| :--- | :--- | :--- | :--- |
| **Bug A (Ghost Rows)** | `anti_join(flux_res, by = c("date", "id_lysi"))` failed to remove previously exported chambers omitted after all 4 bags were cut to `180 s` | **11 rejected chambers** still present in `emissions.csv` (**6 marked `quality_flag == 1`** in `emissions_qc.csv`) | `upsert_emissions()` deletes all rows for exported dates before inserting recalculated results |
| **Bug B (1-pt Boundary Leak)** | Inclusive `dplyr::between()` leaked single `.000 s` readings at `cut_h = 180` | **1 row** (`2026-02-24`, lysi `2`, `nr_bags = 4` instead of `3`, `quality_flag == 1`) | Explicit boolean flags (`exclude_b1..4`, `reject_chamber`), strict `final_start < final_end`, and `MIN_POINTS_PER_BAG = 5` |
| **Bug C (Unvalidated Bag Order)** | Free numeric inputs allowed duplicate bag positions | **2 rows** (`2025-08-20`, lysimeters `12` & `13` stored `1,2,3,2`) | `validate_chamber_settings()` enforces exact permutation of `1:4`; `audit_gui_settings()` alerts on batch runs |
| **Bug D (Silent DB Drift)** | Manual export only pre-selected missing dates; edits/re-preps left old values stale | **33 drifted rows** (`32` shifted on `2025-08-26`, `1` on `2026-10-13`) + `32` orphan rows (`2025-08-13`) | Headless full rebuild (`scripts/02_calculate_fluxes.R --all`) reconciles the entire archive deterministically |
| **Bug E (Plot/Export/Meta Drift)** | Export hardcoded `180 s` (plot used `measurement_duration_min * 60`); `chamber_size` hardcoded `"small"` | Breaks `>3 min` protocols; requires brittle manual `dates_with_large_chamber` list | `compute_bag_intervals()` uses row duration; `evaluate_single_chamber()` drives both UI & batch export; reads `Gasemission_Probenahmen.xlsx` |

### 3.2 Stage-2 Flux Estimation: Standard Error / LOD Audit, Donut Censoring, and `gasfluxes` (`kappa.max`)
[`R/stage2_gasfluxes.R`](R/stage2_gasfluxes.R) and [`scripts/05_compare_stage2_gasfluxes.R`](scripts/05_compare_stage2_gasfluxes.R) integrate Agroscope's [`gasfluxes`](https://cran.r-project.org/package=gasfluxes) package (`linear`, `robust linear`, and `HMR` with `kappa.max` curvature bounding; Hüppi et al., 2018) on top of the QC'd 4-bag plateau concentrations and resolve two downstream statistical errors audited in the legacy QC scripts (`25_detection_limit_of_picarro_measurements.R` and `21_quality_check_measurements.R`):

1. **Spurious `(n - 1)` in OLS Slope SE (`LOD` underestimated by $\sqrt{3} \approx 1.732\times$):**
   For known spectrometer noise $\sigma$, the OLS slope standard error is $\text{SE}(\hat{\beta}_1) = \sigma / \sqrt{\sum (t_i - \bar{t})^2}$. The legacy specification divided inside the radical by an extra $(n - 1)$, giving `0.0056 ppb/s` instead of `0.0097 ppb/s` and shrinking `MDF` (`0.1128 / 0.2256` at `h = 0.30/0.60 m`, `z = 1.645` vs. `0.2715 / 0.5043 nmol N2O m^-2 s^-1` at `h = 0.35/0.65 m`, `z = 1.96`).
2. **Elimination of `R² ≤ 0.90` "Donut Censoring" & Curvature Underestimation:**
   Accepting intact chambers (`CO2 R2 > 0.90`, `nr_bags >= 3`) without deleting `N2O R2 <= 0.90` rows rescues **155 valid chamber-runs** (preventing multi-week trapezoidal gap inflation on lysimeters such as ID `16`: `7.86 -> 4.40 kg N2O-N ha^-1`), while `gasfluxes::selectfluxes(..., "kappa.max")` accounts for chamber saturation on **251 intact peak runs (`10.75%`)**.

| Pipeline (`2,482` chamber-runs, `32` lysimeters, Aug 2025 – Nov 2026) | Accepted Intact Runs | HMR Selected | Grand Mean Cum. N₂O [`kg N ha^-1`] | High `Conv` / `Opt` / `Inh` / `Null` [`kg N ha^-1`] |
| :--- | :---: | :---: | :---: | :---: |
| `P1_Legacy_Linear_DonutQC` (`r2_N2O > 0.90` gate above `LOD`) | `2,179` (`155` dropped) | `0 (0.00%)` | `3.961` | `6.072 / 5.748 / 5.282 / 2.948` |
| `P2_Linear_CO2Gated_NoDonut` (`CO2` intact gate only) | `2,334` | `0 (0.00%)` | `3.624` | `5.340 / 5.171 / 5.159 / 2.975` |
| **`P3_Gasfluxes_kappaMax_CorrectMDF` (`MDF = 0.2715 / 0.5043`)** | **`2,334`** | **`251 (10.75%)`** | **`5.070`** | **`7.139 / 8.471 / 6.051 / 3.592`** |
| `P4_Gasfluxes_kappaMax_BuggyLOD` (shows $\kappa_{\max}$ inflation under `1.73x` low `LOD`) | `2,334` | `317 (13.58%)` | `5.210` | `7.385 / 8.647 / 6.088 / 3.659` |

---

## 4. Usage & Deployment

### Execution Modes (`LYSI_APP_MODE`)
- `sandbox` *(default)*: Reads server data **read-only**; writes `GUI.csv`, `emissions.csv`, per-day `.rds` cache, backups, and audit CSVs strictly under `./sandbox_out/`.
- `mp`: Reads canonical inputs; writes outputs under `03_Measurements/Gasmessung_MP/`.
- `production`: Opt-in live database updates (`03_Measurements/Gasmessung/01_raw_data/GUI.csv` & `05_Database_Aug25/emissions.csv`).

### Common Commands
```bash
# Run unit tests (56 assertions across schema, IO safety, flux engine, anomaly screening, Stage-2 gasfluxes)
Rscript tests/testthat.R

# Headless deterministic batch calculation (writes to ./sandbox_out/ by default)
Rscript scripts/02_calculate_fluxes.R --all

# Read-only production DB audit, 79-day trimming benchmark & Stage-2 gasfluxes comparison
Rscript scripts/03_audit_production.R
Rscript scripts/04_benchmark_trimming_methods.R
Rscript scripts/05_compare_stage2_gasfluxes.R

# Launch standalone Shiny QC app locally or on Agroscope OOD
Rscript -e "shiny::runApp('.')"
```

### Shiny Server / Posit Connect Deployment
Because [`app.R`](app.R) is a pure standalone Shiny app with `renv.lock` and no Quarto dependency:
1. Deploy the repository root (`app.R`, `R/`, `renv.lock`) directly to Agroscope's Shiny Server / Posit Connect app directory.
2. Ensure the service account has mount access to `2024_32er_Lysimeter` and configure `LYSI_DATA_ROOT` and `LYSI_APP_MODE` (`sandbox` for testing, `production` for live lab operations) in the app's `.Renviron` or server config.
