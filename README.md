# seaflow-curation

Contains code to flag outliers in SeaFlow data.

* `curate.R`: the curation (load a popcycle database, flag files, plot each step).
* `curateSF.R`: CLI script to curate one cruise; renders `curateSF.Rmd`, which
  writes the outlier table (`file`, `flag`, `reason`) and an HTML report
  (parameters, summary, interactive overview of all steps with file names on
  hover, cruise track coloured by flag, one plot per step, curated data).

  ```
  Rscript curateSF.R <cruise>.db cruises/<cruise>/<cruise>.curation_params.tsv <cruise>.outliers.tsv <cruise>.html
  ```
* `app/`: Shiny app to review and tune the curation of each cruise (see below).
* `cruises/<cruise>/<cruise>.curation_params.tsv`: per-cruise settings.
* `compare_cruises.R`: curate every cruise and tabulate the % of files flagged
  per step and cruise; compare with an earlier run (`--previous`) to see which
  cruises moved after a popcycle, data or settings change, or with reference
  outlier tables (`--reference`).

  ```
  Rscript compare_cruises.R --outliers outliers/ ~/Documents/DATA/pico_v2 run_2026-12.csv
  Rscript compare_cruises.R --previous run_2026-12.csv ~/Documents/DATA/pico_v2 run_2027-01.csv
  ```
* `prototype/`: how the method and its defaults were derived, comparison report
  against the legacy curation (`compare_curation.Rmd`) and the OPP/EVT exponent
  estimate (`exponents/`).
* `legacy/`: the previous spline-based curation (`curateSF.Rmd` with the
  `lim2`-`lim7`, `fact.sd*` and `spar.8` limits) and its parameter files
  (`legacy/cruises/`, and `SeaFlow_curation_parameters.tsv`, the 2023 table of
  all cruises they were made from), kept for comparison.

Annette Hynes, Baker Van Buren, Chris Berthiaume, and François Ribalet contributed to this project.

## Method

Steps run in order; each flags files not yet flagged, with the pipeline flag
codes, and records a reason:

| flag | step | test |
|---|---|---|
| 1 | tcut, excluded | manual time cut-offs and periods (cruise file) |
| 1 | stream_pressure | fixed limits (cruise file, default 11.9-12.1 psi) |
| 1 | event_rate, evt_count | spikes: rolling robust filter |
| 2 | beads | gated bead fsc vs the filter bead position, 1-h rolling median outside +/- 0.1 log10 (cruise offset removed) |
| 2 | opp_evt_shift | abrupt OPP/EVT shift where cells are lost (diameter up, calibrated abundance down, same water) |
| 2 | opp_evt | outside cruise median +/- 0.5 log10, then spikes |
| 3 | prochloro/synecho size | broad bounds, spikes, noisy periods |
| 3 | <pop> abundance | spikes in calibrated abundance (quantile 2.5) |

Spikes: a file more than 5 robust SDs (1.4826 MAD) from the median of the
files within +/- 1.5 h, with the robust SD floored by the expected measurement
noise (counting statistics). Each step can set its own window, k and minimum
number of neighbours. Defaults are in `CURATION_DEFAULTS` (`curate.R`);
`prototype/README.md` gives the evidence for each.

## Reviewing a cruise: the app

```
Rscript -e 'shiny::runApp("~/Documents/Codes/seaflow-curation/app", launch.browser = TRUE)'
```

Pick a cruise; the app loads its popcycle database and curates it with the
saved settings, using the same code as the pipeline. Each step has its plot
(dark grey kept, light grey flagged by an earlier step, blue outside a limit,
red spike, orange noisy, purple lost cells; green line and band: rolling median
and +/- k robust SDs) and, above it, the settings it uses with their defaults.
Change a setting and the curation reruns (a few seconds for the largest
cruises). Files whose flag changed compared with the saved settings are
ringed (black: newly flagged, green: no longer flagged), and the step list
and the sidebar give the counts.

* Drag to zoom; double-click, Autoscale or Reset axes (plot toolbar) to zoom
  back out. A plot keeps its zoom while you change its settings; another step
  or tab opens fully zoomed out.
* Excluded periods are set with the mouse: click Box Select in the toolbar of
  a step plot, drag across the period, then click "Exclude this period" (or
  "Clear") in the bar above the plot. A period from the start or to the end of
  the cruise trims it. The Steps tab lists the excluded periods (under the
  step list) and any time cut-offs saved earlier, each with a remove button;
  the step plots shade them in light red.
* "Save settings" writes `cruises/<cruise>/<cruise>.curation_params.tsv`
  (commit it). The app warns before switching cruise with unsaved changes.
* Database: replace the outlier table of the cruise's popcycle database with
  the flags (after saving the settings; asks for confirmation).
* Other tabs: overview of all steps, summary of flags (saved vs now, list of
  changed files), curated abundance and diameter (flagged files in grey on
  request), cruise track coloured by flag (zoom with drag or scroll).

Popcycle databases are read from `~/Documents/DATA/pico_v2` (one folder per
cruise); set `SEAFLOW_DATA_DIR` to use another folder.

## Per-cruise settings

One row per cruise file, NA (or empty) meaning "use the default":

| column | value |
|---|---|
| `cruise` | cruise folder name |
| `tcut1`, `tcut2` | time cut-off, "YYYY-mm-dd HH:MM" (UTC) |
| `tcut1_gt_lt`, `tcut2_gt_lt` | `leq` flags files at or before the time, `geq` at or after |
| `stream_pressure_min`, `stream_pressure_max` | stream pressure limits (psi), both or neither |
| `exclude` | instrument problem periods, "YYYY-mm-dd HH:MM/YYYY-mm-dd HH:MM", several separated by ";" |
| any scalar name of `CURATION_DEFAULTS` (optional column) | override of that default for the cruise, e.g. `bead_offset` = 0.15 |
| `prochloro_size_min`, `prochloro_size_max`, `synecho_size_min`, `synecho_size_max` (optional columns) | size limits (um) |
| `<step>_window_h`, `<step>_k`, `<step>_min_n` (optional columns), e.g. `evt_count_k` | spike filter of one step (event_rate, evt_count, opp_evt, `<pop>_size`, `<pop>_abundance`); a step without them uses `window_h`, `k`, `min_n` |

`read_curation_params()` checks types and rejects unknown columns, so a typo is
an error rather than a silently ignored setting. `write_curation_params()`
writes them (used by the interactive notebook); values equal to the default are
written as NA. Legacy files (`lim1_*` and the spline limits) can still be read.

## Requirements and legacy parameter units

The curation needs popcycle >= 7.4.2 (influx-free abundance calibration, with OPP/EVT exponents for instruments 751 and 989).

The rest of this section is about the legacy limits (`legacy/curateSF.Rmd`).

* Abundance outliers (`fact.sd8`, `spar.8`) are detected on the calibrated
  abundance of OPP quantile 2.5 (`popcycle::stat_calibration()`), the same
  abundance as the curated products (`popcycle::get_clean_stat_table()`).
* Size limits `lim6_*` (Prochlorococcus) and `lim7_*` (Synechococcus) are in µm
  for the refractive index of the curated products (`popcycle::REFRAC_INDEX`,
  `lwr` for both). Before December 2026 they were for `diam_mid_med` with the
  older scatter calibration.
* OPP/EVT limits `lim5_*` are for data filtered with the 7-h smoothed bead
  location (pico_v2, December 2026).

When pico_v2 came in, limits were translated from the previous data: `lim5_*`
were scaled by each cruise's median OPP/EVT ratio change, `lim6_*` and `lim7_*`
by a per-instrument factor (v2 `lwr` / v1 `mid` diameter at the 5th percentile
for lower limits and the 95th for upper limits; 740: Pro 0.928/0.891, Syn 0.870/0.813;
751: 0.973/0.913, 0.871/0.819; 989: 0.965/0.931, 0.893/0.850; 130: 0.807/0.768,
0.756/0.725). All other limits were kept.
