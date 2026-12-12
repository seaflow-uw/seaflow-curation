# Curation method: derivation and evidence

The curation in `../curate.R` (used by `../curateSF.Rmd`) was developed here as
a robust, mostly parameter-free replacement for the spline-based curation (now
`../legacy/curateSF.Rmd`). This file records why each step and default is what
it is.

* `compare_curation.Rmd`: per-cruise report comparing it with a reference
  outlier table (e.g. the legacy curation).
* `exponents/`: OPP/EVT exponent b for instruments 751 and 989 (in popcycle
  7.4.2).

```r
source("curate.R")
d <- load_curation_data("~/Documents/DATA/pico_v2/HOT310/HOT310.outlier.db")
res <- curate(d, read_curation_params("cruises/HOT310/HOT310.curation_params.tsv"))
flag_summary(res)
```

## Steps (same order and flag codes as the legacy curation; first reason wins)

| flag | step | test |
|---|---|---|
| 1 | tcut | manual time cut-offs (from the cruise TSV) |
| 1 | stream_pressure | fixed limits (from the cruise TSV) |
| 1 | event_rate, evt_count | Hampel spikes on log10 |
| 2 | beads | rolling (1 h) median of log10(gated bead fsc / filter bead position), cruise offset removed, outside +/- 0.1 (see below); files with < 20 beads not tested |
| 2 | opp_evt_shift | abrupt OPP/EVT shift with the lost-cell signature (see below): lower-OPP/EVT segment flagged |
| 2 | opp_evt | outside cruise median +/- 0.5 log10, then Hampel spikes |
| 3 | prochloro/synecho size | broad bounds (REFRAC_INDEX diameters), Hampel spikes, noisy periods |
| 3 | <pop> abundance | Hampel spikes on log10 calibrated abundance (quantile 2.5) |

Hampel: median and robust SD (1.4826 MAD) of the other files within +/- 1.5 h;
outlier beyond 5 robust SDs. The robust SD is floored by the expected
measurement noise (Poisson counting error for abundance, counting error of the
median diameter for size). A period is "noisy" when its point-to-point jitter is
over 4 times the cruise-typical jitter (and the counting noise).

## Bead threshold (0.1 log10, 26%)

popcycle converts scatter to size with `fsc_small / beads_fsc`, so if the beads
really sit an offset `o` (log10) away from the filter bead position, every
diameter and carbon quota is biased by `slope * o`. From the polynomial
coefficients, at typical Pro and Syn scatter the slopes are 0.20-0.29 (diameter)
and 0.52-0.75 (Qc). An offset of 0.09-0.12 gives a bias equal to the
calibration's own RMSE (0.025 log10 diameter, 0.065 log10 Qc) on all four
instruments, hence 0.1.

Across 89 cruises, hour-to-hour changes in bead offset do move median diameter
and OPP/EVT (robust regression slopes, files with >= 20 beads: Pro 0.06,
Syn 0.12, OPP/EVT 0.24), so the offset is a real signal, about half of the
theoretical worst case. With 10-19 beads per file the slopes halve again, so the
offset is mostly gating noise there: those files are not tested.

## OPP/EVT shifts and plateaus

A plateau of OPP/EVT (an abrupt step that then holds, e.g. HOT310 Feb 20-21)
is not flagged by itself. The influx-free calibration corrects abundance for
each file's OPP/EVT with exponent b, and across 89 cruises (hourly changes with
steady temperature and salinity) OPP/EVT shifts barely move median diameter
(slopes 0.01-0.06). On HOT310 calibrated Pro abundance changes by at most 0.065
log10 across its steps.

What is flagged is a shift where cells are lost (HOT314): OPP/EVT drops while
the median diameter rises and the calibrated abundance drops. The test, at each
abrupt shift (1-h medians before vs after differ by > 0.15 log10):

* temperature and salinity steady (< 0.05 C, < 0.01) and not flat-lined;
* Prochlorococcus (Synechococcus if no Pro) median diameter moves against
  OPP/EVT by > 0.025 log10 (the diameter calibration RMSE);
* its calibrated abundance moves with OPP/EVT by > 0.05 log10.

Then the lower-OPP/EVT segment, up to the next shift, is flagged. The +/- 0.5
band stays as a backstop for gradual failures (HOT314 Aug 5, SCOPE_10).

Known limitation, kept on purpose (December 2026): the band is around the
cruise median, so on cruises that cross very different water it can flag real
water masses (start of Thompson_6, colder water with few Pro; part of
Thompson_4). Exempting different water was considered and not adopted; when a
curator judges such a period good, set a per-cruise `opp_evt_band` override in
the cruise TSV.

## OPP/EVT exponent b for instruments 751 and 989

popcycle uses b = 0 for 751 and 989 (too few Influx cruises), so every
instrumental OPP/EVT step goes straight into abundance. b can be estimated
without Influx from the abrupt OPP/EVT shifts found above: across a shift in
steady water (not lost cells), the cells are the same, so the change of raw
abundance (n / volume) over the change of OPP/EVT is the exponent.
`exponents/step_b.R`, robust slope through the origin, 90% interval from
resampling cruises:

| inst | pop | shifts | cruises | b (steps) | 90% interval | b (Influx, popcycle) |
|---|---|---|---|---|---|---|
| 740 | Pro | 104 | 34 | 1.00 | 0.90-1.11 | 0.87 |
| 740 | Syn | 110 | 36 | 0.32 | 0.14-0.77 | 0.62 |
| 740 | Picoeuk | 110 | 34 | 0.31 | 0.12-0.67 | 0.29 |
| 130 | Pro | 16 | 3 | 0.99 | 0.89-1.77 | 1.49 |
| 130 | Syn | 6 | 4 | 1.34 | 1.24-1.79 | 0.77 |
| 130 | Picoeuk | 14 | 4 | 0.95 | 0.68-1.04 | 0.94 |
| 751 | Pro | 24 | 8 | 1.19 | 0.94-1.38 | (0) |
| 751 | Syn | 24 | 7 | 0.60 | 0.29-2.28 | (0) |
| 751 | Picoeuk | 29 | 8 | 0.35 | 0.12-0.93 | (0) |

The Influx b falls within the step interval for 5 of 6 fitted cases (130 Syn,
from 6 shifts, is the exception), so the two methods measure the same thing.
For 751 the only Influx cruise with enough matchups, SCOPE_16, gives Pro
b = 0.17 +/- 0.30, but its Pro matchups scatter by 1.1 log10 and b barely
changes that (rms 1.13 at b = 0.15, 1.19 at b = 1.19); per-cruise Influx b
on 740 ranges 0.05-1.62, so one cruise cannot fix b.

Proposal (`exponents/opp-evt-exponent-proposed.csv`, not applied):
751 = step estimates (1.19 / 0.60 / 0.35); 989 = 740 values (no shifts in
steady water on DeepDOM or MBARI_2; DeepDOM Influx Pro 0.79 +/- 0.36 is
consistent with 0.87).

Effect on 751 cruises with steady-water shifts: the median calibrated
abundance jump across a shift drops on SCOPE_16 0.31 -> 0.10, SCOPE_18
0.39 -> 0.16, RR2106 0.20 -> 0.09, KM1923_751 0.19 -> 0.09, GP15_2
0.08 -> 0.06, SCOPE_10 0.11 -> 0.08; it rises on Tokyo_2 0.07 -> 0.11.
(Partly circular: b was fitted on these shifts.) Curation flag rates change
by < 1%. Cruise-median Pro abundance moves by > 0.05 log10 on GP15_2 (+0.09),
SCOPE_10 (+0.11) and RR2106 (-0.14), whose OPP/EVT distributions are skewed.

740 Syn: the step estimate (0.32) is lower than Influx (0.62) but the
interval includes 0.62, so the over-correction seen on HOT310 is not
established across cruises.
