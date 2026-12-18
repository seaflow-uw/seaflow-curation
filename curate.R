# SeaFlow curation with robust, mostly parameter-free outlier detection.
# Used by curateSF.Rmd (report + outlier table) and 0.curation.Rmd-style notebooks.
# Method and the evidence behind each default: prototype/README.md.
#
# Each step flags files that are not yet flagged, in the same order and with
# the same flag codes as curateSF.Rmd (1 instrument, 2 virtual core,
# 3 classification), and records why (reason code).
#
# Statistical steps use a time-based Hampel filter on log10 values: for each
# file, the median and MAD of the other files within +/- window_h / 2 hours.
# A file is an outlier when it is more than k robust SDs (1.4826 * MAD) from
# that median. min_scale is a floor on the robust SD (measurement noise), so
# flat series do not produce spurious outliers. Files with fewer than min_n
# neighbours in their window are not tested.
#
# Requires popcycle >= 7.4.2 (OPP/EVT exponents for instruments 751 and 989).

suppressMessages({
  library(dplyr)
  library(ggplot2)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

CURATION_DEFAULTS <- list(
  window_h = 3,          # Hampel window (hours, centred)
  k = 5,                 # Hampel threshold (robust SDs)
  min_n = 5,             # minimum neighbours in window to test a file
  noise_ratio = 4,       # local robust SD / cruise-typical robust SD above which a period is "noisy"
  stream_pressure = c(11.9, 12.1),
  event_rate_min_scale = 0.01,   # log10
  evt_count_min_scale = 0.01,    # log10
  bead_offset = 0.4,     # log10 distance of gated bead fsc (rolling median) from the filter bead position, after removing the cruise median offset.
                         # 0.1 (26%) is where the induced size/carbon bias equals the scatter calibration RMSE (diam 0.025, Qc 0.065 log10)
  bead_window_h = 1,     # rolling window for the bead offset
  bead_min_count = 20,   # files with fewer gated beads are not tested: below 20 the bead offset no longer predicts size changes
  opp_evt_band = 0.5,    # log10 band around the cruise median OPP/EVT
  opp_evt_step = 0.15,           # log10 change of the 1-h median OPP/EVT that counts as an abrupt shift
  opp_evt_step_window_h = 1,     # window on each side of a shift
  opp_evt_step_diam_tol = 0.025, # log10 median-diameter move against OPP/EVT across a shift (= diameter calibration RMSE) ...
  opp_evt_step_abund_tol = 0.05, # ... together with calibrated abundance moving with OPP/EVT by more than this (log10): lost cells
  stable_temp = 0.05,            # deg C; a shift is only tested when temperature and salinity are steady across it
  stable_salinity = 0.01,
  opp_evt_min_scale = 0.02,
  size_limits = list(prochloro = c(0.25, 1.2), synecho = c(0.4, 1.8)),  # um, REFRAC_INDEX diameters
  size_min_scale = 0.005,        # log10; floor of the counting error of the median diameter
  abundance_poisson_factor = 1.5  # abundance min_scale = factor * log10(e) / sqrt(n_count)
)

# Steps with a rolling spike filter. Each can set its own window_h, k and min_n
# (e.g. evt_count_k); a step without its own value uses window_h, k and min_n
# above (or the cruise's override of them).
SPIKE_STEPS <- c("event_rate", "evt_count", "opp_evt", paste0(names(CURATION_DEFAULTS$size_limits), "_size"),
                 paste0(c("prochloro", "synecho", "picoeuk", "croco"), "_abundance"))
SPIKE_SETTINGS <- c("window_h", "k", "min_n")
SPIKE_STEP_COLUMNS <- as.vector(t(outer(SPIKE_STEPS, SPIKE_SETTINGS, paste, sep = "_")))
spike_setting <- function(P, step, nm) P[[paste(step, nm, sep = "_")]] %||% P[[nm]]

# --------------------------------------------------------------------------- #
# Robust detection                                                            #
# --------------------------------------------------------------------------- #

#' Time-based Hampel filter.
#'
#' For each point, the median and robust SD (1.4826 * MAD) of the other points
#' within +/- window_h / 2 hours. The robust SD is floored by min_scale (a
#' number, or one value per point, e.g. the expected counting noise).
#' The local jitter is the robust SD of point-to-point differences in the
#' window: it measures scatter that a smooth trend (diel cycle, front) does
#' not produce. noisy = local jitter / max(cruise-typical jitter, min_scale).
#' @return data frame with center, scale, z, n (neighbours), noisy
# Median without the checks of stats::median (no NAs expected; same arithmetic
# as median.default, so identical results). Called once per file and window.
fmedian <- function(v) {
  n <- length(v)
  if (n == 0L) return(NA_real_)
  h <- (n + 1L) %/% 2L
  if (n %% 2L == 1L) sort.int(v, partial = h)[h] else mean(sort.int(v, partial = h + 0:1)[h + 0:1])
}

hampel <- function(time, x, window_h, k, min_scale = 0, min_n = 5, max_gap_min = 15, jitter = TRUE) {
  t <- as.numeric(time)
  o <- order(t)
  t <- t[o]; xs <- x[o]
  n <- length(t)
  ms <- if (length(min_scale) == n) min_scale[o] else rep(min_scale, n)
  half <- window_h * 3600 / 2
  lo <- findInterval(t - half, t, left.open = TRUE) + 1
  hi <- findInterval(t + half, t)
  # point-to-point differences (NA across data gaps)
  d <- c(NA, abs(diff(xs)))
  d[c(FALSE, diff(t) > max_gap_min * 60)] <- NA
  do_jitter <- jitter
  center <- scale <- jitter <- rep(NA_real_, n)
  nn <- integer(n)
  for (i in seq_len(n)) {
    idx <- lo[i]:hi[i]
    v <- xs[idx[idx != i]]
    v <- v[is.finite(v)]
    nn[i] <- length(v)
    if (nn[i] >= min_n) {
      center[i] <- fmedian(v)
      scale[i] <- 1.4826 * fmedian(abs(v - center[i]))
      if (do_jitter) {
        dd <- d[idx]
        dd <- dd[is.finite(dd)]
        if (length(dd) >= min_n) jitter[i] <- fmedian(dd) / (0.6745 * sqrt(2))
      }
    }
  }
  sc <- pmax(scale, ms)
  z <- (xs - center) / sc
  noisy <- jitter / pmax(stats::median(jitter, na.rm = TRUE), ms)
  res <- data.frame(center = center, scale = sc, z = z, n = nn, noisy = noisy)
  res[order(o), ]
}

# --------------------------------------------------------------------------- #
# Data                                                                        #
# --------------------------------------------------------------------------- #

load_curation_data <- function(db, exponents = NULL) {
  cruise <- popcycle::get_cruise(db)
  inst <- popcycle::get_inst(db)
  q <- popcycle:::ABUNDANCE_CALIB_QUANTILE

  stat <- popcycle::get_stat_table(db)
  stat$time <- lubridate::ymd_hms(stat$time)
  stat <- stat[stat$quantile == q, ]
  stat <- suppressMessages(popcycle::stat_calibration(stat, cruise, inst = inst, exponents = exponents))

  opp <- as.data.frame(popcycle::get_opp_table(db, outlier_join = FALSE))
  opp$time <- lubridate::ymd_hms(opp$date)

  # one row per file: instrument and OPP variables (quantile 2.5 for OPP/EVT)
  files <- stat %>%
    group_by(file_id) %>%
    summarise(time = first(time), stream_pressure = first(stream_pressure), .groups = "drop")
  o <- opp %>%
    group_by(file_id) %>%
    summarise(event_rate = first(all_count) / 180, evt_count = first(evt_count),
              opp_evt_ratio = opp_evt_ratio[quantile == q][1],
              opp_evt_spread = log10(opp_evt_ratio[quantile == min(quantile)][1] / opp_evt_ratio[quantile == max(quantile)][1]),
              .groups = "drop")
  files <- left_join(files, o, by = "file_id") %>% arrange(time)

  # filter bead position in effect for each file
  ft <- inner_join(popcycle::get_filter_table(db), popcycle::get_filter_plan_table(db), by = join_by(id == filter_id))
  ft <- popcycle::transformData(ft, column = "beads_fsc_small")
  ft <- ft %>% filter(quantile == q) %>% transmute(start = as.POSIXct(start_date, tz = "UTC"), bead_filter = beads_fsc_small) %>% arrange(start)
  i <- findInterval(as.numeric(files$time), as.numeric(ft$start))
  i[i == 0] <- 1
  files$bead_filter <- ft$bead_filter[i]
  beads <- stat %>% filter(pop == "beads") %>% select(file_id, bead_fsc = fsc_med, bead_count = n_count)
  files <- left_join(files, beads, by = "file_id")

  list(cruise = cruise, inst = inst, quantile = q, files = files, stat = stat, filter_beads = ft)
}

#' Abrupt OPP/EVT shifts that come from losing cells.
#'
#' The influx-free calibration corrects abundance for each file's OPP/EVT
#' (exponent b), so a change of virtual-core volume alone is not a problem.
#' Losing the small cells (detection failure) is: OPP/EVT drops and the median
#' diameter of the population rises and its calibrated abundance drops at the
#' same time. A shift is tested only with steady temperature and salinity (same
#' water). When the median diameter of Prochlorococcus (Synechococcus if there
#' is no Prochlorococcus) moves opposite to OPP/EVT by more than
#' opp_evt_step_diam_tol (the diameter calibration RMSE) and its calibrated
#' abundance moves with OPP/EVT by more than opp_evt_step_abund_tol, the
#' lower-OPP/EVT side is flagged, up to the next shift.
#' @return list(shifts = one row per shift, flagged = file ids)
opp_evt_shifts <- function(f, stat, P, active) {
  ff <- f[active & is.finite(log10(f$opp_evt_ratio)), ]
  ff <- ff[order(ff$time), ]
  none <- list(shifts = data.frame(), flagged = character())
  if (nrow(ff) < 20) return(none)
  env <- stat %>% distinct(file_id, temp, salinity)
  ff <- left_join(ff, env, by = "file_id")
  pops <- stat %>% filter(pop %in% c("prochloro", "synecho"), file_id %in% ff$file_id)
  pops$ld <- log10(ifelse(pops$pop == "prochloro", pops[[paste0("diam_", popcycle::REFRAC_INDEX[["prochloro"]], "_med")]],
                          pops[[paste0("diam_", popcycle::REFRAC_INDEX[["synecho"]], "_med")]]))
  pops$la <- log10(pops$abundance)
  t <- as.numeric(ff$time)
  oe <- log10(ff$opp_evt_ratio)
  W <- P$opp_evt_step_window_h * 3600
  # files within W before file b-1 and within W after file b (t is sorted)
  between <- function(from, to) { lo <- findInterval(from, t, left.open = TRUE) + 1L; hi <- findInterval(to, t); if (hi >= lo) lo:hi else integer() }
  win <- function(b) list(before = between(t[b - 1] - W, t[b - 1]), after = between(t[b], t[b] + W))
  d_oe <- rep(NA_real_, nrow(ff))
  for (b in 2:nrow(ff)) {
    w <- win(b)
    if (length(w$before) >= 5 && length(w$after) >= 5) d_oe[b] <- fmedian(oe[w$after]) - fmedian(oe[w$before])
  }
  cand <- which(abs(d_oe) > P$opp_evt_step)
  cand <- cand[order(-abs(d_oe[cand]))]
  bnd <- integer()
  for (b in cand) if (!any(abs(t[b] - t[bnd]) < W)) bnd <- c(bnd, b)
  bnd <- sort(bnd)
  if (!length(bnd)) return(none)
  seg <- findInterval(seq_len(nrow(ff)), bnd) + 1L
  rows <- list()
  flag_seg <- integer()
  med_diff <- function(x, side) stats::median(x[side == "after"], na.rm = TRUE) - stats::median(x[side == "before"], na.rm = TRUE)
  for (k in seq_along(bnd)) {
    b <- bnd[k]; w <- win(b)
    dT <- med_diff(ff$temp[c(w$before, w$after)], rep(c("before", "after"), c(length(w$before), length(w$after))))
    dS <- med_diff(ff$salinity[c(w$before, w$after)], rep(c("before", "after"), c(length(w$before), length(w$after))))
    # a flat-lined (gap-filled) thermosalinograph cannot show that the water is the same
    live <- function(x) length(unique(stats::na.omit(x))) >= 3
    tsg_ok <- all(sapply(w, function(i) live(ff$temp[i]) && live(ff$salinity[i])))
    stable <- tsg_ok && is.finite(dT) && is.finite(dS) && abs(dT) < P$stable_temp && abs(dS) < P$stable_salinity
    dd <- pops %>% mutate(side = ifelse(file_id %in% ff$file_id[w$before], "before", ifelse(file_id %in% ff$file_id[w$after], "after", NA))) %>%
      filter(!is.na(side)) %>% group_by(pop) %>%
      filter(sum(side == "before") >= 5, sum(side == "after") >= 5, stats::median(n_count) >= 20) %>%
      summarise(d_diam = med_diff(ld, side), d_abund = med_diff(la, side), .groups = "drop") %>%
      mutate(opposite = -sign(d_oe[b]) * d_diam,       # > 0: diameter moves against OPP/EVT
             with_oe = sign(d_oe[b]) * d_abund)         # > 0: calibrated abundance moves with OPP/EVT
    # smallest cells first: Prochlorococcus when it can be tested, else Synechococcus
    worst <- if (nrow(dd)) dd[order(dd$pop != "prochloro"), ][1, ] else data.frame(pop = NA, d_diam = NA, d_abund = NA, opposite = NA, with_oe = NA)
    broken <- stable && isTRUE(worst$opposite > P$opp_evt_step_diam_tol) && isTRUE(worst$with_oe > P$opp_evt_step_abund_tol)
    if (broken) flag_seg <- c(flag_seg, if (d_oe[b] < 0) seg[b] else seg[b - 1])   # lower-OPP/EVT side
    rows[[k]] <- data.frame(time = ff$time[b], d_oe = d_oe[b], d_temp = dT, d_sal = dS, stable = stable,
                            pop = worst$pop, d_diam = worst$d_diam, d_abund = worst$d_abund, broken = broken)
  }
  list(shifts = bind_rows(rows), flagged = ff$file_id[seg %in% flag_seg])
}

# Columns of a cruise parameter file, in order. NA (or an empty cell) means
# "use the default". Override columns (any scalar name of CURATION_DEFAULTS) are
# added after these, only for cruises that need them.
PARAM_COLUMNS <- c("cruise", "tcut1", "tcut1_gt_lt", "tcut2", "tcut2_gt_lt",
                   "stream_pressure_min", "stream_pressure_max", "exclude")
# optional override of the size limits (um), one pair per population of CURATION_DEFAULTS$size_limits
SIZE_LIMIT_COLUMNS <- as.vector(outer(c("_size_min", "_size_max"), names(CURATION_DEFAULTS$size_limits), function(a, b) paste0(b, a)))

#' Read per-cruise curation parameters from cruises/<cruise>/<cruise>.curation_params.tsv.
#'
#' * tcut1, tcut1_gt_lt, tcut2, tcut2_gt_lt: time cut-offs ("YYYY-mm-dd HH:MM";
#'   "leq" flags files at or before the time, "geq" at or after)
#' * stream_pressure_min, stream_pressure_max: stream pressure limits (psi)
#' * exclude: periods flagged as instrument problems,
#'   "YYYY-mm-dd HH:MM/YYYY-mm-dd HH:MM", several separated by ";"
#' * any scalar name of CURATION_DEFAULTS: overrides that default for this
#'   cruise, e.g. a column bead_offset with value 0.15
#' * <pop>_size_min, <pop>_size_max (e.g. prochloro_size_max): size limits (um)
#' * <step>_window_h, <step>_k, <step>_min_n (e.g. evt_count_k): spike filter
#'   of one step (SPIKE_STEPS); without them the step uses window_h, k, min_n
#' NA means "use the default". Unknown columns are an error, so a typo is not
#' silently ignored. Legacy files (lim1_1, lim1_2 and the spline limits) are
#' still read: lim1_* give the stream pressure, the rest is ignored.
#' @return list to pass as curate(d, params), with the cruise name in $cruise
read_curation_params <- function(tsv) {
  p <- as.list(readr::read_tsv(tsv, show_col_types = FALSE, col_types = readr::cols(.default = "c"), na = c("", "NA")))
  if (length(p[[1]]) != 1) stop(tsv, " must have exactly one row")
  scalars <- names(CURATION_DEFAULTS)[sapply(CURATION_DEFAULTS, function(v) is.numeric(v) && length(v) == 1)]
  size_cols <- SIZE_LIMIT_COLUMNS
  legacy <- "lim2_1" %in% names(p)
  if (!legacy) {
    unknown <- setdiff(names(p), c(PARAM_COLUMNS, scalars, size_cols, SPIKE_STEP_COLUMNS))
    if (length(unknown)) stop("unknown column(s) in ", tsv, ": ", paste(unknown, collapse = ", "))
  }
  num <- function(x, what) {
    if (is.null(x) || is.na(x)) return(NA_real_)
    v <- suppressWarnings(as.numeric(x))
    if (is.na(v)) stop(what, " must be a number in ", tsv, ", got ", x)
    v
  }
  ts <- function(x, what) {
    v <- as.POSIXct(x, format = "%Y-%m-%d %H:%M", tz = "UTC")
    if (is.na(v)) stop(what, " must be YYYY-mm-dd HH:MM in ", tsv, ", got ", x)
    v
  }
  out <- list(cruise = p$cruise)
  out$tcut <- list()
  for (i in 1:2) {
    t <- p[[paste0("tcut", i)]]; how <- p[[paste0("tcut", i, "_gt_lt")]]
    if (is.null(t) || is.na(t)) next
    if (!isTRUE(how %in% c("leq", "geq"))) stop("tcut", i, "_gt_lt must be leq or geq in ", tsv)
    out$tcut[[length(out$tcut) + 1]] <- list(time = ts(t, paste0("tcut", i)), how = how)
  }
  sp <- if (legacy) c(num(p$lim1_1, "lim1_1"), num(p$lim1_2, "lim1_2")) else
    c(num(p$stream_pressure_min, "stream_pressure_min"), num(p$stream_pressure_max, "stream_pressure_max"))
  if (!anyNA(sp)) out$stream_pressure <- sp
  else if (!all(is.na(sp))) stop("give both stream pressure limits or neither in ", tsv)
  if (!is.null(p$exclude) && !is.na(p$exclude)) {
    out$exclude <- lapply(strsplit(strsplit(p$exclude, ";")[[1]], "/"), function(r) {
      if (length(r) != 2) stop("bad exclude period in ", tsv, ": ", p$exclude)
      r <- c(ts(trimws(r[1]), "exclude"), ts(trimws(r[2]), "exclude"))
      if (r[1] > r[2]) stop("exclude period ends before it starts in ", tsv)
      r
    })
  }
  for (nm in intersect(names(p), c(scalars, SPIKE_STEP_COLUMNS))) { v <- num(p[[nm]], nm); if (!is.na(v)) out[[nm]] <- v }
  if (!legacy) {
    for (pop in names(CURATION_DEFAULTS$size_limits)) {
      lim <- c(num(p[[paste0(pop, "_size_min")]], paste0(pop, "_size_min")), num(p[[paste0(pop, "_size_max")]], paste0(pop, "_size_max")))
      if (all(is.na(lim))) next
      lim[is.na(lim)] <- CURATION_DEFAULTS$size_limits[[pop]][is.na(lim)]
      if (lim[1] >= lim[2]) stop(pop, " size limits must be min < max in ", tsv)
      out$size_limits[[pop]] <- lim
    }
  }
  out
}
read_manual_params <- read_curation_params   # former name

#' Write per-cruise parameters (the output of read_curation_params(), edited)
#' to a cruise TSV: PARAM_COLUMNS, then one column per default that differs
#' for this cruise. Values equal to the default are written as NA.
write_curation_params <- function(params, tsv, cruise = params$cruise) {
  if (is.null(cruise) || is.na(cruise)) stop("cruise name needed")
  fmt_t <- function(x) format(x, "%Y-%m-%d %H:%M", tz = "UTC")
  fmt_n <- function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)
  row <- setNames(as.list(rep(NA_character_, length(PARAM_COLUMNS))), PARAM_COLUMNS)
  row$cruise <- cruise
  for (i in seq_along(params$tcut)) {
    if (i > 2) stop("at most two time cut-offs")
    row[[paste0("tcut", i)]] <- fmt_t(params$tcut[[i]]$time)
    row[[paste0("tcut", i, "_gt_lt")]] <- params$tcut[[i]]$how
  }
  sp <- params$stream_pressure
  if (!is.null(sp) && !isTRUE(all.equal(sp, CURATION_DEFAULTS$stream_pressure))) {
    row$stream_pressure_min <- fmt_n(sp[1]); row$stream_pressure_max <- fmt_n(sp[2])
  }
  if (length(params$exclude)) row$exclude <- paste(sapply(params$exclude, function(r) paste(fmt_t(r), collapse = "/")), collapse = ";")
  scalars <- names(CURATION_DEFAULTS)[sapply(CURATION_DEFAULTS, function(v) is.numeric(v) && length(v) == 1)]
  for (nm in scalars) {
    v <- params[[nm]]
    if (!is.null(v) && !isTRUE(all.equal(v, CURATION_DEFAULTS[[nm]]))) row[[nm]] <- fmt_n(v)
  }
  # per-step spike filter: written when it differs from the value the step would inherit
  for (st in SPIKE_STEPS) for (nm in SPIKE_SETTINGS) {
    v <- params[[paste(st, nm, sep = "_")]]
    if (!is.null(v) && !isTRUE(all.equal(v, params[[nm]] %||% CURATION_DEFAULTS[[nm]]))) row[[paste(st, nm, sep = "_")]] <- fmt_n(v)
  }
  for (pop in names(CURATION_DEFAULTS$size_limits)) {
    lim <- params$size_limits[[pop]]
    if (is.null(lim)) next
    def <- CURATION_DEFAULTS$size_limits[[pop]]
    if (!isTRUE(all.equal(lim[1], def[1]))) row[[paste0(pop, "_size_min")]] <- fmt_n(lim[1])
    if (!isTRUE(all.equal(lim[2], def[2]))) row[[paste0(pop, "_size_max")]] <- fmt_n(lim[2])
  }
  readr::write_tsv(as.data.frame(row, check.names = FALSE), tsv, na = "NA")
  invisible(row)
}

# --------------------------------------------------------------------------- #
# Curation                                                                    #
# --------------------------------------------------------------------------- #

#' Curate one cruise.
#' @param d output of load_curation_data()
#' @param params list overriding CURATION_DEFAULTS (e.g. from read_manual_params())
#' @return list(files = per-file flag and reason, steps = per-step data for plotting, params)
curate <- function(d, params = list()) {
  P <- utils::modifyList(CURATION_DEFAULTS, params)
  f <- d$files
  f$flag <- 0L
  f$reason <- NA_character_
  steps <- list()

  set_flag <- function(ids, flag, reason) {
    sel <- f$file_id %in% ids & f$flag == 0
    f$flag[sel] <<- flag
    f$reason[sel] <<- reason
  }
  # generic step on a per-file variable
  # lim_on_center: apply lim to the rolling median (sustained departures) instead of single values
  run_step <- function(name, flag, x, time, ids, lim = NULL, hampel_args = NULL, log = TRUE, pop = NA, lim_on_center = FALSE) {
    active <- ids %in% f$file_id[f$flag == 0]
    y <- if (log) log10(x) else x
    status <- rep("kept", length(y))
    status[!active] <- "previously flagged"
    status[active & !is.finite(y)] <- "untested"   # no value (e.g. no beads gated, zero count): not flagged
    ok <- active & is.finite(y)
    center <- scale <- rep(NA_real_, length(y))
    if (!is.null(lim) && !lim_on_center) {
      out <- ok & (y < lim[1] | y > lim[2])
      status[out] <- paste0(name, "_limit")
      ok <- ok & !out
    }
    if (!is.null(hampel_args) && sum(ok) > hampel_args$min_n) {
      ha <- unclass(hampel_args)
      ha$jitter <- isTRUE(attr(hampel_args, "noise"))   # only noisy-period tests use the jitter
      if (length(ha$min_scale) == length(y)) ha$min_scale <- ha$min_scale[ok]
      h <- do.call(hampel, c(list(time = time[ok], x = y[ok]), ha))
      center[ok] <- h$center
      scale[ok] <- h$scale
      st <- status[ok]
      if (lim_on_center) {
        st[!is.na(h$center) & (h$center < lim[1] | h$center > lim[2])] <- paste0(name, "_limit")
      } else {
        st[!is.na(h$z) & abs(h$z) > hampel_args$k] <- paste0(name, "_spike")
      }
      if (!is.null(P$noise_ratio) && isTRUE(attr(hampel_args, "noise"))) {
        st[st == "kept" & !is.na(h$noisy) & h$noisy > P$noise_ratio] <- paste0(name, "_noisy")
      }
      status[ok] <- st
    }
    bad <- !(status %in% c("kept", "previously flagged", "untested"))
    set_flag(unique(ids[bad]), flag, NA)
    # record reason per file (first reason wins within a step)
    r <- tapply(status[bad], ids[bad], function(s) s[1])
    sel <- f$file_id %in% names(r) & is.na(f$reason) & f$flag == flag
    f$reason[sel] <<- r[f$file_id[sel]]
    steps[[name]] <<- data.frame(file_id = ids, time = time, pop = pop, value = if (log) y else x,
                                 center = center, scale = scale, status = status, log = log,
                                 lim1 = if (is.null(lim)) NA else lim[1], lim2 = if (is.null(lim)) NA else lim[2],
                                 k = if (is.null(hampel_args) || lim_on_center) NA else hampel_args$k)
  }
  H <- function(step, min_scale, noise = FALSE)
    structure(list(window_h = spike_setting(P, step, "window_h"), k = spike_setting(P, step, "k"), min_scale = min_scale,
                   min_n = spike_setting(P, step, "min_n")), noise = noise)

  # ---- Flag 1: instrument ----
  for (tc in P$tcut) {
    out <- if (tc$how == "leq") f$time <= tc$time else f$time >= tc$time
    set_flag(f$file_id[out], 1L, "tcut")
  }
  for (r in P$exclude) set_flag(f$file_id[f$time >= r[1] & f$time <= r[2]], 1L, "excluded")
  run_step("stream_pressure", 1L, f$stream_pressure, f$time, f$file_id, lim = P$stream_pressure, log = FALSE)
  run_step("event_rate", 1L, f$event_rate, f$time, f$file_id, hampel_args = H("event_rate", P$event_rate_min_scale))
  run_step("evt_count", 1L, f$evt_count, f$time, f$file_id, hampel_args = H("evt_count", P$evt_count_min_scale))

  # ---- Flag 2: virtual core ----
  # beads: gated bead fsc vs the bead position used by the filter, relative to the cruise median offset
  off <- log10(f$bead_fsc / f$bead_filter)
  off[is.na(f$bead_count) | f$bead_count < P$bead_min_count] <- NA   # untested
  off_med <- stats::median(off[f$flag == 0], na.rm = TRUE)
  hb <- H("beads", 0); hb$window_h <- P$bead_window_h; hb$min_n <- 3
  run_step("beads", 2L, off - off_med, f$time, f$file_id, lim = c(-1, 1) * P$bead_offset, log = FALSE,
           hampel_args = hb, lim_on_center = TRUE)
  # OPP/EVT shifts not absorbed by the abundance calibration
  sh <- opp_evt_shifts(f, d$stat, P, f$flag == 0)
  st_sh <- data.frame(file_id = f$file_id, time = f$time, pop = NA, value = log10(f$opp_evt_ratio), center = NA_real_, scale = NA_real_,
                      status = ifelse(f$flag != 0, "previously flagged", ifelse(f$file_id %in% sh$flagged, "opp_evt_shift", "kept")),
                      log = TRUE, lim1 = NA, lim2 = NA, k = NA)
  set_flag(sh$flagged, 2L, "opp_evt_shift")
  steps[["opp_evt_shift"]] <- st_sh
  attr(steps[["opp_evt_shift"]], "shifts") <- sh$shifts
  # OPP/EVT: band around the cruise median, then spikes
  oe_med <- stats::median(log10(f$opp_evt_ratio[f$flag == 0]), na.rm = TRUE)
  run_step("opp_evt", 2L, f$opp_evt_ratio, f$time, f$file_id, lim = oe_med + c(-1, 1) * P$opp_evt_band,
           hampel_args = H("opp_evt", P$opp_evt_min_scale))

  # ---- Flag 3: classification ----
  for (phyto in c("prochloro", "synecho")) {
    s <- d$stat[d$stat$pop == phyto, ]
    if (nrow(s) == 0) next
    ri <- popcycle::REFRAC_INDEX[[phyto]]
    col <- paste0("diam_", ri, "_med")
    # counting error of the median diameter (log10): 1.2533 * SD / sqrt(n), SD from the IQR
    sd_log <- log10(s[[paste0("diam_", ri, "_3q")]] / s[[paste0("diam_", ri, "_1q")]]) / 1.349
    ms <- pmax(P$size_min_scale, 1.2533 * sd_log / sqrt(pmax(s$n_count, 1)), na.rm = TRUE)
    run_step(paste0(phyto, "_size"), 3L, s[[col]], s$time, s$file_id, lim = log10(P$size_limits[[phyto]]),
             hampel_args = H(paste0(phyto, "_size"), ms, noise = TRUE), pop = phyto)
  }
  for (phyto in setdiff(unique(d$stat$pop), c("beads", "unknown"))) {
    s <- d$stat[d$stat$pop == phyto, ]
    ms <- P$abundance_poisson_factor * log10(exp(1)) / sqrt(pmax(s$n_count, 1))
    run_step(paste0(phyto, "_abundance"), 3L, s$abundance, s$time, s$file_id, hampel_args = H(paste0(phyto, "_abundance"), ms), pop = phyto)
  }

  list(cruise = d$cruise, files = f, steps = steps, params = P)
}

# --------------------------------------------------------------------------- #
# Plotting                                                                    #
# --------------------------------------------------------------------------- #

STATUS_COLORS <- c(kept = "grey20", "previously flagged" = "grey85", untested = "grey60", limit = "deepskyblue3",
                   spike = "red3", noisy = "darkorange", shift = "purple")
FLAG_COLORS <- c("0 kept" = "grey70", "1 instrument" = "darkorange", "2 virtual core" = "deepskyblue3", "3 classification" = "red3")
flag_label <- function(flag) names(FLAG_COLORS)[flag + 1]
step_status <- function(st) ifelse(st$status %in% c("kept", "previously flagged", "untested"), st$status, sub("^.*_", "", st$status))

#' Interactive overview (plotly): one panel per step on a shared, zoomable time
#' axis, points coloured by status, and a top row with the flag of every file.
#' Hover shows the file name, time, value and status.
plot_overview <- function(res, panel_height = 110) {
  # keep the embedded data small: values to 4 digits, file names in the hover
  # of the top row (every file) and of flagged points only, and no points
  # already flagged by an earlier step. Times as UTC strings: plotly.js reads
  # epoch ms as the browser's local time.
  ms <- function(t) format(t, "%Y-%m-%d %H:%M:%S", tz = "UTC")
  hover <- "%{text}<br>%{x|%Y-%m-%d %H:%M}<br>%{y}<extra>%{fullData.name}</extra>"
  f <- res$files
  f$flag_lab <- factor(flag_label(f$flag), levels = names(FLAG_COLORS))
  f$txt <- ifelse(f$flag == 0, f$file_id, paste(f$file_id, f$reason))
  panel <- function(df, y, color, colors, title, size) {
    plotly::plot_ly(x = ms(df$time), y = y, color = color, colors = colors, type = "scattergl", mode = "markers",
                    marker = list(size = size), text = df$txt, showlegend = FALSE) %>%
      plotly::layout(yaxis = list(title = list(text = title, font = list(size = 10))))
  }
  panels <- list(panel(f, f$flag_lab, f$flag_lab, FLAG_COLORS, "flag", 4) %>%
                   plotly::layout(yaxis = list(categoryorder = "array", categoryarray = names(FLAG_COLORS))))
  for (s in names(res$steps)) {
    st <- res$steps[[s]]
    st$st <- factor(step_status(st), levels = names(STATUS_COLORS))
    st <- st[is.finite(st$value) & st$st != "previously flagged", ]
    if (!nrow(st)) next
    st <- st[order(st$st != "kept"), ]
    st$txt <- ifelse(st$st %in% c("kept", "untested"), "", st$file_id)
    panels[[length(panels) + 1]] <- panel(st, signif(st$value, 4), st$st, STATUS_COLORS, s, 3)
  }
  n <- length(panels)
  p <- plotly::subplot(panels, nrows = n, shareX = TRUE, titleY = TRUE, margin = 0.004,
                       heights = c(0.6, rep(1, n - 1)) / (0.6 + n - 1)) %>%
    plotly::layout(xaxis = list(type = "date"), hovermode = "closest") %>%
    plotly::config(displaylogo = FALSE)
  p <- plotly::plotly_build(p)
  h <- panel_height * (0.6 + n - 1)   # set after the build, which drops it
  p$height <- h
  p$x$layout$height <- h
  p$x$attrs <- NULL   # inputs already copied into the traces
  # one hover template per trace (given to plot_ly it is repeated for every point)
  for (i in seq_along(p$x$data)) p$x$data[[i]]$hovertemplate <- hover
  p
}

#' Cruise track coloured by flag (flagged files drawn on top).
plot_track <- function(d, res) {
  pos <- d$stat %>% distinct(file_id, lat, lon) %>%
    inner_join(res$files[, c("file_id", "flag")], by = "file_id") %>%
    filter(is.finite(lat), is.finite(lon))
  if (!nrow(pos)) return(NULL)
  wrap <- diff(range(pos$lon)) > 180            # crosses the date line
  if (wrap) pos$lon <- ifelse(pos$lon < 0, pos$lon + 360, pos$lon)
  pos$flag_lab <- factor(flag_label(pos$flag), levels = names(FLAG_COLORS))
  pos <- pos[order(pos$flag != 0), ]
  pad <- max(0.5, 0.1 * max(diff(range(pos$lon)), diff(range(pos$lat))))
  xl <- range(pos$lon) + c(-pad, pad); yl <- range(pos$lat) + c(-pad, pad)
  p <- ggplot(pos, aes(lon, lat))
  if (requireNamespace("maps", quietly = TRUE)) {
    world <- ggplot2::map_data(if (wrap) "world2" else "world")
    p <- p + geom_polygon(aes(long, lat, group = group), data = world, fill = "grey90", color = "grey60", linewidth = 0.2)
  }
  p + geom_point(aes(color = flag_lab), size = 0.8) + scale_color_manual(values = FLAG_COLORS, name = NULL, drop = FALSE) +
    coord_quickmap(xlim = xl, ylim = yl) + labs(x = "longitude", y = "latitude") + theme_bw() + theme(legend.position = "bottom")
}

plot_step <- function(st, title = NULL) {
  sh <- attr(st, "shifts")   # before any subsetting drops it
  st$status2 <- step_status(st)
  cols <- STATUS_COLORS
  # break rolling line and band at data gaps longer than 1 h
  tt <- sort(unique(st$time))
  seg <- cumsum(c(1, diff(as.numeric(tt)) > 3600))
  st$seg <- seg[match(st$time, tt)]
  st <- st[order(st$status2 != "previously flagged", st$status2 != "kept"), ]
  p <- ggplot(st, aes(time, value)) +
    geom_point(aes(color = status2), size = 0.8, alpha = 0.6) +
    geom_line(aes(y = center, group = seg), data = st[!is.na(st$center), ][order(st$time[!is.na(st$center)]), ], color = "seagreen", linewidth = 0.3) +
    scale_color_manual(values = cols, name = NULL) +
    labs(title = title, x = NULL, y = if (st$log[1]) "log10 value" else "value") +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
  if (!is.na(st$k[1])) {
    s <- st[!is.na(st$center), ]
    p <- p + geom_ribbon(aes(ymin = center - k * scale, ymax = center + k * scale, group = seg), data = s[order(s$time), ], fill = "seagreen", alpha = 0.12)
  }
  if (!is.null(sh) && nrow(sh)) p <- p + geom_vline(aes(xintercept = time, linetype = ifelse(broken, "lost cells", ifelse(stable, "absorbed", "water changes"))),
                                                     data = sh, color = "purple", alpha = 0.6) +
    scale_linetype_manual(values = c("lost cells" = "solid", absorbed = "dotted", "water changes" = "dashed"), name = "OPP/EVT shift")
  if (!is.na(st$lim1[1])) p <- p + geom_hline(yintercept = c(st$lim1[1], st$lim2[1]), linetype = "dashed", color = "deepskyblue3")
  p
}


#' Outlier table: one row per file with file, flag and reason (NA when kept)
outlier_table <- function(res) {
  data.frame(file = res$files$file_id, flag = res$files$flag, reason = ifelse(res$files$flag == 0, NA, res$files$reason))
}

flag_summary <- function(res) {
  f <- res$files
  data.frame(reason = c("total", sort(unique(na.omit(f$reason)))),
             files = c(sum(f$flag != 0), as.integer(table(f$reason)[sort(unique(na.omit(f$reason)))])),
             pct = round(100 * c(mean(f$flag != 0), as.integer(table(f$reason)[sort(unique(na.omit(f$reason)))]) / nrow(f)), 2))
}
