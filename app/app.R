# SeaFlow curation review app.
#
# Pick a cruise, look at each curation step, adjust that step's settings and
# see the result update; save the settings to the cruise parameter file in this
# repo when satisfied. Same code as the pipeline (../curate.R), so what you see
# is what curateSF.R produces.
#
# Run from the command line: Rscript -e "shiny::runApp('~/Documents/Codes/seaflow-curation/app')"
# Run from R:   shiny::runApp("~/Documents/Codes/seaflow-curation/app")
# Data folder: SEAFLOW_DATA_DIR (popcycle databases, one folder per cruise,
#              default ~/Documents/DATA/pico_v2).

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(plotly)
})

REPO <- normalizePath("..")
suppressMessages(source(file.path(REPO, "curate.R")))
DATA_DIR <- path.expand(Sys.getenv("SEAFLOW_DATA_DIR", "~/Documents/DATA/pico"))
D <- CURATION_DEFAULTS

# --------------------------------------------------------------------------- #
# Settings: which step uses which, labels                                     #
# --------------------------------------------------------------------------- #

SCALARS <- names(D)[sapply(D, function(v) is.numeric(v) && length(v) == 1)]
SIZE_POPS <- names(D$size_limits)

# settings of each step; "abundance" stands for every <pop>_abundance step
STEP_PARAMS <- list(
  stream_pressure = c("stream_pressure_min", "stream_pressure_max"),
  event_rate = "event_rate_min_scale",
  evt_count = "evt_count_min_scale",
  beads = c("bead_offset", "bead_window_h", "bead_min_count"),
  opp_evt_shift = c("opp_evt_step", "opp_evt_step_window_h", "opp_evt_step_diam_tol", "opp_evt_step_abund_tol",
                    "stable_temp", "stable_salinity"),
  opp_evt = c("opp_evt_band", "opp_evt_min_scale"),
  prochloro_size = c("prochloro_size_min", "prochloro_size_max", "size_min_scale", "noise_ratio"),
  synecho_size = c("synecho_size_min", "synecho_size_max", "size_min_scale", "noise_ratio"),
  abundance = "abundance_poisson_factor"
)
# rolling spike filter: each step in SPIKE_STEPS has its own window_h, k, min_n
# (<step>_window_h ...). window_h, k, min_n themselves are what a step uses
# without its own value; they have no input (kept as read from the cruise file).
SPIKE_PARAMS <- SPIKE_SETTINGS
SPIKE_COL_STEP <- setNames(rep(SPIKE_STEPS, each = length(SPIKE_SETTINGS)), SPIKE_STEP_COLUMNS)
SPIKE_COL_SETTING <- setNames(rep(SPIKE_SETTINGS, times = length(SPIKE_STEPS)), SPIKE_STEP_COLUMNS)

PARAM_INFO <- list(
  window_h = list("Window (h)", 0.5, "Rolling window, centred on each file"),
  k = list("k (robust SDs)", 0.5, "A file is a spike when it is more than k robust SDs from the rolling median"),
  min_n = list("Min. neighbours", 1, "Files with fewer neighbours in their window are not tested"),
  noise_ratio = list("Noise ratio", 0.5, "Local jitter / cruise-typical jitter above which a period is flagged as noisy"),
  stream_pressure_min = list("Min. (psi)", 0.01, NULL),
  stream_pressure_max = list("Max. (psi)", 0.01, NULL),
  event_rate_min_scale = list("Noise floor (log10)", 0.005, "Smallest robust SD of the spike test"),
  evt_count_min_scale = list("Noise floor (log10)", 0.005, "Smallest robust SD of the spike test"),
  bead_offset = list("Max. offset (log10)", 0.01, "Flag when the rolling median of the bead offset is beyond +/- this"),
  bead_window_h = list("Rolling window (h)", 0.25, NULL),
  bead_min_count = list("Min. beads per file", 1, "Files with fewer gated beads are not tested"),
  opp_evt_step = list("Shift size (log10)", 0.01, "Change of the 1-h median OPP/EVT that counts as a shift"),
  opp_evt_step_window_h = list("Window each side (h)", 0.25, NULL),
  opp_evt_step_diam_tol = list("Diameter tolerance (log10)", 0.005, "Diameter moving against OPP/EVT by more than this ..."),
  opp_evt_step_abund_tol = list("Abundance tolerance (log10)", 0.01, "... and abundance moving with it by more than this: lost cells"),
  stable_temp = list("Steady temperature (deg C)", 0.01, "Shifts are tested only in steady water"),
  stable_salinity = list("Steady salinity", 0.005, NULL),
  opp_evt_band = list("Band around median (log10)", 0.05, "Flag files outside the cruise median +/- this"),
  opp_evt_min_scale = list("Noise floor (log10)", 0.005, "Smallest robust SD of the spike test"),
  size_min_scale = list("Noise floor (log10)", 0.001, "Smallest robust SD of the spike test (both populations)"),
  abundance_poisson_factor = list("Counting-noise factor", 0.1, "Noise floor = factor x counting error (all populations)")
)
for (pop in SIZE_POPS) {
  PARAM_INFO[[paste0(pop, "_size_min")]] <- list("Min. diameter (um)", 0.05, NULL)
  PARAM_INFO[[paste0(pop, "_size_max")]] <- list("Max. diameter (um)", 0.05, NULL)
}
for (nm in SPIKE_STEP_COLUMNS) PARAM_INFO[[nm]] <- PARAM_INFO[[SPIKE_COL_SETTING[[nm]]]]
ALL_PARAMS <- c(SCALARS, "stream_pressure_min", "stream_pressure_max", paste0(rep(SIZE_POPS, each = 2), c("_size_min", "_size_max")),
                SPIKE_STEP_COLUMNS)

STEP_LABELS <- c(stream_pressure = "Stream pressure (psi)", event_rate = "Event rate (events/s)", evt_count = "EVT count",
                 beads = "Bead fsc vs filter bead position (log10, cruise offset removed; files with enough beads)",
                 opp_evt_shift = "OPP/EVT shifts: purple solid = lost cells (flagged), dotted = absorbed by the calibration, dashed = water changes",
                 opp_evt = "OPP/EVT ratio")
step_label <- function(s) {
  if (!is.na(STEP_LABELS[s])) return(STEP_LABELS[[s]])
  if (grepl("_size$", s)) return(paste(sub("_size$", "", s), "median diameter (um)"))
  if (grepl("_abundance$", s)) return(paste(sub("_abundance$", "", s), "calibrated abundance (cells/uL)"))
  s
}

# value of a setting in an effective parameter list (defaults + cruise)
param_value <- function(P, nm) {
  if (nm %in% SCALARS) return(P[[nm]])
  if (nm %in% SPIKE_STEP_COLUMNS) return(P[[nm]] %||% P[[SPIKE_COL_SETTING[[nm]]]])
  if (nm == "stream_pressure_min") return(P$stream_pressure[1])
  if (nm == "stream_pressure_max") return(P$stream_pressure[2])
  pop <- sub("_size_(min|max)$", "", nm)
  P$size_limits[[pop]][if (grepl("_min$", nm)) 1 else 2]
}
DEFAULT_VALUES <- setNames(lapply(ALL_PARAMS, function(nm) param_value(D, nm)), ALL_PARAMS)

# JavaScript condition: show a setting when the selected step uses it
param_condition <- function(nm) {
  steps <- names(STEP_PARAMS)[sapply(STEP_PARAMS, function(v) nm %in% v)]
  parts <- character()
  named <- setdiff(steps, "abundance")
  if (length(named)) parts <- sprintf("[%s].indexOf(input.step) >= 0", paste0("'", named, "'", collapse = ","))
  if ("abundance" %in% steps) parts <- c(parts, "/_abundance$/.test(input.step)")
  paste(parts, collapse = " || ")
}
params_of_step <- function(s) {
  p <- STEP_PARAMS[[s]] %||% (if (grepl("_abundance$", s)) STEP_PARAMS$abundance else character())
  c(p, SPIKE_STEP_COLUMNS[SPIKE_COL_STEP == s])
}

param_input <- function(nm) {
  info <- PARAM_INFO[[nm]]
  def <- DEFAULT_VALUES[[nm]]
  lab <- tagList(info[[1]], if (!is.null(info[[3]])) tooltip(icon("circle-info", class = "text-muted"), info[[3]]),
                 br(), span(class = "text-muted small", paste0("default ", format(def))))
  div(class = "param", numericInput(paste0("p_", nm), label = lab, value = def, step = info[[2]], width = "160px"))
}

# --------------------------------------------------------------------------- #
# Parameters as a list for curate() / write_curation_params()                 #
# --------------------------------------------------------------------------- #

fmt_time <- function(t) {
  if (!length(t)) return(character())
  if (!inherits(t, "POSIXct")) return(rep("", length(t)))   # NA: no cut-off
  out <- format(t, "%Y-%m-%d %H:%M", tz = "UTC")
  out[is.na(t)] <- ""
  out
}
parse_time <- function(x) {
  if (is.null(x) || length(x) == 0) return(NULL)
  if (is.numeric(x)) return(as.POSIXct(x / 1000, origin = "1970-01-01", tz = "UTC"))
  suppressWarnings(lubridate::ymd_hms(x, truncated = 3, tz = "UTC"))
}

# UI state (named values + cut-offs + excluded periods) <-> parameter list
state_from_params <- function(p) {
  P <- utils::modifyList(D, p)
  v <- setNames(lapply(ALL_PARAMS, function(nm) param_value(P, nm)), ALL_PARAMS)
  leq <- Filter(function(x) x$how == "leq", p$tcut %||% list())
  geq <- Filter(function(x) x$how == "geq", p$tcut %||% list())
  v$start_cut <- if (length(leq)) max(do.call(c, lapply(leq, `[[`, "time"))) else NA   # flag at or before
  v$end_cut <- if (length(geq)) min(do.call(c, lapply(geq, `[[`, "time"))) else NA     # flag at or after
  v$exclude <- p$exclude %||% list()
  v
}
params_from_state <- function(v, cruise) {
  out <- list(cruise = cruise)
  same <- function(a, b) isTRUE(all.equal(as.numeric(a), as.numeric(b)))
  for (nm in SCALARS) if (!same(v[[nm]], D[[nm]])) out[[nm]] <- v[[nm]]
  # a step's spike filter is kept when it differs from what the step inherits
  for (nm in SPIKE_STEP_COLUMNS) if (!same(v[[nm]], v[[SPIKE_COL_SETTING[[nm]]]])) out[[nm]] <- v[[nm]]
  sp <- c(v$stream_pressure_min, v$stream_pressure_max)
  if (!same(sp, D$stream_pressure)) out$stream_pressure <- sp
  for (pop in SIZE_POPS) {
    lim <- c(v[[paste0(pop, "_size_min")]], v[[paste0(pop, "_size_max")]])
    if (!same(lim, D$size_limits[[pop]])) out$size_limits[[pop]] <- lim
  }
  out$tcut <- list()
  if (!is.na(v$start_cut)) out$tcut[[length(out$tcut) + 1]] <- list(time = v$start_cut, how = "leq")
  if (!is.na(v$end_cut)) out$tcut[[length(out$tcut) + 1]] <- list(time = v$end_cut, how = "geq")
  if (length(v$exclude)) out$exclude <- v$exclude
  out
}
same_params <- function(a, b) isTRUE(all.equal(a, b, check.attributes = FALSE))

flagged_status <- function(status) !(status %in% c("kept", "previously flagged", "untested"))
step_counts <- function(res) sapply(res$steps, function(st) length(unique(st$file_id[flagged_status(st$status)])))

# --------------------------------------------------------------------------- #
# Plots                                                                       #
# --------------------------------------------------------------------------- #

hex <- function(col) grDevices::rgb(t(grDevices::col2rgb(col)), maxColorValue = 255)   # R colour names -> CSS
# plotly x values: UTC date strings. plotly.js reads numbers (ms since 1970) on a
# date axis as the browser's local time, which would shift every point, band and
# box selection by the UTC offset; strings are shown as they are.
fx <- function(t) format(t, "%Y-%m-%d %H:%M:%S", tz = "UTC")
HOVER <- "%{text}<br>%{x|%Y-%m-%d %H:%M}<br>%{y:.4g}<extra>%{fullData.name}</extra>"

# keep what is sent to the browser small: one hover template per trace (given
# to plot_ly it is repeated for every point) and no copy of the inputs
slim <- function(p, hover = HOVER) {
  p <- plotly_build(p)
  # with a transition the widget redraws with Plotly.react, which keeps the
  # zoom of the same plot (uirevision); without, it purges and redraws
  p$x$layout$transition <- list(duration = 0)
  for (i in seq_along(p$x$data)) if (!is.null(p$x$data[[i]]$text)) p$x$data[[i]]$hovertemplate <- hover
  p$x$attrs <- NULL
  p
}

# rolling line with gaps > 1 h broken
gap_line <- function(time, y) {
  o <- order(time); time <- time[o]; y <- y[o]
  brk <- which(diff(as.numeric(time)) > 3600)
  ord <- order(c(seq_along(time), brk + 0.5))   # an NA after each gap
  list(x = c(fx(time), rep(NA, length(brk)))[ord], y = c(y, rep(NA, length(brk)))[ord])
}

# periods flagged by hand (excluded periods and time cut-offs), as start/end pairs
manual_periods <- function(P, files) {
  rng <- range(files$time)
  c(P$exclude, lapply(P$tcut, function(tc) if (tc$how == "leq") c(rng[1], tc$time) else c(tc$time, rng[2])))
}

plot_step_ly <- function(st, revision, newly, unflagged, periods = list()) {
  sh <- attr(st, "shifts")
  lg <- isTRUE(st$log[1])
  tr <- if (lg) function(v) 10^v else identity
  st$s <- step_status(st)
  st <- st[is.finite(st$value), ]
  p <- plot_ly(source = "step")
  for (lev in names(STATUS_COLORS)) {
    s <- st[st$s == lev, ]
    if (!nrow(s)) next
    small <- lev %in% c("kept", "previously flagged", "untested")
    p <- add_trace(p, x = fx(s$time), y = signif(tr(s$value), 5), type = "scattergl", mode = "markers", name = lev,
                   marker = list(color = hex(STATUS_COLORS[[lev]]), size = if (small) 4 else 6, opacity = if (lev == "kept") 0.6 else 0.9),
                   text = s$file_id)
  }
  c_ok <- st[!is.na(st$center), ]
  if (nrow(c_ok)) {
    l <- gap_line(c_ok$time, signif(tr(c_ok$center), 5))
    p <- add_trace(p, x = l$x, y = l$y, type = "scattergl", mode = "lines", name = "rolling median",
                   line = list(color = "seagreen", width = 1.5), hoverinfo = "skip")
    if (!is.na(st$k[1])) {
      for (sgn in c(1, -1)) {
        l <- gap_line(c_ok$time, signif(tr(c_ok$center + sgn * c_ok$k * c_ok$scale), 5))
        p <- add_trace(p, x = l$x, y = l$y, type = "scattergl", mode = "lines", name = "+/- k robust SDs", legendgroup = "band",
                       showlegend = sgn == 1, line = list(color = "seagreen", width = 0.8, dash = "dot"), hoverinfo = "skip")
      }
    }
  }
  rings <- list(list(ids = newly, name = "newly flagged (vs saved)", color = "black"),
                list(ids = unflagged, name = "no longer flagged (vs saved)", color = "forestgreen"))
  for (r in rings) {
    s <- st[st$file_id %in% r$ids, ]
    if (nrow(s)) p <- add_trace(p, x = fx(s$time), y = tr(s$value), type = "scattergl", mode = "markers", name = r$name,
                                marker = list(symbol = "circle-open", size = 11, color = r$color, line = list(width = 1.5)),
                                text = s$file_id)
  }
  # excluded periods and cut-offs: light red bands behind the data
  shapes <- lapply(periods, function(r) list(type = "rect", xref = "x", yref = "paper", x0 = fx(r[1]), x1 = fx(r[2]), y0 = 0, y1 = 1,
                                             fillcolor = "rgba(220, 53, 69, 0.12)", line = list(width = 0), layer = "below"))
  if (!is.na(st$lim1[1])) for (y in tr(c(st$lim1[1], st$lim2[1])))
    shapes[[length(shapes) + 1]] <- list(type = "line", xref = "paper", x0 = 0, x1 = 1, y0 = y, y1 = y,
                                         line = list(color = "deepskyblue", dash = "dash", width = 1))
  if (!is.null(sh) && nrow(sh)) for (i in seq_len(nrow(sh))) {
    dash <- if (isTRUE(sh$broken[i])) "solid" else if (isTRUE(sh$stable[i])) "dot" else "dash"
    shapes[[length(shapes) + 1]] <- list(type = "line", yref = "paper", y0 = 0, y1 = 1, x0 = fx(sh$time[i]), x1 = fx(sh$time[i]),
                                         line = list(color = "purple", dash = dash, width = 1))
  }
  p %>%
    layout(uirevision = revision,   # same plot: keep its zoom when the settings change; another plot: full view
           xaxis = list(type = "date", title = ""),
           yaxis = list(type = if (lg) "log" else "linear", title = ""),
           shapes = shapes, legend = list(orientation = "h", y = -0.12), hovermode = "closest", dragmode = "zoom",
           margin = list(t = 10)) %>%
    config(displaylogo = FALSE, modeBarButtonsToRemove = list("lasso2d")) %>%
    event_register("plotly_brushed") %>%
    slim()
}

POP_COLORS <- c(prochloro = "#1f77b4", synecho = "#ff7f0e", picoeuk = "#2ca02c", croco = "#9467bd")

plot_curated_ly <- function(d, res, what, show_flagged, revision) {
  pops <- intersect(c("prochloro", "synecho", "picoeuk", "croco"), unique(d$stat$pop))
  s <- d$stat[d$stat$pop %in% pops, ]
  s$flag <- res$files$flag[match(s$file_id, res$files$file_id)]
  if (!show_flagged) s <- s[s$flag == 0, ]
  if (what == "diameter") {
    s$y <- s$diam_lwr_med
    for (pp in intersect(names(popcycle::REFRAC_INDEX), pops)) {
      i <- s$pop == pp
      s$y[i] <- s[[paste0("diam_", popcycle::REFRAC_INDEX[[pp]], "_med")]][i]
    }
  } else s$y <- s$abundance
  panels <- lapply(pops, function(pp) {
    x <- s[s$pop == pp & is.finite(s$y) & s$y > 0, ]
    p <- plot_ly(source = "curated")
    if (show_flagged && any(x$flag != 0)) {
      xf <- x[x$flag != 0, ]
      p <- add_trace(p, x = fx(xf$time), y = signif(xf$y, 4), type = "scattergl", mode = "markers", name = "flagged",
                     marker = list(color = hex("grey75"), size = 4), text = xf$file_id, showlegend = FALSE)
    }
    xk <- x[x$flag == 0, ]
    add_trace(p, x = fx(xk$time), y = signif(xk$y, 4), type = "scattergl", mode = "markers", name = pp,
              marker = list(size = 4, opacity = 0.6, color = POP_COLORS[[pp]]), text = xk$file_id, showlegend = FALSE) %>%
      layout(yaxis = list(type = "log", title = list(text = pp, font = list(size = 11))))
  })
  subplot(panels, nrows = length(panels), shareX = TRUE, titleY = TRUE, margin = 0.01) %>%
    layout(uirevision = revision, xaxis = list(type = "date"), hovermode = "closest", margin = list(t = 10)) %>%
    config(displaylogo = FALSE) %>%
    slim()
}

#' Cruise track coloured by flag, with coastlines; zoomable. Degrees of latitude
#' and longitude are drawn at their true ratio at the cruise's mean latitude.
plot_track_ly <- function(d, res, revision = NULL) {
  pos <- d$stat[!duplicated(d$stat$file_id), c("file_id", "time", "lat", "lon")]
  pos <- pos[is.finite(pos$lat) & is.finite(pos$lon), ]
  m <- match(pos$file_id, res$files$file_id)
  pos$flag <- res$files$flag[m]; pos$reason <- res$files$reason[m]
  pos <- pos[!is.na(pos$flag), ]
  validate(need(nrow(pos) > 0, "No positions in the stat table."))
  wrap <- diff(range(pos$lon)) > 180            # crosses the date line
  if (wrap) pos$lon <- ifelse(pos$lon < 0, pos$lon + 360, pos$lon)
  pad <- max(0.5, 0.15 * max(diff(range(pos$lon)), diff(range(pos$lat))))
  xl <- range(pos$lon) + c(-pad, pad); yl <- range(pos$lat) + c(-pad, pad)
  p <- plot_ly(source = "track")
  # coastlines of the region (and well beyond, for zooming out)
  if (requireNamespace("maps", quietly = TRUE)) {
    w <- ggplot2::map_data(if (wrap) "world2" else "world")
    far <- 30
    keep <- unique(w$group[w$long > xl[1] - far & w$long < xl[2] + far & w$lat > yl[1] - far & w$lat < yl[2] + far])
    w <- w[w$group %in% keep, ]
    brk <- c(diff(w$group) != 0, FALSE)        # NA between polygons
    idx <- order(c(seq_len(nrow(w)), which(brk) + 0.5))
    p <- add_trace(p, x = c(w$long, rep(NA, sum(brk)))[idx], y = c(w$lat, rep(NA, sum(brk)))[idx],
                   type = "scatter", mode = "lines", line = list(color = "grey", width = 0.8),
                   hoverinfo = "skip", showlegend = FALSE)
  }
  pos$lab <- factor(flag_label(pos$flag), levels = names(FLAG_COLORS))
  for (lev in levels(pos$lab)) {           # kept first, flagged on top
    s <- pos[pos$lab == lev, ]
    if (!nrow(s)) next
    p <- add_trace(p, x = round(s$lon, 4), y = round(s$lat, 4), type = "scattergl", mode = "markers", name = lev,
                   marker = list(color = hex(FLAG_COLORS[[lev]]), size = if (lev == "0 kept") 4 else 6),
                   text = paste0(s$file_id, "<br>", fmt_time(s$time), ifelse(is.na(s$reason), "", paste0("<br>", s$reason))))
  }
  p %>%
    layout(uirevision = revision,
           xaxis = list(title = "longitude", range = xl, zeroline = FALSE),
           yaxis = list(title = "latitude", range = yl, zeroline = FALSE,
                        scaleanchor = "x", scaleratio = 1 / cos(mean(pos$lat) * pi / 180)),
           legend = list(orientation = "h", y = -0.1), hovermode = "closest", margin = list(t = 10)) %>%
    config(displaylogo = FALSE, scrollZoom = TRUE) %>%
    slim(hover = "%{text}<br>lat %{y:.3f}, lon %{x:.3f}<extra>%{fullData.name}</extra>")
}

# --------------------------------------------------------------------------- #
# UI                                                                          #
# --------------------------------------------------------------------------- #

cruises <- sort(intersect(list.dirs(DATA_DIR, full.names = FALSE, recursive = FALSE),
                          list.dirs(file.path(REPO, "cruises"), full.names = FALSE, recursive = FALSE)))
cruises <- cruises[file.exists(file.path(DATA_DIR, cruises, paste0(cruises, ".outlier.db")))]

ui <- page_sidebar(
  title = "SeaFlow curation",
  theme = bs_theme(version = 5, preset = "shiny"),
  fillable = FALSE,
  tags$head(tags$style(HTML("
    .param .form-group { margin-bottom: 0.5rem; }
    .param label { font-size: 0.85rem; line-height: 1.2; }
    .spike-params { border-left: 1px solid #dee2e6; padding-left: 1rem; }
    .param.changed input.form-control { background-color: #fff3cd !important; border-color: #e0a800; }
    #step .radio label { font-size: 0.85rem; }
    .sel-bar { font-size: 0.85rem; }")),
    # mark settings that differ from the default
    tags$script(HTML("
      $(document).on('shiny:connected', function() {
        Shiny.addCustomMessageHandler('mark_changed', function(m) {
          var el = document.getElementById(m.id);
          if (el) el.closest('.param').classList.toggle('changed', m.changed);
        });
      });"))),
  useBusyIndicators(),
  sidebar = sidebar(
    width = 330,
    selectInput("cruise", "Cruise", choices = c("choose a cruise" = "", cruises)),
    uiOutput("status"),
    div(class = "d-flex gap-2 flex-wrap",
        actionButton("save", "Save settings", class = "btn-primary btn-sm", icon = icon("floppy-disk")),
        actionButton("revert", "Revert to saved", class = "btn-outline-secondary btn-sm")),
    accordion(
      open = FALSE,
      accordion_panel(
        "Database", icon = icon("database"),
        p(class = "small", "Replace the outlier table of the popcycle database with these flags (save the settings first)."),
        actionButton("to_db", "Write flags to database", class = "btn-outline-danger btn-sm")
      )
    )
  ),
  navset_card_underline(
    id = "tabs",
    nav_panel(
      "Steps",
      layout_sidebar(
        sidebar = sidebar(
          width = 250,
          radioButtons("step", "Step (files flagged)", choices = c("(choose a cruise)" = "none")),
          hr(class = "my-1"),
          tags$label(class = "form-label", icon("scissors"), "Excluded periods"),
          uiOutput("cuts_list"),
          div(class = "form-text",
              "To add one: Box Select in the plot toolbar, drag across the period, then Exclude this period. ",
              "A period from the start or to the end of the cruise trims it.")
        ),
        uiOutput("step_header"),
        div(class = "d-flex flex-wrap gap-3 align-items-end step-params",
            lapply(setdiff(ALL_PARAMS, c(SPIKE_PARAMS, SPIKE_STEP_COLUMNS)), function(nm) conditionalPanel(param_condition(nm), param_input(nm))),
            lapply(SPIKE_STEPS, function(st) conditionalPanel(sprintf("input.step == '%s'", st), class = "spike-params",
                             div(class = "d-flex flex-wrap gap-3 align-items-end",
                                 div(class = "small fw-semibold pb-2", "Spike filter:"),
                                 lapply(SPIKE_STEP_COLUMNS[SPIKE_COL_STEP == st], param_input)))),
            div(class = "pb-3", actionButton("reset_step", "Reset this step to defaults", class = "btn-outline-secondary btn-sm"))),
        uiOutput("selection_bar"),
        plotlyOutput("step_plot", height = "480px"),
        tableOutput("shift_table")
      )
    ),
    nav_panel("Overview", p(class = "small text-muted", "All steps on one time axis; top row: flag of each file."),
              plotlyOutput("overview", height = "auto")),
    nav_panel("Summary",
              layout_columns(
                card(card_header("Files flagged, by reason: saved settings vs now"), tableOutput("summary_table")),
                card(card_header("Files whose flag changed"), DT::DTOutput("changed_table"))
              )),
    nav_panel("Curated data",
              div(class = "d-flex gap-4",
                  radioButtons("curated_what", NULL, c("abundance", "diameter"), inline = TRUE),
                  checkboxInput("curated_flagged", "show flagged files (grey)", FALSE)),
              plotlyOutput("curated", height = "700px")),
    nav_panel("Cruise track", p(class = "small text-muted", "Drag to zoom, scroll to zoom in or out, double-click to reset; hover for the file."),
              plotlyOutput("track", height = "650px"))
  )
)

# --------------------------------------------------------------------------- #
# Server                                                                      #
# --------------------------------------------------------------------------- #

server <- function(input, output, session) {
  cur <- reactiveValues(cruise = NULL, d = NULL, saved = NULL, res_saved = NULL, params_file = NULL, db = NULL)
  v <- do.call(reactiveValues, c(DEFAULT_VALUES, list(start_cut = NA, end_cut = NA, exclude = list())))
  sel <- reactiveVal(NULL)    # period selected on the step plot

  # push a state into the inputs and the reactive values
  set_state <- function(st) {
    for (nm in names(st)) v[[nm]] <- st[[nm]]
    for (nm in ALL_PARAMS) updateNumericInput(session, paste0("p_", nm), value = st[[nm]])
  }
  state_now <- function() {
    s <- reactiveValuesToList(v)
    s[c(ALL_PARAMS, "start_cut", "end_cut", "exclude")]
  }

  load_cruise <- function(cr) {
    withProgress(message = paste("Loading", cr), value = 0.2, {
      db <- file.path(DATA_DIR, cr, paste0(cr, ".outlier.db"))
      pf <- file.path(REPO, "cruises", cr, paste0(cr, ".curation_params.tsv"))
      d <- suppressWarnings(load_curation_data(db))
      incProgress(0.4, detail = "curating with the saved settings")
      st <- state_from_params(read_curation_params(pf))
      saved <- params_from_state(st, cr)
      cur$res_saved <- curate(d, saved)
      cur$d <- d; cur$saved <- saved; cur$params_file <- pf; cur$db <- db; cur$cruise <- cr
      sel(NULL)
      set_state(st)
    })
  }

  # ---- cruise choice, with a warning for unsaved changes ----
  observeEvent(input$cruise, {
    req(input$cruise)
    if (identical(input$cruise, cur$cruise)) return()
    if (!is.null(cur$cruise) && dirty()) {
      showModal(modalDialog(
        title = "Unsaved changes",
        paste0("The settings of ", cur$cruise, " have changed and are not saved. Discard the changes and open ", input$cruise, "?"),
        footer = tagList(actionButton("discard_go", "Discard and switch", class = "btn-danger"),
                         actionButton("discard_stay", "Keep editing"))))
    } else load_cruise(input$cruise)
  })
  observeEvent(input$discard_go, { removeModal(); load_cruise(input$cruise) })
  observeEvent(input$discard_stay, { removeModal(); updateSelectInput(session, "cruise", selected = cur$cruise) })

  # ---- inputs -> state ----
  lapply(ALL_PARAMS, function(nm) observeEvent(input[[paste0("p_", nm)]], {
    x <- input[[paste0("p_", nm)]]
    if (is.numeric(x) && length(x) == 1 && is.finite(x)) v[[nm]] <- x
  }, ignoreInit = TRUE))

  params <- reactive({ req(cur$cruise); params_from_state(state_now(), cur$cruise) })
  params_d <- debounce(params, 400)
  dirty <- reactive(!is.null(cur$saved) && !same_params(params(), cur$saved))

  res <- reactive({
    req(cur$d)
    p <- params_d()
    req(identical(p$cruise, cur$cruise))
    tryCatch(curate(cur$d, p), error = function(e) {
      showNotification(paste("Curation failed:", conditionMessage(e)), type = "error", duration = NULL)
      NULL
    })
  })

  changes <- reactive({
    r <- res(); req(r, cur$res_saved)
    a <- cur$res_saved$files; b <- r$files
    m <- data.frame(file = b$file_id, time = b$time, saved_flag = a$flag[match(b$file_id, a$file_id)],
                    saved_reason = a$reason[match(b$file_id, a$file_id)], flag = b$flag, reason = b$reason)
    m$change <- ifelse(m$saved_flag == 0 & m$flag != 0, "newly flagged",
                ifelse(m$saved_flag != 0 & m$flag == 0, "no longer flagged",
                ifelse(m$flag != 0 & m$saved_reason != m$reason, "other reason", NA)))
    m[!is.na(m$change), ]
  })

  # ---- status ----
  output$status <- renderUI({
    req(cur$d)
    r <- res(); req(r)
    f <- r$files; ch <- changes()
    overrides <- setdiff(names(params()), c("cruise", "tcut"))
    tagList(
      p(class = "small mb-1", strong(cur$d$cruise), paste0(" (instrument ", cur$d$inst, "), ", nrow(f), " files")),
      p(class = "small mb-1", sprintf("%.1f%% flagged (1: %.1f%%, 2: %.1f%%, 3: %.1f%%)", 100 * mean(f$flag != 0),
                                      100 * mean(f$flag == 1), 100 * mean(f$flag == 2), 100 * mean(f$flag == 3))),
      if (dirty()) div(class = "alert alert-warning py-1 px-2 small mb-2",
                       strong("Unsaved changes. "),
                       sprintf("vs saved: %d newly flagged, %d no longer flagged.", sum(ch$change == "newly flagged"),
                               sum(ch$change == "no longer flagged")))
      else div(class = "alert alert-success py-1 px-2 small mb-2", "Settings saved."),
      if (length(overrides)) p(class = "small text-muted mb-2", "Not default: ", paste(overrides, collapse = ", "))
    )
  })

  # ---- steps ----
  observe({
    r <- res(); req(r)
    n <- step_counts(r)
    n0 <- step_counts(cur$res_saved)
    lab <- mapply(function(s, k) {
      k0 <- n0[s]
      if (!is.na(k0) && k0 != k) sprintf("%s (%d, saved %d)", s, k, k0) else sprintf("%s (%d)", s, k)
    }, names(n), n)
    selected <- isolate(input$step)
    if (is.null(selected) || !(selected %in% names(n))) selected <- names(n)[1]
    updateRadioButtons(session, "step", choiceNames = unname(lab), choiceValues = names(n), selected = selected)
  })

  observeEvent(input$reset_step, {
    req(input$step)
    for (nm in params_of_step(input$step)) {
      v[[nm]] <- DEFAULT_VALUES[[nm]]
      updateNumericInput(session, paste0("p_", nm), value = DEFAULT_VALUES[[nm]])
    }
  })
  observeEvent(input$revert, {
    req(cur$saved)
    set_state(state_from_params(cur$saved))
  })

  # highlight settings that differ from the default
  observe({
    for (nm in ALL_PARAMS) {
      changed <- !isTRUE(all.equal(as.numeric(v[[nm]]), as.numeric(DEFAULT_VALUES[[nm]])))
      session$sendCustomMessage("mark_changed", list(id = paste0("p_", nm), changed = changed))
    }
  })

  output$step_header <- renderUI({
    r <- res(); req(r, input$step %in% names(r$steps))
    s <- input$step
    st <- r$steps[[s]]
    n <- sum(flagged_status(st$status)); n_prev <- sum(st$status == "previously flagged")
    tagList(h5(step_label(s)),
            p(class = "small text-muted",
              sprintf("%d values flagged by this step; %d files flagged by an earlier step (light grey). ", n, n_prev),
              "Black rings: flagged now, not with the saved settings; green rings: the reverse. Red bands: excluded periods. Drag to zoom, double-click to reset."))
  })

  output$step_plot <- renderPlotly({
    r <- res(); req(r, input$step %in% names(r$steps))
    ch <- changes()
    plot_step_ly(r$steps[[input$step]], paste(cur$cruise, input$step), ch$file[ch$change == "newly flagged"], ch$file[ch$change == "no longer flagged"],
                 periods = manual_periods(r$params, cur$d$files))
  })

  output$shift_table <- renderTable({
    r <- res(); req(r, input$step == "opp_evt_shift")
    sh <- attr(r$steps$opp_evt_shift, "shifts")
    req(nrow(sh))
    sh$time <- fmt_time(sh$time)
    sh
  }, digits = 3, caption = "OPP/EVT shifts: changes of the 1-h medians across each shift", caption.placement = "top")

  # plotly events, read from the input plotly sets (what event_data() reads,
  # without its "not registered" warnings before the plots are drawn)
  plotly_event <- function(event, src) {
    x <- input[[paste(event, src, sep = "-")]]
    if (is.null(x)) NULL else jsonlite::fromJSON(x)
  }


  # ---- selected period -> cut-offs / excluded periods ----
  observeEvent(plotly_event("plotly_brushed", "step"), {
    ev <- plotly_event("plotly_brushed", "step")
    if (!is.null(ev$x)) sel(parse_time(unlist(ev$x)))
  })
  output$selection_bar <- renderUI({
    s <- sel()
    # the row is always there (same height), so the plot does not move while a box is drawn
    if (is.null(s)) return(div(class = "sel-bar d-flex align-items-center mb-2 text-muted small", style = "min-height: 31px;",
                               "To exclude a period: Box Select in the plot toolbar, then drag across it."))
    div(class = "sel-bar d-flex gap-2 align-items-center flex-wrap mb-2", style = "min-height: 31px;",
        span("Selected:", strong(fmt_time(lubridate::floor_date(s[1], "minute"))), "to",
             strong(fmt_time(lubridate::ceiling_date(s[2], "minute")))),
        actionButton("sel_exclude", "Exclude this period", class = "btn-outline-danger btn-sm"),
        actionButton("sel_clear", "Clear", class = "btn-link btn-sm"))
  })
  observeEvent(input$sel_exclude, {
    s <- sel(); req(s)
    v$exclude <- c(v$exclude, list(c(lubridate::floor_date(s[1], "minute"), lubridate::ceiling_date(s[2], "minute"))))
    sel(NULL)
  })
  observeEvent(input$sel_clear, sel(NULL))

  # current cut-offs and periods, each with a remove link
  output$cuts_list <- renderUI({
    item <- function(label, when, id) div(
      class = "d-flex justify-content-between align-items-center small py-1 border-bottom",
      span(span(class = "text-muted", label), br(), when),
      tags$a(href = "#", class = "text-danger", title = "Remove", icon("xmark"),
             onclick = sprintf("Shiny.setInputValue('remove_cut', '%s', {priority: 'event'}); return false;", id)))
    ex <- v$exclude
    items <- c(
      if (inherits(v$start_cut, "POSIXct")) list(item("Flag files at or before", fmt_time(v$start_cut), "start")),
      if (inherits(v$end_cut, "POSIXct")) list(item("Flag files at or after", fmt_time(v$end_cut), "end")),
      lapply(seq_along(ex), function(i) item(paste("Excluded period", i), tagList(fmt_time(ex[[i]][1]), " to", br(), fmt_time(ex[[i]][2])), paste0("p", i))))
    if (!length(items)) return(p(class = "small text-muted", "None (times in UTC)."))
    tagList(items, p(class = "small text-muted mt-1", "Times in UTC."))
  })
  observeEvent(input$remove_cut, {
    id <- input$remove_cut
    if (id == "start") v$start_cut <- NA
    else if (id == "end") v$end_cut <- NA
    else v$exclude <- v$exclude[-as.integer(sub("^p", "", id))]
  })

  # ---- other tabs ----
  output$overview <- renderPlotly({
    r <- res(); req(r)
    p <- plot_overview(r, panel_height = 90)
    p$x$layout$uirevision <- cur$cruise
    p$x$layout$transition <- list(duration = 0)
    p
  })

  output$summary_table <- renderTable({
    r <- res(); req(r, cur$res_saved)
    a <- flag_summary(cur$res_saved); b <- flag_summary(r)
    m <- merge(data.frame(reason = a$reason, saved = a$files), data.frame(reason = b$reason, now = b$files), all = TRUE)
    m[is.na(m)] <- 0
    m$change <- m$now - m$saved
    m$`now (%)` <- round(100 * m$now / nrow(r$files), 2)
    m[order(m$reason != "total", m$reason), ]
  }, digits = 2)

  output$changed_table <- DT::renderDT({
    ch <- changes()
    ch$time <- fmt_time(ch$time)
    DT::datatable(ch[, c("file", "time", "change", "saved_reason", "reason")], rownames = FALSE,
                  options = list(pageLength = 15, dom = "ftip"), selection = "none")
  })

  output$curated <- renderPlotly({
    r <- res(); req(r)
    what <- input$curated_what %||% "abundance"
    plot_curated_ly(cur$d, r, what, isTRUE(input$curated_flagged), paste(cur$cruise, what))
  })

  output$track <- renderPlotly({
    r <- res(); req(r)
    plot_track_ly(cur$d, r, revision = cur$cruise)
  })

  # ---- save ----
  observeEvent(input$save, {
    req(cur$cruise)
    p <- params()
    tryCatch({
      write_curation_params(p, cur$params_file, cruise = cur$cruise)
      cur$saved <- params_from_state(state_from_params(read_curation_params(cur$params_file)), cur$cruise)
      cur$res_saved <- curate(cur$d, cur$saved)
      showNotification(paste("Saved", sub(paste0(REPO, "/"), "", cur$params_file, fixed = TRUE),
                             "(commit it in the seaflow-curation repo)"), type = "message")
    }, error = function(e) showNotification(paste("Not saved:", conditionMessage(e)), type = "error", duration = NULL))
  })

  observeEvent(input$to_db, {
    r <- res(); req(r)
    if (dirty()) {
      showModal(modalDialog(title = "Save first", "Save the settings first, so the database holds flags the saved settings reproduce.",
                            easyClose = TRUE))
      return()
    }
    showModal(modalDialog(
      title = "Replace the database outlier table?",
      p(paste0("This replaces the outlier table of ", cur$db, " with these flags (", nrow(r$files), " files, ",
               round(100 * mean(r$files$flag != 0), 1), "% flagged). The current table cannot be recovered.")),
      footer = tagList(modalButton("Cancel"), actionButton("to_db_go", "Replace", class = "btn-danger"))))
  })
  observeEvent(input$to_db_go, {
    removeModal()
    r <- res(); req(r)
    tryCatch({
      popcycle::reset_outlier_table(cur$db)
      popcycle::save_outliers(cur$db, outliers = data.frame(file_id = r$files$file_id, flag = r$files$flag))
      showNotification(paste("Outlier table of", basename(cur$db), "replaced"), type = "message")
    }, error = function(e) showNotification(paste("Database not updated:", conditionMessage(e)), type = "error", duration = NULL))
  })
}

shinyApp(ui, server)
