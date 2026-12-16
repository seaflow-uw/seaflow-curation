# Estimate the OPP/EVT exponent b from abrupt OPP/EVT shifts in steady water.
# Needs protoall/<cruise>.rds (curate() output for every cruise) and proto_all.csv (cruise list) in the working directory.
source("~/Documents/Codes/seaflow-curation/prototype/curate.R")
cruises <- readr::read_csv("proto_all.csv", show_col_types = FALSE)$cruise
W <- 3600
one <- function(cr) tryCatch({
  d <- suppressWarnings(load_curation_data(file.path("~/Documents/DATA/pico_v2", cr, paste0(cr, ".outlier.db"))))
  res <- readRDS(file.path("protoall", paste0(cr, ".rds")))
  sh <- attr(res$steps$opp_evt_shift, "shifts")
  if (is.null(sh) || !nrow(sh)) return(NULL)
  sh <- sh[sh$stable & !sh$broken, ]
  if (!nrow(sh)) return(NULL)
  act <- res$files$file_id[is.na(res$files$reason) | !(res$files$reason %in% c("tcut", "stream_pressure_limit", "event_rate_spike", "evt_count_spike", "beads_limit"))]
  f <- d$files %>% filter(file_id %in% act, is.finite(log10(opp_evt_ratio))) %>% arrange(time)
  t <- as.numeric(f$time)
  s <- d$stat %>% filter(file_id %in% act, pop %in% c("prochloro", "synecho", "picoeuk")) %>%
    mutate(raw = log10(n_count / (flow_rate * file_duration)), diam = log10(diam_lwr_med))
  bind_rows(lapply(seq_len(nrow(sh)), function(k) {
    b <- match(as.numeric(sh$time[k]), t); if (is.na(b) || b < 2) return(NULL)
    bef <- f$file_id[t >= t[b - 1] - W & t <= t[b - 1]]; aft <- f$file_id[t >= t[b] & t <= t[b] + W]
    doe <- median(log10(f$opp_evt_ratio[f$file_id %in% aft])) - median(log10(f$opp_evt_ratio[f$file_id %in% bef]))
    s %>% filter(file_id %in% c(bef, aft)) %>% mutate(side = ifelse(file_id %in% aft, "a", "b")) %>% group_by(pop) %>%
      filter(sum(side == "a") >= 5, sum(side == "b") >= 5, median(n_count) >= 20) %>%
      summarise(d_raw = median(raw[side == "a"]) - median(raw[side == "b"]), d_diam = median(diam[side == "a"]) - median(diam[side == "b"]), .groups = "drop") %>%
      mutate(cruise = cr, inst = d$inst, time = sh$time[k], d_oe = doe)
  }))
}, error = function(e) { message(cr, ": ", conditionMessage(e)); NULL })
x <- bind_rows(parallel::mclapply(cruises, one, mc.cores = 8))
saveRDS(x, "step_b.rds")
slope <- function(z) if (nrow(z) >= 5) unname(coef(MASS::rlm(d_raw ~ 0 + d_oe, z, maxit = 100))[1]) else NA
set.seed(1)
r <- x %>% group_by(inst, pop) %>% group_modify(function(z, k) {
  cr <- unique(z$cruise)
  bs <- replicate(500, { s <- sample(cr, replace = TRUE); slope(bind_rows(lapply(s, function(c) z[z$cruise == c, ]))) })
  tibble(shifts = nrow(z), cruises = length(cr), b_step = round(slope(z), 2),
         ci_lo = round(quantile(bs, .05, na.rm = TRUE), 2), ci_hi = round(quantile(bs, .95, na.rm = TRUE), 2))
}) %>% ungroup()
ex <- readr::read_csv("~/Documents/Codes/popcycle/inst/abundance/opp-evt-exponent.csv", show_col_types = FALSE) %>% mutate(inst = as.character(instrument))
print(as.data.frame(left_join(r, ex %>% select(inst, pop, b_influx = b), by = c("inst", "pop")) %>% arrange(pop, inst)))
cat("\nper-cruise step slopes (>= 3 shifts), 751/989:\n")
print(as.data.frame(x %>% filter(inst %in% c("751", "989")) %>% group_by(inst, cruise, pop) %>% filter(n() >= 3) %>%
  summarise(n = n(), slope = round(coef(lm(d_raw ~ 0 + d_oe))[1], 2), .groups = "drop") %>% tidyr::pivot_wider(names_from = pop, values_from = slope)))
