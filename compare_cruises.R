#!/usr/bin/env Rscript
# Curate every cruise and tabulate, per cruise, the % of files flagged by each
# step. Compare with an earlier run of this script (--previous) to see which
# cruises moved after a popcycle, data or settings change, and/or with
# reference outlier tables (--reference, e.g. the legacy curation).
#
# usage: Rscript compare_cruises.R [options] DATA_DIR OUT_CSV [cruise ...]
#   DATA_DIR  folder with one folder per cruise holding <cruise>.outlier.db (e.g. pico_v2)
#   OUT_CSV   per-cruise table to write
#   cruise    cruises to run (default: every cruise in DATA_DIR with a folder in cruises/)

find_repo <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f) == 0) "." else dirname(normalizePath(f))
}
repo <- find_repo()
source(file.path(repo, "curate.R"))

parser <- optparse::OptionParser(
  usage = "usage: %prog [options] DATA_DIR OUT_CSV [cruise ...]",
  option_list = list(
    optparse::make_option("--previous", help = "earlier OUT_CSV of this script: add *_change columns and list cruises that moved"),
    optparse::make_option("--reference", help = "folder of reference <cruise>.outliers.tsv or <cruise>.tsv (file, flag): add agreement columns"),
    optparse::make_option("--outliers", help = "folder where to write <cruise>.outliers.tsv (file, flag, reason)"),
    optparse::make_option("--threshold", type = "double", default = 1, help = "change in % of files that counts as moved [default %default]"),
    optparse::make_option("--cores", type = "integer", default = 6, help = "cruises run in parallel [default %default]")
  )
)
pa <- optparse::parse_args2(parser)
o <- pa$options
o$args <- pa$args
if (length(o$args) < 2) {
  optparse::print_help(parser)
  quit(save = "no", status = 1)
}
data_dir <- normalizePath(o$args[1])
out_csv <- o$args[2]
cruises <- o$args[-(1:2)]
if (length(cruises) == 0) {
  cruises <- intersect(list.dirs(data_dir, full.names = FALSE, recursive = FALSE),
                       list.dirs(file.path(repo, "cruises"), full.names = FALSE, recursive = FALSE))
}
if (!is.null(o$outliers)) dir.create(o$outliers, showWarnings = FALSE, recursive = TRUE)

# steps, with population-specific reasons pooled (e.g. prochloro_size_spike -> size_spike)
STEPS <- c("tcut", "excluded", "stream_pressure_limit", "event_rate_spike", "evt_count_spike",
           "beads_limit", "opp_evt_shift", "opp_evt_limit", "opp_evt_spike",
           "size_limit", "size_spike", "size_noisy", "abundance_spike")

one <- function(cr) {
  db <- file.path(data_dir, cr, paste0(cr, ".outlier.db"))
  res <- curate(load_curation_data(db), read_curation_params(file.path(repo, "cruises", cr, paste0(cr, ".curation_params.tsv"))))
  if (!is.null(o$outliers)) readr::write_tsv(outlier_table(res), file.path(o$outliers, paste0(cr, ".outliers.tsv")), na = "NA")
  f <- res$files
  step <- factor(sub("^(prochloro|synecho|picoeuk|croco)_", "", f$reason), levels = STEPS)
  row <- data.frame(cruise = cr, inst = popcycle::get_inst(db), files = nrow(f),
                    flagged = 100 * mean(f$flag != 0), flag1 = 100 * mean(f$flag == 1),
                    flag2 = 100 * mean(f$flag == 2), flag3 = 100 * mean(f$flag == 3))
  row <- cbind(row, as.data.frame(as.list(setNames(100 * as.numeric(table(step)) / nrow(f), STEPS))))
  if (!is.null(o$reference)) {
    ref_file <- file.path(o$reference, paste0(cr, c(".outliers.tsv", ".tsv")))
    ref_file <- ref_file[file.exists(ref_file)][1]
    if (!is.na(ref_file)) {
      ref <- readr::read_tsv(ref_file, show_col_types = FALSE)
      m <- merge(data.frame(file = f$file_id, new = f$flag != 0), data.frame(file = ref$file, ref = ref$flag != 0))
      row$ref_flagged <- 100 * mean(m$ref)
      row$agree <- 100 * mean(m$new == m$ref)
      row$ref_only <- 100 * mean(m$ref & !m$new)
      row$new_only <- 100 * mean(m$new & !m$ref)
    }
  }
  row
}

message("curating ", length(cruises), " cruises with popcycle ", packageVersion("popcycle"))
rows <- parallel::mclapply(cruises, function(cr) tryCatch(one(cr), error = function(e) {
  message(cr, ": ", conditionMessage(e)); data.frame(cruise = cr, error = conditionMessage(e))
}), mc.cores = o$cores)
tab <- dplyr::bind_rows(rows)
num <- vapply(tab, is.numeric, logical(1)) & names(tab) != "files"
tab[num] <- lapply(tab[num], round, 2)
tab$popcycle <- as.character(packageVersion("popcycle"))

if (!is.null(o$previous)) {
  prev <- readr::read_csv(o$previous, show_col_types = FALSE)
  cols <- intersect(c("flagged", "flag1", "flag2", "flag3", STEPS), names(prev))
  p <- prev[match(tab$cruise, prev$cruise), cols]
  for (cc in cols) tab[[paste0(cc, "_change")]] <- round(tab[[cc]] - p[[cc]], 2)
  moved <- tab[!is.na(tab$flagged_change) & apply(abs(tab[paste0(cols, "_change")]) >= o$threshold, 1, any, na.rm = TRUE), ]
  cat(sprintf("\n%d of %d cruises moved by >= %.1f%% of files in at least one step (vs %s):\n",
              nrow(moved), nrow(tab), o$threshold, o$previous))
  if (nrow(moved)) {
    print(as.data.frame(moved[, c("cruise", "flagged", "flagged_change")]), row.names = FALSE)
  }
  new_cruises <- setdiff(tab$cruise, prev$cruise)
  if (length(new_cruises)) cat("not in the previous run:", paste(new_cruises, collapse = ", "), "\n")
}

readr::write_csv(tab, out_csv, na = "")
cat(sprintf("\n%d cruises, %d files; median %% flagged %.1f; written to %s\n",
            nrow(tab), sum(tab$files, na.rm = TRUE), stats::median(tab$flagged, na.rm = TRUE), out_csv))
if ("agree" %in% names(tab)) cat(sprintf("median agreement with reference: %.1f%%\n", stats::median(tab$agree, na.rm = TRUE)))
if ("error" %in% names(tab) && any(!is.na(tab$error))) {
  cat("errors:\n"); print(tab[!is.na(tab$error), c("cruise", "error")], row.names = FALSE)
}
