#!/usr/bin/env Rscript
# Twins inside the ACS matched pseudo-panel (2026-12-11). One state per call.
# Adds a twin-first-birth flag to the saved headship design panels (A all
# women, B householder/spouse/partner) and splits them into twin and
# singleton first births, for the unchanged first-birth event-study estimator.
#
# Twin flag: among the mother's own coresident children (MOMLOC links in the
# extract27 roster), the two oldest have the same age in years. Proxy: it also
# counts siblings born under a year apart. Post-birth mothers carry their own
# flag; event-0 anchor mothers carry theirs; each matched childless donor
# inherits the flag of her anchor mother (hs_anchor). Read-only on inputs;
# writes only under OUTDIR/states/statefip_XX.
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages(library(data.table))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
st <- as.integer(Sys.getenv("STATEFIP", Sys.getenv("SLURM_ARRAY_TASK_ID")))
part <- Sys.getenv("PARTITION_DIR"); designs_in <- Sys.getenv("DESIGNS_DIR"); outroot <- Sys.getenv("OUTDIR")
stopifnot(is.finite(st), nzchar(part), nzchar(designs_in), nzchar(outroot))
out <- file.path(outroot, "states", sprintf("statefip_%02d", st))
if (dir.exists(out) && length(list.files(out))) stop("state OUTDIR non-empty: ", out)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

h <- as.data.table(readRDS(file.path(part, sprintf("statefip_%02d", st), "housing_narrow.rds")))
h <- h[, .(SAMPLE = num(SAMPLE), YEAR = num(YEAR), SERIAL = num(SERIAL), PERNUM = num(PERNUM),
           MOMLOC = num(MOMLOC), AGE = num(AGE))]
kids <- h[MOMLOC > 0 & !is.na(AGE) & AGE < 999 & MOMLOC != PERNUM]
setorder(kids, SAMPLE, YEAR, SERIAL, MOMLOC, -AGE)
fam <- kids[, .(n_kids = .N, a1 = AGE[1], a2 = if (.N >= 2) AGE[2] else NA_real_), by = .(SAMPLE, YEAR, SERIAL, MOMLOC)]
fam[, twin := n_kids >= 2 & a1 == a2]
fam[, key := paste(SAMPLE, YEAR, SERIAL, MOMLOC, sep = ":")]
rm(h, kids); invisible(gc())

counts <- list()
for (d in c("A", "B")) {
  z <- as.data.table(readRDS(file.path(designs_in, sprintf("statefip_%02d", st), paste0("design_", d, ".rds"))))
  z[, key := paste(num(source_sample), num(source_year), num(source_serial), num(source_pernum), sep = ":")]
  mo <- z$hs_role == "mother"
  m <- match(z$key, fam$key)
  z[, hs_twin := NA]
  z[mo, hs_twin := fam$twin[m[mo]]]
  # concordance: the roster's oldest child age should equal the event time
  a1 <- fam$a1[m]
  conc <- mean(a1[mo] == num(z$event_time[mo]), na.rm = TRUE)
  anchors <- z[mo & num(event_time) == 0 & !is.na(hs_twin), .(hs_anchor, hs_twin)]
  anchors <- anchors[!duplicated(hs_anchor)]
  dn <- !mo
  z[dn, hs_twin := anchors$hs_twin[match(z$hs_anchor[dn], anchors$hs_anchor)]]
  counts[[d]] <- data.table(design = d, statefip = st,
    mother_rows = sum(mo), mother_no_roster = sum(mo & is.na(m)),
    mother_twin_rows = sum(mo & z$hs_twin %in% TRUE),
    anchors = sum(mo & num(z$event_time) == 0), twin_anchors = sum(anchors$hs_twin),
    donor_rows = sum(dn), donor_no_anchor_flag = sum(dn & is.na(z$hs_twin)),
    donor_twin_rows = sum(dn & z$hs_twin %in% TRUE),
    oldest_age_equals_event_share = conc)
  z[, key := NULL]
  saveRDS(as.data.frame(z[hs_twin %in% TRUE]), file.path(out, paste0("design_", d, "_twin.rds")), compress = FALSE)
  saveRDS(as.data.frame(z[hs_twin %in% FALSE]), file.path(out, paste0("design_", d, "_single.rds")), compress = FALSE)
  rm(z); invisible(gc())
}
fwrite(rbindlist(counts), file.path(out, "twin_counts.csv"))
message("TWINS_ES_STATE_COMPLETE ", st)
