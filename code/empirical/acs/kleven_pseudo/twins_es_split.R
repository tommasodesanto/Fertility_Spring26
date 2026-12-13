#!/usr/bin/env Rscript
# Split-sample and binned check of the twin gap (2026-12-13). Copy of
# twins_es_gap.R with MODE: early (survey years 2005-11), late (2012-19),
# bins (full sample, post-birth event times pooled in pairs 0-1, 2-3, ..., 10).
# Original header:
# Twin-minus-singleton event-study gap inside the ACS pseudo-panel (2026-12-11).
# Pools design_<D>_twin and design_<D>_single across states and estimates
#   Y = sum_e b_e 1[e] + g twin + sum_{e != -2} d_e 1[e] twin + FE(state, age, year) + u
# weighted by the matching weight wgt, clustered by source household.
# d_e is the twin-minus-singleton difference at event e relative to e = -2.
# Housing coding follows estimate_national_first_birth_housing.R
# (rooms 1:27 and 30 valid, cap 9; bedrooms 1:22, (x-1) capped at 5; OWNERSHP 1/2).
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({library(data.table); library(fixest)})
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
d <- Sys.getenv("DESIGN"); base <- Sys.getenv("TWINS_OUT")
mode <- Sys.getenv("MODE"); stopifnot(mode %in% c("early", "late", "bins"))
out <- file.path(base, "gap_check", paste0(d, "_", mode))
if (dir.exists(out) && length(list.files(out))) stop("OUTDIR non-empty: ", out)
dir.create(out, recursive = TRUE)
rd <- function(g) rbindlist(lapply(sort(Sys.glob(file.path(base, "states", "statefip_*", sprintf("design_%s_%s.rds", d, g)))), readRDS))
z <- rbind(rd("twin")[, twin := 1], rd("single")[, twin := 0])
z <- z[as.character(source_origin) == "ACS" & num(from_cps) == 0 & as.character(gender) == "Women" &
       num(wgt) > 0 & num(event_time) %in% -5:10]
z[, ev := num(event_time)]
if (mode == "early") z <- z[num(source_year) <= 2011]
if (mode == "late") z <- z[num(source_year) >= 2012]
if (mode == "bins") z[ev >= 0, ev := 2 * floor(ev / 2)]
r <- num(z$rooms_raw); z[, rooms9 := fifelse(r %in% c(1:27, 30), pmin(r, 9), NA_real_)]
b <- num(z$bedrooms_raw); z[, bedrooms5 := fifelse(b %in% 1:22, pmin(pmax(b - 1, 0), 5), NA_real_)]
o <- num(z$ownershp_raw); z[, ownership_lw := fifelse(o %in% c(1, 2), as.numeric(o == 1), NA_real_)]
z[, w := num(wgt)]
res <- list(); curves <- list()
for (y in c("rooms9", "bedrooms5", "ownership_lw")) {
  f <- feols(as.formula(paste0(y, " ~ i(ev, ref = -2) + twin + i(ev, twin, ref = -2) | statefip + age_factor + doiy_factor")),
             data = z, weights = ~w, cluster = ~source_hh_cluster, notes = FALSE)
  bb <- coef(f); V <- vcov(f)
  nm <- function(e) paste0("ev::", e, ":twin")
  has <- function(e) nm(e) %in% names(bb)
  for (e in setdiff(sort(unique(z$ev)), -2)) curves[[length(curves) + 1]] <- data.table(outcome = y, event_time = e,
    gap = if (has(e)) bb[[nm(e)]] else NA_real_, se = if (has(e)) sqrt(V[nm(e), nm(e)]) else NA_real_)
  curves[[length(curves) + 1]] <- data.table(outcome = y, event_time = -2, gap = 0, se = 0)
  a <- nm(if (mode == "bins") 2 else 3); c1 <- nm(-1)
  ok <- has(3) && has(-1)
  res[[y]] <- data.table(outcome = y, contrast = "+3_minus_-1", gap = if (ok) bb[[a]] - bb[[c1]] else NA_real_,
    se = if (ok) sqrt(V[a, a] + V[c1, c1] - 2 * V[a, c1]) else NA_real_, nobs = nobs(f),
    twin_rows = sum(z$twin == 1 & !is.na(z[[y]])), clusters = uniqueN(z$source_hh_cluster))
  message(y, " done ", Sys.time())
}
fwrite(rbindlist(curves)[order(outcome, event_time)], file.path(out, "twin_gap_curves.csv"))
fwrite(rbindlist(res), file.path(out, "twin_gap_contrast.csv"))
fwrite(z[, .(rows = .N, anchors = uniqueN(hs_anchor[hs_role == "mother" & ev == 0])), by = .(twin, ev)][order(twin, ev)],
       file.path(out, "twin_counts_by_event.csv"))
message("TWIN_GAP_COMPLETE ", d)
