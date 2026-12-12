#!/usr/bin/env Rscript
# Twins inside the ACS pseudo-panel: dynamic first stage, dynamic 2SLS and
# age-at-first-birth splits (2026-12-11). Reads the twin/single design panels
# written by twins_es_build.R and the extract27 roster; read-only on inputs.
#
# Children: a mother's own coresident children (MOMLOC links); matched donors
# are childless by construction, so their count is 0.
# Age at first birth: age - event time (equals the anchor's age at first birth
# for donors, by the matching construction).
#
# Reduced forms (same as twins_es_gap.R), for outcomes rooms9, bedrooms5,
# ownership_lw, n_kids, kids2, kids3:
#   Y = i(ev, ref -2) + twin + i(ev, twin, ref -2) | state + age + year
# Per-event ratio beta_e = RF_y(e) / RF_nkids(e) (delta-method SE, RF covariance ignored).
# Pooled 2SLS: endogenous n_kids x post, instrument twin x post, same exogenous.
# Weights: matching weight wgt; SEs clustered by source household.
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({library(data.table); library(fixest)})
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
d <- Sys.getenv("DESIGN"); band <- Sys.getenv("AGE_BAND", "all")
base <- Sys.getenv("TWINS_OUT"); part <- Sys.getenv("PARTITION_DIR")
out <- file.path(base, "fs", paste0(d, "_", band))
if (dir.exists(out) && length(list.files(out))) stop("OUTDIR non-empty: ", out)
dir.create(out, recursive = TRUE)
lo_hi <- switch(band, all = c(0, 99), "25_29" = c(25, 29), "30_34" = c(30, 34), "35_45" = c(35, 45))
stopifnot(!is.null(lo_hi))

states <- sub("statefip_", "", basename(Sys.glob(file.path(base, "states", "statefip_*"))))
z <- rbindlist(lapply(states, function(s) {
  sd <- file.path(base, "states", paste0("statefip_", s))
  x <- rbind(as.data.table(readRDS(file.path(sd, sprintf("design_%s_twin.rds", d))))[, twin := 1],
             as.data.table(readRDS(file.path(sd, sprintf("design_%s_single.rds", d))))[, twin := 0])
  x <- x[as.character(source_origin) == "ACS" & num(from_cps) == 0 & as.character(gender) == "Women" &
         num(wgt) > 0 & num(event_time) %in% -5:10]
  h <- as.data.table(readRDS(file.path(part, paste0("statefip_", s), "housing_narrow.rds")))
  h <- h[num(MOMLOC) > 0 & num(AGE) < 999 & num(MOMLOC) != num(PERNUM),
         .(n = .N), by = .(key = paste(num(SAMPLE), num(YEAR), num(SERIAL), num(MOMLOC), sep = ":"))]
  x[, key := paste(num(source_sample), num(source_year), num(source_serial), num(source_pernum), sep = ":")]
  x[, n_kids := fifelse(hs_role == "mother", h$n[match(key, h$key)], 0)]
  x[, key := NULL]
  rm(h); invisible(gc()); x
}))
z[, ev := num(event_time)]
z[, age1b := num(age_factor) - ev]
z <- z[age1b >= lo_hi[1] & age1b <= lo_hi[2]]
r <- num(z$rooms_raw); z[, rooms9 := fifelse(r %in% c(1:27, 30), pmin(r, 9), NA_real_)]
b <- num(z$bedrooms_raw); z[, bedrooms5 := fifelse(b %in% 1:22, pmin(pmax(b - 1, 0), 5), NA_real_)]
o <- num(z$ownershp_raw); z[, ownership_lw := fifelse(o %in% c(1, 2), as.numeric(o == 1), NA_real_)]
z[, kids2 := as.numeric(n_kids >= 2)]; z[, kids3 := as.numeric(n_kids >= 3)]
z[, w := num(wgt)]
# keep rows with housing observed so first stage and reduced form share one sample
z <- z[!is.na(rooms9) & !is.na(n_kids)]
fe <- "statefip + age_factor + doiy_factor"
nm <- function(e) paste0("ev::", e, ":twin")

curves <- list(); contr <- list()
for (y in c("rooms9", "bedrooms5", "ownership_lw", "n_kids", "kids2", "kids3")) {
  f <- feols(as.formula(paste0(y, " ~ i(ev, ref = -2) + twin + i(ev, twin, ref = -2) | ", fe)),
             data = z, weights = ~w, cluster = ~source_hh_cluster, notes = FALSE)
  bb <- coef(f); V <- vcov(f); has <- function(e) nm(e) %in% names(bb)
  for (e in -5:10) curves[[length(curves) + 1]] <- data.table(outcome = y, event_time = e,
    gap = if (e == -2) 0 else if (has(e)) bb[[nm(e)]] else NA_real_,
    se = if (e == -2) 0 else if (has(e)) sqrt(V[nm(e), nm(e)]) else NA_real_)
  ok <- has(3) && has(-1)
  contr[[y]] <- data.table(outcome = y, gap_p3_m1 = if (ok) bb[[nm(3)]] - bb[[nm(-1)]] else NA_real_,
    se = if (ok) sqrt(V[nm(3), nm(3)] + V[nm(-1), nm(-1)] - 2 * V[nm(3), nm(-1)]) else NA_real_, nobs = nobs(f))
  message(y, " RF done ", Sys.time())
}

# dynamic per-event ratio: beta_e = RF_y(e) / RF_nkids(e). At e = 0 the
# children gap is mechanically about 1, so a per-event 2SLS with interacted
# endogenous regressors is not identified (exact collinearity); report the
# ratio with a delta-method SE that ignores the RF covariance (labelled).
cv <- rbindlist(curves)
k <- cv[outcome == "n_kids", .(event_time, pk = gap, spk = se)]
iv_rows <- cv[outcome %in% c("rooms9", "bedrooms5", "ownership_lw") & event_time >= 0][k, on = "event_time", nomatch = 0]
iv_rows[, beta_per_child := gap / pk]
iv_rows[, se_delta_nocov := sqrt((se / pk)^2 + (gap * spk / pk^2)^2)]
# pooled 2SLS over post-birth events: endogenous n_kids x post, instrument twin x post
pre_e <- c(-5, -4, -3, -1)
for (e in pre_e) z[, (paste0("P", abs(e))) := twin * (ev == e)]
exo <- paste(c("i(ev, ref = -2)", "twin", paste0("P", abs(pre_e))), collapse = " + ")
z[, Kp := n_kids * (ev >= 0)]; z[, Zp := twin * (ev >= 0)]
for (y in c("rooms9", "bedrooms5", "ownership_lw")) {
  g <- feols(as.formula(paste0(y, " ~ ", exo, " | ", fe, " | Kp ~ Zp")), data = z, weights = ~w,
             cluster = ~source_hh_cluster, notes = FALSE)
  contr[[paste0(y, "_iv_pooled")]] <- data.table(outcome = paste0(y, "_2SLS_per_child_pooled_post"),
    gap_p3_m1 = coef(g)[["fit_Kp"]], se = sqrt(vcov(g)["fit_Kp", "fit_Kp"]), nobs = nobs(g),
    first_stage_F = tryCatch(fitstat(g, "ivf")[[1]]$stat, error = function(e) NA_real_))
  message(y, " IV done ", Sys.time())
}
fwrite(rbindlist(curves), file.path(out, "rf_curves.csv"))
fwrite(iv_rows, file.path(out, "iv_by_event.csv"))
fwrite(rbindlist(contr, fill = TRUE), file.path(out, "contrasts.csv"))
fwrite(z[ev == 0 & hs_role == "mother", .(anchors = .N, mean_kids = weighted.mean(n_kids, w)), by = twin],
       file.path(out, "anchor_counts.csv"))
message("TWINS_FS_COMPLETE ", d, " ", band)
