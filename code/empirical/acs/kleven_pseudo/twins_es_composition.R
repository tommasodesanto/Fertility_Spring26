#!/usr/bin/env Rscript
# Composition of twin vs one-baby post-birth mothers by event time (2026-12-13),
# to check whether the twin sample alternates across child ages. Read-only on
# inputs; writes OUT/gap_check/composition_<DESIGN>.csv.
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages(library(data.table))
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
d <- Sys.getenv("DESIGN"); base <- Sys.getenv("TWINS_OUT"); part <- Sys.getenv("PARTITION_DIR")
outf <- file.path(base, "gap_check", paste0("composition_", d, ".csv"))
stopifnot(!file.exists(outf)); dir.create(dirname(outf), recursive = TRUE, showWarnings = FALSE)
states <- sub("statefip_", "", basename(Sys.glob(file.path(base, "states", "statefip_*"))))
res <- rbindlist(lapply(states, function(s) {
  sd <- file.path(base, "states", paste0("statefip_", s))
  x <- rbind(as.data.table(readRDS(file.path(sd, sprintf("design_%s_twin.rds", d))))[, twin := 1],
             as.data.table(readRDS(file.path(sd, sprintf("design_%s_single.rds", d))))[, twin := 0])
  x <- x[hs_role == "mother" & as.character(source_origin) == "ACS" & num(from_cps) == 0 &
         as.character(gender) == "Women" & num(event_time) %in% 0:10]
  x[, key := paste(num(source_sample), num(source_year), num(source_serial), num(source_pernum), sep = ":")]
  h <- as.data.table(readRDS(file.path(part, paste0("statefip_", s), "housing_narrow.rds")))
  h[, key := paste(num(SAMPLE), num(YEAR), num(SERIAL), num(PERNUM), sep = ":")]
  kids <- h[num(MOMLOC) > 0 & num(AGE) < 999 & num(MOMLOC) != num(PERNUM),
            .(AGE = num(AGE), mk = paste(num(SAMPLE), num(YEAR), num(SERIAL), num(MOMLOC), sep = ":"))]
  setorder(kids, mk, -AGE)
  fam <- kids[, .(n_kids = .N, a1 = AGE[1], a3 = if (.N >= 3) AGE[3] else NA_real_), by = mk]
  m <- match(x$key, h$key); f <- match(x$key, fam$mk)
  x[, `:=`(age = num(h$AGE[m]), married = num(h$MARST[m]) %in% c(1, 2), educ = num(h$EDUC[m]),
           college = num(h$EDUC[m]) >= 10, owner = num(h$OWNERSHP[m]) == 1,
           kids3 = fam$n_kids[f] >= 3, triple = !is.na(fam$a3[f]) & fam$a3[f] == fam$a1[f],
           rooms = num(rooms_raw), w = num(wgt), yr = num(source_year))]
  rm(h, kids, fam); invisible(gc())
  x[, .(twin, ev = num(event_time), age, married, college, owner, kids3, triple, rooms, w, yr)]
}))
out <- res[, .(n = .N, mean_age = weighted.mean(age, w, na.rm = TRUE), married = weighted.mean(married, w),
               college = weighted.mean(college, w, na.rm = TRUE), owner = weighted.mean(owner, w, na.rm = TRUE),
               kids3 = weighted.mean(kids3, w, na.rm = TRUE), same_age_third = weighted.mean(triple, w, na.rm = TRUE),
               rooms = weighted.mean(rooms, w, na.rm = TRUE), mean_survey_year = weighted.mean(yr, w)),
           by = .(twin, ev)][order(twin, ev)]
fwrite(out, outf)
message("COMPOSITION_COMPLETE ", d)
