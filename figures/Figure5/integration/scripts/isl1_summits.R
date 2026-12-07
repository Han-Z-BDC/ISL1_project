# Strongest MACS3 summit inside each ISL1 site (user, 2026-12-01: "centre on the strongest summit"), the rule of CUT&RUN
# steps 06 / 10: max -log10 p (narrowPeak column 8) among the step 04 summits (start + column 10) of the libraries of
# the days the site was called on; ties go to the leftmost position. Sourced by 12_trajectory_binding.R and
# 12_element_signal.R.
# sites: data.table with chr, start (0-based), end, days ("D15,D18"); macs_dir: CUT&RUN results/macs3
# returns sites with summit (0-based position) and summit_score (NA and the region midpoint when no summit is inside)
strongest_summit <- function(sites, macs_dir) {
  f <- list.files(macs_dir, pattern = "^D[0-9]+_Ctr_rep[0-9]+_ISL1_peaks\\.filtered\\.narrowPeak$", full.names = TRUE)
  stopifnot(length(f) == 9)
  sm <- rbindlist(lapply(f, function(x) fread(x, header = FALSE, select = c(1, 2, 8, 10))[
    , .(chr = V1, pos = V2 + V10, score = V8, day = sub("_.*", "", basename(x)))]))
  s <- copy(sites)[, k := .I]
  h <- sm[s, on = .(chr, pos >= start, pos < end), nomatch = NULL,
          .(k = i.k, pos = x.pos, score = x.score, day = x.day, days = i.days)]
  h <- h[mapply(grepl, day, days)]
  setorderv(h, c("k", "score", "pos"), c(1, -1, 1)); h <- h[!duplicated(k)]
  s[h, `:=`(summit = i.pos, summit_score = i.score), on = "k"]
  cat("strongest summit:", sum(!is.na(s$summit)), "of", nrow(s), "sites; midpoint for the rest\n")
  s[is.na(summit), summit := as.integer((start + end) %/% 2L)]
  s[, k := NULL][]
}
