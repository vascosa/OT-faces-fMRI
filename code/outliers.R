# Remove outliers before the association tests.
# Rule: |z| >= 2.5 within the group, on the sample SD, applied to the measures
# and the clusters.

library(readr)

vars <- c(
  # clusters, the same list as in associations.R
  "Happy_CMAL", "Happy_SFAL", "Happy_AmygdalaL", "Fearful_LBAL_574239",
  "Fearful_SFAL_542139", "Fearful_SFAL_397509", "FearfulNeutral_LBAR_Fearful",
  "Happy_LBAR", "Fearful_AmygdalaL", "Fearful_SFAL_241260", "Fearful_SFAL_336018",
  "Fearful_SFAL_483627", "Happy_CMAR",
  # measures
  "EQemotionalreact", "OT_PK0", "EQcognitiveemp", "testosterona", "cortisol",
  "CPZequivdayTOTAL", "Disease_duration", "PANSSpositive", "PANSSnegative",
  "PANSSgeneral", "BNSSmotivational", "BNSSexpressive"
)

dat <- read_csv("../participant_data.csv", show_col_types = FALSE)
removed <- NULL
for (k in 1:3) {
  rows <- which(dat$Group == k)
  for (v in intersect(vars, names(dat))) {
    x <- suppressWarnings(as.numeric(dat[[v]][rows]))
    z <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)
    hit <- which(!is.na(z) & abs(z) >= 2.5)
    if (length(hit)) {
      removed <- rbind(removed, data.frame(
        group = k, row = rows[hit], variable = v,
        value = x[hit], z = round(z[hit], 2)))
      x[hit] <- NA
    }
    dat[[v]][rows] <- x
  }
}
write_csv(dat, "participant_data_no_outliers.csv", na = "")
dir.create("../associations/no_outliers", showWarnings = FALSE, recursive = TRUE)
write_csv(removed, "../associations/no_outliers/cells_removed.csv")
cat(nrow(removed), "cells removed\n")
