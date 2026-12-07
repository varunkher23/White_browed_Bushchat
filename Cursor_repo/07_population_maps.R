# =============================================================================
# 07_population_maps.R — thin wrapper; maps are produced in Python
# =============================================================================
# Prefer:  python Cursor_repo/07_population_maps.py
# This R stub shells out so the numbered pipeline still works via source().
# Maps use 08 landcover3 projection outputs (not 06).
# =============================================================================

message("07: launching Python maps (08 landcover3 outputs) ...")
status <- system2("python", c("Cursor_repo/07_population_maps.py"), stdout = TRUE, stderr = TRUE)
writeLines(status)
if (!is.null(attr(status, "status")) && attr(status, "status") != 0) {
  stop("07_population_maps.py failed")
}
message("07_population_maps done.")
