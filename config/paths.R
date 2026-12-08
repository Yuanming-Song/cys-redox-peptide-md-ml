# Source at the top of every R script:  source(file.path(Sys.getenv("CYS_REPO", "."), "config/paths.R"))
# Defines REPO (repository root) and CYS_CONFIG (settings from config/paths.yml and config/paths.local.yml),
# and prepends the configured R library directory to .libPaths().
local({
  root <- normalizePath(Sys.getenv("CYS_REPO", "."), mustWork = TRUE)
  if (!file.exists(file.path(root, "config", "paths.yml"))) stop("Run from the repository root or set CYS_REPO.")
  rd <- function(f) {
    if (!file.exists(f)) return(list())
    l <- grep("^[a-z_]+:", readLines(f, warn = FALSE), value = TRUE)
    v <- trimws(sub('^[a-z_]+:[[:space:]]*"?([^"#]*)"?.*$', "\\1", l))
    setNames(as.list(v), sub(":.*$", "", l))
  }
  cfg <- utils::modifyList(rd(file.path(root, "config", "paths.yml")), rd(file.path(root, "config", "paths.local.yml")))
  for (k in names(cfg)) { e <- Sys.getenv(paste0("CYS_", toupper(k))); if (nzchar(e)) cfg[[k]] <- e }
  # CYS_SKIP_R_LIBS=1 keeps the default library (figures/run_figures.sh sets it for the plotting scripts)
  if (!is.null(cfg$r_libs) && nzchar(cfg$r_libs) && Sys.getenv("CYS_SKIP_R_LIBS") != "1") .libPaths(c(cfg$r_libs, .libPaths()))
  assign("REPO", root, envir = globalenv())
  assign("CYS_CONFIG", cfg, envir = globalenv())
})
