#!/usr/bin/env Rscript

# Re-knit every analysis script of the repository, in the order the pipeline
# requires, each one in a fresh R session with its own folder as the working
# directory (the scripts use paths relative to their own location).
#
# Usage, from anywhere inside the repository:
#
#   Rscript R/knit_all.R                 everything
#   Rscript R/knit_all.R panels          Figures 1-4 and Supplementary 1-4 only
#   Rscript R/knit_all.R fig5            the Figure 5 chain only (stages 01-04)
#   Rscript R/knit_all.R stats           experiment_bh + make_supplementary_statistics
#   Rscript R/knit_all.R --list          print the run order and exit
#   Rscript R/knit_all.R --continue      do not stop at the first failure
#   Rscript R/knit_all.R --only=icc_asc  only scripts whose path matches
#
# From the RStudio console:
#
#   source("R/knit_all.R")                            everything
#   KNIT_GROUPS <- "panels"; source("R/knit_all.R")   one group
#   KNIT_LIST <- TRUE;       source("R/knit_all.R")   print the order only
#
# Dependencies between the groups, which is why the order is fixed:
#   panels  write <prefix>_<panel>_fields.csv into their own processed_data
#   01      recomputes each Figure 5 readout, reading the panel folders
#   02      aggregates and z-scores; 02/asc reads the Figure 2 panel tables
#   03, 04  read only 02; within each group the order does not matter

# Arguments come from the command line with Rscript. When the file is sourced
# from the RStudio console there is no command line, so set KNIT_GROUPS /
# KNIT_ONLY / KNIT_CONTINUE / KNIT_LIST first, e.g.
#
#   KNIT_GROUPS <- "panels"; source("R/knit_all.R")
#
args <- commandArgs(trailingOnly = TRUE)
if (exists("KNIT_GROUPS",   inherits = TRUE)) args <- c(args, get("KNIT_GROUPS"))
if (exists("KNIT_ONLY",     inherits = TRUE)) args <- c(args, paste0("--only=", get("KNIT_ONLY")))
if (isTRUE(mget("KNIT_CONTINUE", ifnotfound = list(FALSE), inherits = TRUE)[[1]])) args <- c(args, "--continue")
if (isTRUE(mget("KNIT_LIST",     ifnotfound = list(FALSE), inherits = TRUE)[[1]])) args <- c(args, "--list")

flag <- function(x) any(args == x)
opt  <- function(p) { a <- args[startsWith(args, p)]; if (length(a)) sub(p, "", a[1]) else NA_character_ }

# quit() would kill an interactive RStudio session, so only exit the process
# when run non-interactively (Rscript); interactively, abort back to the console.
finish <- function(status = 0L) {
  if (interactive()) invokeRestart("abort") else quit(save = "no", status = status)
}

DO_LIST     <- flag("--list")
GO_ON       <- flag("--continue")
ONLY        <- opt("--only=")
GROUPS      <- setdiff(args, grep("^--", args, value = TRUE))
if (!length(GROUPS)) GROUPS <- c("panels", "stats-mid", "fig5", "stats")

# ---- locate the repository root -------------------------------------------
find_root <- function() {
  d <- tryCatch(normalizePath(getwd()), error = function(e) getwd())
  a <- commandArgs(trailingOnly = FALSE)
  p <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(p)) d <- dirname(dirname(normalizePath(p[1])))
  while (!file.exists(file.path(d, "R", "nested_stats.R"))) {
    up <- dirname(d)
    if (identical(up, d)) stop("Repository root not found above ", getwd())
    d <- up
  }
  gsub("\\\\", "/", d)   # forward slashes everywhere, valid on Windows too
}
ROOT <- find_root()

MAIN <- file.path(ROOT, "Main_Figures")
EXT  <- file.path(ROOT, "Extended_Figures")
FIG5 <- file.path(MAIN, "Figure_5_ExtendedFigure_S5_S6")

panels <- c(
  file.path(MAIN, "Figure_1/Panel_C_F_G_K_L/RNASeq_NESC.Rmd"),
  file.path(MAIN, "Figure_1/Panel_D_E_I_J_N_P/icc_nesc_main.Rmd"),
  file.path(MAIN, "Figure_2/Panel_C_G_I_K/icc_asc_main.Rmd"),
  file.path(MAIN, "Figure_2/Panel_E/betagal_asc_main.Rmd"),
  file.path(MAIN, "Figure_2/Panel_M_N_O/mitochondria_asc_main.Rmd"),
  file.path(MAIN, "Figure_2/Panel_Q/mitophagy_sensor_asc_main.Rmd"),
  file.path(MAIN, "Figure_3/Panel_C_D_E_F_I_K/icc_hmo_main.Rmd"),
  file.path(MAIN, "Figure_3/Panel_G/qpcr_mo_main_01.Rmd"),
  file.path(MAIN, "Figure_4/Panel_A_B_C_D/lipidomics_mo_main.Rmd"),
  file.path(EXT,  "ExtendedFigure_S1/Panel_B/rnaseq_nesc_extended.Rmd"),
  file.path(EXT,  "ExtendedFigure_S1/Panel_D_F_G/icc_nesc_extended.Rmd"),
  file.path(EXT,  "ExtendedFigure_S2/Panel_A/betagal_asc_extended.Rmd"),
  file.path(EXT,  "ExtendedFigure_S2/Panel_B/icc_asc_extended.Rmd"),
  file.path(EXT,  "ExtendedFigure_S2/Panel_C/mitochondria_asc_extended.Rmd"),
  file.path(EXT,  "ExtendedFigure_S3/Panel_A_B_C_G_H/icc_mo_extended.Rmd"),
  file.path(EXT,  "ExtendedFigure_S3/Panel_D_E/qpcr_mo_extended_01.Rmd"),
  file.path(EXT,  "ExtendedFigure_S3/Panel_F/qpcr_mo_02_extended.Rmd"),
  file.path(EXT,  "ExtendedFigure_S4/lipidomics_mo_extended.Rmd")
)

stats_mid <- file.path(ROOT, "R/experiment_bh.R")

fig5 <- c(
  file.path(FIG5, "01_assay_datasets/nesc_icc/icc_nesc_fig5.Rmd"),
  file.path(FIG5, "01_assay_datasets/nesc_rnaseq/rnaseq_nesc_fig5.Rmd"),
  file.path(FIG5, "01_assay_datasets/asc_icc/icc_asc_fig5.Rmd"),
  file.path(FIG5, "01_assay_datasets/asc_betagal/betagal_asc_fig5.Rmd"),
  file.path(FIG5, "01_assay_datasets/asc_mito/mitochondria_asc_fig5.Rmd"),
  file.path(FIG5, "01_assay_datasets/asc_sensors/mitophagy_sensor_asc_fig5.Rmd"),
  file.path(FIG5, "01_assay_datasets/mo_icc/icc_mo_fig5.Rmd"),
  file.path(FIG5, "01_assay_datasets/mo_qpcr/qpcr_mo_fig5_02.Rmd"),
  file.path(FIG5, "01_assay_datasets/mo_qpcr/qpcr_mo_fig5_03.Rmd"),
  file.path(FIG5, "01_assay_datasets/mo_lipidomics/lipidomics_mo_fig5.Rmd"),
  file.path(FIG5, "02_integration/nesc/nesc_merge_fig5.R"),
  file.path(FIG5, "02_integration/asc/asc_merge_fig5.R"),
  file.path(FIG5, "02_integration/mo/mo_merge_fig5.R"),
  file.path(FIG5, "03_panels/nesc/nesc_panels_fig5.Rmd"),
  file.path(FIG5, "03_panels/asc/asc_panels_fig5.Rmd"),
  file.path(FIG5, "03_panels/mo/mo_panels_fig5.Rmd"),
  file.path(FIG5, "03_panels/combined/combined_heatmap_fig5.Rmd"),
  file.path(FIG5, "04_scores/PES_all_celltypes.Rmd")
)

stats_end <- file.path(ROOT, "R/make_supplementary_statistics.R")

queue <- unlist(list(
  panels    = if ("panels"    %in% GROUPS) panels,
  `stats-mid` = if (any(c("stats-mid", "stats") %in% GROUPS)) stats_mid,
  fig5      = if ("fig5"      %in% GROUPS) fig5,
  stats     = if ("stats"     %in% GROUPS) stats_end
), use.names = FALSE)

if (!is.na(ONLY)) queue <- queue[grepl(ONLY, queue, fixed = TRUE)]

missing <- queue[!file.exists(queue)]
if (length(missing)) {
  cat("These scripts are missing:\n"); cat(paste0("  ", missing, collapse = "\n"), "\n")
  stop("Nothing was run.")
}

rel <- function(p) {
  n <- nchar(ROOT)
  ifelse(substr(p, 1, n) == ROOT, substring(p, n + 2L), p)
}

if (DO_LIST || !length(queue)) {
  cat(sprintf("Repository root: %s\n%d script(s) in run order:\n", ROOT, length(queue)))
  for (i in seq_along(queue)) cat(sprintf("  %2d. %s\n", i, rel(queue[i])))
  finish()
}

# ---- run each script in its own R session --------------------------------
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
LOGDIR  <- file.path(ROOT, "knit_logs")
dir.create(LOGDIR, showWarnings = FALSE)

run_one <- function(path) {
  dir  <- dirname(path)
  tmp  <- tempfile(fileext = ".R")
  code <- if (grepl("\\.Rmd$", path, ignore.case = TRUE)) {
    sprintf("rmarkdown::render(%s, knit_root_dir = %s, envir = new.env(), quiet = FALSE)",
            deparse(path), deparse(dir))
  } else {
    sprintf("setwd(%s); source(%s, echo = FALSE)", deparse(dir), deparse(path))
  }
  si  <- file.path(LOGDIR, paste0(tools::file_path_sans_ext(basename(path)), ".sessioninfo.rds"))
  code <- c(code, sprintf("saveRDS(utils::sessionInfo(), %s)", deparse(si)))
  writeLines(code, tmp)
  log <- file.path(LOGDIR, paste0(tools::file_path_sans_ext(basename(path)), ".log"))
  t0  <- Sys.time()
  st  <- system2(RSCRIPT, shQuote(tmp), stdout = log, stderr = log)
  unlink(tmp)
  list(ok = identical(as.integer(st), 0L),
       secs = as.numeric(difftime(Sys.time(), t0, units = "secs")), log = log)
}

cat(sprintf("Repository root : %s\nScripts to run  : %d\nLogs            : %s\n\n",
            ROOT, length(queue), LOGDIR))

res <- data.frame(script = rel(queue), status = NA_character_, minutes = NA_real_,
                  stringsAsFactors = FALSE)

for (i in seq_along(queue)) {
  cat(sprintf("[%2d/%2d] %-70s ", i, length(queue), rel(queue[i]))); flush.console()
  r <- run_one(queue[i])
  res$status[i]  <- if (r$ok) "ok" else "FAILED"
  res$minutes[i] <- round(r$secs / 60, 2)
  cat(sprintf("%s  %5.1f min\n", if (r$ok) "ok    " else "FAILED", r$secs / 60))
  if (!r$ok) {
    cat("\n--- last 25 lines of ", r$log, " ---\n", sep = "")
    writeLines(tail(readLines(r$log, warn = FALSE), 25))
    cat("--- end ---\n\n")
    if (!GO_ON) {
      cat("Stopped at the first failure. Later stages depend on this one.\n",
          "Fix it and re-run, or use --continue to push through.\n", sep = "")
      break
    }
  }
}

done  <- res[!is.na(res$status), , drop = FALSE]
nfail <- sum(done$status == "FAILED")

cat("\n================================ summary ================================\n")
short <- function(p) { n <- nchar(p); ifelse(n > 58, paste0("...", substring(p, n - 54)), p) }
for (i in seq_len(nrow(done)))
  cat(sprintf("  %-58s %-6s %6.1f min\n", short(done$script[i]), done$status[i], done$minutes[i]))
cat(sprintf("\n  %d ok, %d failed, %.1f min total\n",
            sum(done$status == "ok"), nfail, sum(done$minutes, na.rm = TRUE)))
if (nfail) {
  cat("\n  Failed:\n")
  for (s in done$script[done$status == "FAILED"]) cat("   -", s, "\n")
  cat("  Full output per script is in", LOGDIR, "\n")
  finish(1L)
}
cat("  All scripts completed. Logs in", LOGDIR, "\n")

# ---- record the package versions that actually ran ---------------------------
write_session_info <- function() {
  f <- list.files(LOGDIR, pattern = "\\.sessioninfo\\.rds$", full.names = TRUE)
  if (!length(f)) return(invisible(NULL))
  tab <- list(); rv <- NULL; plat <- NULL
  for (p in f) {
    si <- tryCatch(readRDS(p), error = function(e) NULL)
    if (is.null(si)) next
    if (is.null(rv))   rv   <- si$R.version$version.string
    if (is.null(plat)) plat <- si$platform
    who <- sub("\\.sessioninfo\\.rds$", "", basename(p))
    for (pk in c(si$otherPkgs, si$loadedOnly)) {
      v <- pk$Version; nm <- pk$Package
      tab[[nm]] <- unique(c(tab[[nm]], paste0(v, "\u0001", who)))
    }
  }
  if (!length(tab)) return(invisible(NULL))
  rows <- do.call(rbind, lapply(sort(names(tab)), function(nm) {
    parts <- do.call(rbind, strsplit(tab[[nm]], "\u0001", fixed = TRUE))
    vers  <- sort(unique(parts[, 1]))
    data.frame(package = nm, version = paste(vers, collapse = " / "),
               n_scripts = length(unique(parts[, 2])), stringsAsFactors = FALSE)
  }))
  out <- file.path(ROOT, "R", "session_info.txt")
  con <- file(out, "wt"); on.exit(close(con))
  writeLines(c(
    "Package versions recorded during a full run of R/knit_all.R.",
    "Each script is knitted in its own R session; this is the union of the",
    "packages those sessions had loaded, with the version seen in each.",
    "A package showing two versions separated by / was loaded at different",
    "versions by different scripts, which should not happen in a clean run.",
    "",
    paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste("R:        ", rv),
    paste("Platform: ", plat),
    paste("Scripts:  ", length(f)),
    "",
    sprintf("%-28s %-22s %s", "package", "version", "scripts"),
    sprintf("%-28s %-22s %s", strrep("-", 28), strrep("-", 22), strrep("-", 7))), con)
  writeLines(sprintf("%-28s %-22s %d", rows$package, rows$version, rows$n_scripts), con)
  cat("  Package versions written to", out, "\n")
}
write_session_info()
