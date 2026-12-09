
root <- if (file.exists("R/experiment_bh.R")) "." else ".."
files <- list.files(file.path(root, c("Main_Figures", "Extended_Figures")), pattern = "_stats_nested\\.csv$",
                    recursive = TRUE, full.names = TRUE)
files <- files[grepl("processed_data/results", files) & !grepl("Figure_5", files)]

cell_type <- function(f) {
  if (grepl("Figure_1/|ExtendedFigure_S1/", f)) "NESC" else
  if (grepl("Figure_2/|ExtendedFigure_S2/", f)) "ASC" else
  if (grepl("Figure_3/|ExtendedFigure_S3/", f)) "hMO" else NA_character_
}

tabs <- lapply(files, function(f) {
  x <- utils::read.csv(f, stringsAsFactors = FALSE)
  if (!"experiment" %in% names(x)) {
    warning("No experiment column (knit the script again): ", f); return(NULL)
  }
  x$.file <- f; x$.cell <- cell_type(f)
  x
})
tabs <- Filter(Negate(is.null), tabs)
all <- do.call(rbind, lapply(tabs, function(x) {
  x[, c(".file", ".cell", "figure", "panel", "parameter", "comparison", "experiment", "p_raw")]
}))

g <- grepl("GLOBAL aging effect$", all$comparison)
all$p_BH_experiment <- NA_real_; all$experiment_n_readouts <- NA_integer_
key <- paste(all$.cell, all$experiment, all$comparison, sep = " | ")
for (k in unique(key[g])) {
  i <- which(key == k & g)
  all$p_BH_experiment[i] <- stats::p.adjust(all$p_raw[i], "BH")
  all$experiment_n_readouts[i] <- length(i)
}

for (j in seq_along(tabs)) {
  x <- tabs[[j]]; f <- x$.file[1]
  a <- all[all$.file == f, ]
  x$p_BH_experiment       <- a$p_BH_experiment[match(x$comparison, a$comparison)]
  x$experiment_n_readouts <- a$experiment_n_readouts[match(x$comparison, a$comparison)]
  x$.file <- NULL; x$.cell <- NULL
  utils::write.csv(x, f, row.names = FALSE)
}

out <- all[g, c(".cell", "experiment", "figure", "panel", "parameter", "comparison",
                "experiment_n_readouts", "p_raw", "p_BH_experiment")]
names(out)[1] <- "cell_type"
out <- out[order(out$cell_type, out$experiment, out$comparison, out$figure, out$panel), ]
dir.create(file.path(root, "Supplementary_Tables"), recursive = TRUE, showWarnings = FALSE)
utils::write.csv(out, file.path(root, "Supplementary_Tables", "BH_by_experiment.csv"), row.names = FALSE)
print(out[!grepl("SENSITIVITY", out$comparison), ], row.names = FALSE)
