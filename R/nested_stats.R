# =============================================================================
# nested_stats.R — shared statistics for the imaging and qPCR panels
# (AD-2026-0876)
#
# DESIGN (identical in NESCs, astrocytes and midbrain organoids)
#   Line (cell line)  x  Age (YOUNG / AGED)
#     -> batch B1-B3 / derivation D1-D3 / passage B1-B3
#        * generated at the same time for ALL lines within one age
#          (B1 young of every line together; B1 aged of every line together,
#          at another time), so B1 young is NOT the same culture as B1 aged
#     -> well / slide (optional)
#     -> field / section / RNA sample (the rows of `df`)
#
# MODEL (log scale, so every effect is a ratio AGED / YOUNG)
#   lmer(log(y) ~ Line * Age
#          + (1 | Age:Batch)          # generation round, shared by all lines
#          + (1 | Line:Age:Batch)     # one culture = one line in one round
#          + (1 | Line:Age:Batch:Well)) # only when a well column is given
#   Random terms that cannot be estimated are dropped automatically (e.g. the
#   culture term when there is one value per culture, as in qPCR).
#   Degrees of freedom: Satterthwaite (lmerTest), so the aging contrast is tested
#   against round-to-round and culture-to-culture variation, not field scatter.
#
# OUTPUT per panel, one CSV `<prefix>_<panel>_stats_nested.csv`
#   * GLOBAL aging effect (emmeans ~ Age, averaged over the lines)
#   * per-line aged vs young (emmeans ~ Age | Line), BH across the lines
#   * GLOBAL presence test (zeros), when >= 10 % of the values are exactly 0
#   PRIMARY for imaging: unit areas (NESC) = batch-nested model with a well term
#   (.batch_rows); unit fields (astrocytes) = well values, derivation as random
#   effect (.well_rows); unit sections (hMO) = batch-nested model (.batch_rows);
#   the round-shared nested model is written as SENSITIVITY rows.
#   The BH adjustment of the GLOBAL rows across all readouts of one experiment
#   (one staining or qPCR run, which may span several scripts) is applied
#   afterwards by R/experiment_bh.R.
#
# Zeros cannot be logged: they are excluded from the log model and counted
# (`n_zero_excluded`); where they are frequent a presence/absence model with the
# same random structure is added. Negative values switch the panel to the
# untransformed scale (estimate = difference AGED - YOUNG).
# =============================================================================
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(emmeans)
})
emmeans::emm_options(lmer.df = "satterthwaite", lmerTest.limit = 1e5, pbkrtest.limit = 1e4)

.nested_split_cond <- function(x) {
  x   <- as.character(x)
  age <- sub("^.* (YOUNG|AGED)$", "\\1", x)
  lin <- sub(" (YOUNG|AGED)$", "", x)
  list(line = lin, age = age)
}

.nested_tidy <- function(fit, by_line) {
  e <- suppressMessages(if (by_line) emmeans::emmeans(fit, ~ Age | Line) else emmeans::emmeans(fit, ~ Age))
  x <- as.data.frame(summary(emmeans::contrast(e, "revpairwise"), infer = c(TRUE, TRUE)))
  nm <- names(x)
  nm[nm == "asymp.LCL"] <- "lower.CL"; nm[nm == "asymp.UCL"] <- "upper.CL"
  nm[nm == "z.ratio"]   <- "t.ratio";  names(x) <- nm
  if (!"df" %in% nm) x$df <- Inf
  if (!by_line) x$Line <- "ALL"
  data.frame(Line = as.character(x$Line), est = x$estimate, lo = x$lower.CL,
             hi = x$upper.CL, df = x$df, stat = x$t.ratio, p = x$p.value,
             stringsAsFactors = FALSE)
}

.nested_fit <- function(d, has_well) {
  per_culture <- max(table(d$Culture))
  re <- c("(1 | Round)",
          if (per_culture > 1) "(1 | Culture)",
          if (has_well && max(table(d$WellU)) > 1 && dplyr::n_distinct(d$WellU) > dplyr::n_distinct(d$Culture))
            "(1 | WellU)")
  ctl <- lme4::lmerControl(check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore")
  f <- stats::as.formula(paste("t ~ Line * Age +", paste(re, collapse = " + ")))
  fit <- tryCatch(lmerTest::lmer(f, data = d, control = ctl), error = function(e) NULL)
  if (is.null(fit)) {
    fit <- lmerTest::lmer(t ~ Line * Age + (1 | Round), data = d, control = ctl)
    re  <- "(1 | Round)"
  }
  list(fit = fit, random = paste(re, collapse = " + "))
}

.workbook_units <- c("areas", "fields", "sections")

.workbook_rows <- function(d0, unit, fig_prefix, panel_id, value_col) {
  d <- d0
  d$WellU <- as.character(d$WellU); d$WellU[is.na(d$WellU)] <- "w"
  if (unit == "areas") {
    d <- stats::aggregate(y ~ Line + Age + Batch + WellU, d, mean)
    d <- stats::aggregate(y ~ Line + Age + Batch, d, mean); u <- "passages"
    f_glob <- t ~ Line + Age; f_line <- t ~ Line * Age
    test <- "lm(log y ~ Line + Age) on passage values (global); lm(log y ~ Line * Age) (per line)"
  } else if (unit == "fields") {
    d <- stats::aggregate(y ~ Line + Age + Batch + WellU, d, mean); u <- "wells"
    f_glob <- f_line <- t ~ Line * Age
    test <- "lm(log well value ~ Line * Age) on well values"
  } else {
    u <- unit; f_glob <- f_line <- t ~ Line * Age
    test <- "lm(log section value ~ Line * Age) on section values"
  }
  n_zero <- sum(d$y <= 0)
  d <- droplevels(d[d$y > 0, ]); d$t <- log(d$y); d$Batch <- factor(d$Batch)
  m_line <- stats::lm(f_line, data = d); m_glob <- stats::lm(f_glob, data = d)
  r <- rbind(transform(.nested_tidy(m_glob, FALSE), Comparison = "GLOBAL aging effect"),
             transform(.nested_tidy(m_line, TRUE),  Comparison = "per line, aged vs young"))
  pl <- r$Comparison == "per line, aged vs young"
  r$p_BH <- NA_real_; r$p_BH[pl] <- stats::p.adjust(r$p[pl], "BH")
  if (nlevels(droplevels(factor(d$Line))) > 1) {
    a_int <- stats::anova(stats::lm(t ~ Line + Age, data = d), stats::lm(t ~ Line * Age, data = d))
    r <- rbind(r, data.frame(Line = "ALL", est = NA_real_, lo = NA_real_, hi = NA_real_,
                             df = a_int$Df[2], stat = a_int$F[2], p = a_int$`Pr(>F)`[2],
                             Comparison = "Line x Age interaction (size of the aging effect differs between lines)", p_BH = NA_real_))
  }
  cnt <- function(L, A) sum(d$Age == A & (L == "ALL" | d$Line == L))
  data.frame(
    figure = fig_prefix, panel = panel_id, parameter = value_col,
    comparison = r$Comparison, line = r$Line,
    n_young = sprintf("%d %s", mapply(cnt, r$Line, "YOUNG"), u),
    n_aged  = sprintf("%d %s", mapply(cnt, r$Line, "AGED"),  u),
    scale = "log (ratio AGED/YOUNG)",
    estimate = exp(r$est), conf.low = exp(r$lo), conf.high = exp(r$hi),
    df = r$df, t = r$stat, p_raw = r$p, p_BH_across_lines = r$p_BH,
    model = test, random_effects = "none",
    var_round = NA_real_, var_culture = NA_real_, var_well = NA_real_,
    var_residual = stats::sigma(m_line)^2, singular = NA,
    n_zero_excluded = n_zero, unit = u, stringsAsFactors = FALSE, row.names = NULL)
}

.batch_rows <- function(d0, fig_prefix, panel_id, value_col, unit = "sections", with_well = FALSE) {
  d <- droplevels(d0[d0$y > 0, ]); d$t <- log(d$y); d$WellU <- factor(d$WellU)
  ctl <- lme4::lmerControl(check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore")
  f <- if (with_well) t ~ Line * Age + (1 | Culture) + (1 | WellU) else t ~ Line * Age + (1 | Culture)
  fit <- lmerTest::lmer(f, data = d, control = ctl)
  r <- rbind(transform(.nested_tidy(fit, FALSE), Comparison = "GLOBAL aging effect"),
             transform(.nested_tidy(fit, TRUE),  Comparison = "per line, aged vs young"))
  pl <- r$Comparison == "per line, aged vs young"
  r$p_BH <- NA_real_; r$p_BH[pl] <- stats::p.adjust(r$p[pl], "BH")
  a <- tryCatch(as.data.frame(stats::anova(fit)), error = function(e) NULL)
  if (!is.null(a) && "Line:Age" %in% rownames(a))
    r <- rbind(r, data.frame(Line = "ALL", est = NA_real_, lo = NA_real_, hi = NA_real_,
                             df = a["Line:Age", "DenDF"], stat = a["Line:Age", "F value"],
                             p = a["Line:Age", "Pr(>F)"], p_BH = NA_real_,
                             Comparison = "Line x Age interaction (size of the aging effect differs between lines)"))
  cnt <- function(L, A) { s <- d[d$Age == A & (L == "ALL" | d$Line == L), ]
    if (with_well) sprintf("%d areas / %d wells / %d passages", nrow(s), dplyr::n_distinct(s$WellU), dplyr::n_distinct(s$Culture))
    else sprintf("%d sections / %d batches", nrow(s), dplyr::n_distinct(s$Culture)) }
  vc <- as.data.frame(lme4::VarCorr(fit))
  vw <- vc$vcov[vc$grp == "WellU"]
  data.frame(
    figure = fig_prefix, panel = panel_id, parameter = value_col,
    comparison = r$Comparison, line = r$Line,
    n_young = mapply(cnt, r$Line, "YOUNG"), n_aged = mapply(cnt, r$Line, "AGED"),
    scale = "log (ratio AGED/YOUNG)",
    estimate = exp(r$est), conf.low = exp(r$lo), conf.high = exp(r$hi),
    df = r$df, t = r$stat, p_raw = r$p, p_BH_across_lines = r$p_BH,
    model = if (with_well) "lmer(log area value ~ Line * Age + (1 | Line:Age:Passage) + (1 | Line:Age:Passage:Well))"
            else "lmer(log section value ~ Line * Age + (1 | Line:Age:Batch))",
    random_effects = if (with_well) "(1 | Line:Age:Passage) + (1 | Line:Age:Passage:Well)" else "(1 | Line:Age:Batch)",
    var_round = NA_real_, var_culture = vc$vcov[vc$grp == "Culture"], var_well = if (length(vw)) vw else NA_real_,
    var_residual = vc$vcov[vc$grp == "Residual"], singular = lme4::isSingular(fit),
    n_zero_excluded = sum(d0$y <= 0), unit = unit, stringsAsFactors = FALSE, row.names = NULL)
}

.well_rows <- function(d0, fig_prefix, panel_id, value_col) {
  d <- d0
  d$WellU <- as.character(d$WellU); d$WellU[is.na(d$WellU)] <- "w"
  # field -> well: arithmetic mean of the field ratios, as in .workbook_rows()
  # and as the well dots are drawn by sv_panel()
  w <- stats::aggregate(y ~ Line + Age + Batch + Culture + WellU, d, mean)
  n_zero <- sum(w$y <= 0)
  w <- droplevels(w[w$y > 0, ]); w$t <- log(w$y); w$WellU <- factor(w$WellU)
  ctl <- lme4::lmerControl(check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore")
  fit <- lmerTest::lmer(t ~ Line * Age + (1 | Culture), data = w, control = ctl)
  r <- rbind(transform(.nested_tidy(fit, FALSE), Comparison = "GLOBAL aging effect"),
             transform(.nested_tidy(fit, TRUE),  Comparison = "per line, aged vs young"))
  pl <- r$Comparison == "per line, aged vs young"
  r$p_BH <- NA_real_; r$p_BH[pl] <- stats::p.adjust(r$p[pl], "BH")
  a <- tryCatch(as.data.frame(stats::anova(fit)), error = function(e) NULL)
  if (!is.null(a) && "Line:Age" %in% rownames(a))
    r <- rbind(r, data.frame(Line = "ALL", est = NA_real_, lo = NA_real_, hi = NA_real_,
                             df = a["Line:Age", "DenDF"], stat = a["Line:Age", "F value"],
                             p = a["Line:Age", "Pr(>F)"], p_BH = NA_real_,
                             Comparison = "Line x Age interaction (size of the aging effect differs between lines)"))
  cnt <- function(L, A) { s <- w[w$Age == A & (L == "ALL" | w$Line == L), ]
    sprintf("%d wells / %d derivations", nrow(s), dplyr::n_distinct(s$Culture)) }
  vc <- as.data.frame(lme4::VarCorr(fit))
  data.frame(
    figure = fig_prefix, panel = panel_id, parameter = value_col,
    comparison = r$Comparison, line = r$Line,
    n_young = mapply(cnt, r$Line, "YOUNG"), n_aged = mapply(cnt, r$Line, "AGED"),
    scale = "log (ratio AGED/YOUNG)",
    estimate = exp(r$est), conf.low = exp(r$lo), conf.high = exp(r$hi),
    df = r$df, t = r$stat, p_raw = r$p, p_BH_across_lines = r$p_BH,
    model = "lmer(log well value ~ Line * Age + (1 | Line:Age:Derivation))",
    random_effects = "(1 | Line:Age:Derivation)",
    var_round = NA_real_, var_culture = vc$vcov[vc$grp == "Culture"], var_well = NA_real_,
    var_residual = vc$vcov[vc$grp == "Residual"], singular = lme4::isSingular(fit),
    n_zero_excluded = n_zero, unit = "wells", stringsAsFactors = FALSE, row.names = NULL)
}

.binom_rows <- function(d0, fig_prefix, panel_id, value_col) {
  d <- droplevels(d0[is.finite(d0$Pos) & is.finite(d0$N) & d0$N > 0, ])
  d$WellU <- factor(d$WellU); d$obs <- factor(seq_len(nrow(d)))
  ctl <- lme4::glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  fit <- lme4::glmer(cbind(Pos, N - Pos) ~ Line * Age + (1 | Culture) + (1 | WellU) + (1 | obs),
                     family = stats::binomial, data = d, control = ctl)
  r <- rbind(transform(.nested_tidy(fit, FALSE), Comparison = "GLOBAL aging effect"),
             transform(.nested_tidy(fit, TRUE),  Comparison = "per line, aged vs young"))
  pl <- r$Comparison == "per line, aged vs young"
  r$p_BH <- NA_real_; r$p_BH[pl] <- stats::p.adjust(r$p[pl], "BH")
  add <- lme4::glmer(cbind(Pos, N - Pos) ~ Line + Age + (1 | Culture) + (1 | WellU) + (1 | obs),
                     family = stats::binomial, data = d, control = ctl)
  lr <- stats::anova(add, fit)
  r <- rbind(r, data.frame(Line = "ALL", est = NA_real_, lo = NA_real_, hi = NA_real_,
                           df = lr$Df[2], stat = lr$Chisq[2], p = lr$`Pr(>Chisq)`[2], p_BH = NA_real_,
                           Comparison = "Line x Age interaction (size of the aging effect differs between lines)"))
  pr <- as.data.frame(emmeans::emmeans(fit, ~ Age | Line, type = "response"))
  pa <- as.data.frame(emmeans::emmeans(fit, ~ Age, type = "response"))
  pct <- function(L, A) { x <- if (L == "ALL") pa[pa$Age == A, ] else pr[pr$Line == L & pr$Age == A, ]
    if (nrow(x)) sprintf(", %.1f %% positive", 100 * x$prob[1]) else "" }
  cnt <- function(L, A) { s <- d[d$Age == A & (L == "ALL" | d$Line == L), ]
    sprintf("%d nuclei / %d areas / %d wells / %d passages%s", sum(s$N), nrow(s), dplyr::n_distinct(s$WellU),
            dplyr::n_distinct(s$Culture), pct(L, A)) }
  vc <- as.data.frame(lme4::VarCorr(fit))
  data.frame(
    figure = fig_prefix, panel = panel_id, parameter = value_col,
    comparison = r$Comparison, line = r$Line,
    n_young = mapply(cnt, r$Line, "YOUNG"), n_aged = mapply(cnt, r$Line, "AGED"),
    scale = "logit (odds ratio AGED/YOUNG of a nucleus being positive)",
    estimate = exp(r$est), conf.low = exp(r$lo), conf.high = exp(r$hi),
    df = r$df, t = r$stat, p_raw = r$p, p_BH_across_lines = r$p_BH,
    model = "glmer(cbind(positive, negative nuclei) ~ Line * Age + (1 | Line:Age:Passage) + (1 | Line:Age:Passage:Well) + (1 | area), binomial)",
    random_effects = "(1 | Line:Age:Passage) + (1 | Line:Age:Passage:Well) + (1 | area)",
    var_round = NA_real_, var_culture = vc$vcov[vc$grp == "Culture"], var_well = vc$vcov[vc$grp == "WellU"],
    var_residual = vc$vcov[vc$grp == "obs"], singular = lme4::isSingular(fit),
    n_zero_excluded = 0L, unit = "areas (nuclei counts)", stringsAsFactors = FALSE, row.names = NULL)
}

.field_rows <- function(d0, fig_prefix, panel_id, value_col,
                        prefix = "SENSITIVITY (fields + well random effect): ") {
  d <- droplevels(d0[d0$y > 0, ]); d$t <- log(d$y); d$WellU <- factor(d$WellU)
  ctl <- lme4::lmerControl(check.nobs.vs.nlev = "ignore", check.nobs.vs.nRE = "ignore")
  fit <- lmerTest::lmer(t ~ Line * Age + (1 | WellU), data = d, control = ctl)
  r <- rbind(transform(.nested_tidy(fit, FALSE), Comparison = "GLOBAL aging effect"),
             transform(.nested_tidy(fit, TRUE),  Comparison = "per line, aged vs young"))
  pl <- r$Comparison == "per line, aged vs young"
  r$p_BH <- NA_real_; r$p_BH[pl] <- stats::p.adjust(r$p[pl], "BH")
  if (nlevels(d$Line) > 1) {
    a_int <- as.data.frame(stats::anova(fit))["Line:Age", ]
    r <- rbind(r, data.frame(Line = "ALL", est = NA_real_, lo = NA_real_, hi = NA_real_,
                             df = a_int$DenDF, stat = a_int$`F value`, p = a_int$`Pr(>F)`,
                             Comparison = "Line x Age interaction (size of the aging effect differs between lines)",
                             p_BH = NA_real_))
  }
  cnt <- function(L, A) { s <- d[d$Age == A & (L == "ALL" | d$Line == L), ]
    sprintf("%d fields / %d wells", nrow(s), dplyr::n_distinct(s$WellU)) }
  vc <- as.data.frame(lme4::VarCorr(fit))
  res_fields <- data.frame(
    figure = fig_prefix, panel = panel_id, parameter = value_col,
    comparison = paste0(prefix, r$Comparison), line = r$Line,
    n_young = mapply(cnt, r$Line, "YOUNG"), n_aged = mapply(cnt, r$Line, "AGED"),
    scale = "log (ratio AGED/YOUNG)",
    estimate = exp(r$est), conf.low = exp(r$lo), conf.high = exp(r$hi),
    df = r$df, t = r$stat, p_raw = r$p, p_BH_across_lines = r$p_BH,
    model = "lmer(log field value ~ Line * Age + (1 | well))", random_effects = "(1 | well)",
    var_round = NA_real_, var_culture = NA_real_, var_well = vc$vcov[vc$grp == "WellU"],
    var_residual = vc$vcov[vc$grp == "Residual"], singular = lme4::isSingular(fit),
    n_zero_excluded = sum(d0$y <= 0), unit = "fields", stringsAsFactors = FALSE, row.names = NULL)
  out <- res_fields
  n0 <- sum(d0$y == 0)
  if (prefix == "" && n0 >= 10 && n0 / nrow(d0) >= 0.10) {
    d1 <- d0; d1$present <- as.integer(d1$y > 0); d1$WellU <- factor(d1$WellU)
    g <- tryCatch(lme4::glmer(present ~ Line + Age + (1 | WellU), family = stats::binomial, data = d1,
                              control = lme4::glmerControl(optimizer = "bobyqa")), error = function(e) NULL)
    if (!is.null(g)) {
      s <- summary(g)$coefficients; i <- grep("^AgeAGED$", rownames(s))
      pr <- out[1, ]
      pr$comparison <- "GLOBAL presence (value > 0), odds ratio"; pr$line <- "ALL"
      pr$n_young <- sprintf("%d of %d > 0", sum(d1$present[d1$Age == "YOUNG"]), sum(d1$Age == "YOUNG"))
      pr$n_aged  <- sprintf("%d of %d > 0", sum(d1$present[d1$Age == "AGED"]),  sum(d1$Age == "AGED"))
      pr$scale <- "logit (odds ratio AGED/YOUNG)"
      pr$estimate <- exp(s[i, 1]); pr$conf.low <- exp(s[i, 1] - 1.96 * s[i, 2])
      pr$conf.high <- exp(s[i, 1] + 1.96 * s[i, 2]); pr$df <- Inf; pr$t <- s[i, 3]; pr$p_raw <- s[i, 4]
      pr$p_BH_across_lines <- NA_real_
      pr$model <- "glmer(present ~ Line + Age + (1 | well), binomial)"; pr$random_effects <- "(1 | well)"
      pr$var_well <- NA_real_; pr$var_residual <- NA_real_; pr$singular <- lme4::isSingular(g)
      pr$n_zero_excluded <- 0L
      out <- rbind(out, pr)
    }
  }
  out
}

#' Nested-model comparison for one panel.
#'
#' @param df        data frame, one row per observation (field / section / sample)
#' @param value_col name of the response column
#' @param cond_col  column holding "LINE AGE" labels (e.g. "T4 GC YOUNG")
#' @param batch_col column with the batch / derivation / passage label (B1..B3, D1..D3)
#' @param well_col  optional column with a unique well / slide id (NULL = none)
#' @param comparisons list of c(young_label, aged_label), as in target_comparisons
#' @param unit      label of the observation unit written in the CSV
#' @return per-line table in the old compare_groups layout (group1, group2, n1, n2,
#'         estimate, conf.low, conf.high, p_raw) plus p_BH; the full table with the
#'         GLOBAL rows is written to CSV and attached as attr(, "global").
nested_compare <- function(df, value_col, cond_col, batch_col, well_col = NULL,
                           comparisons, unit, fig_prefix, panel_id,
                           res_dir = "processed_data/results", write = TRUE, count_cols = NULL) {
  cs  <- .nested_split_cond(df[[cond_col]])
  lv  <- unique(.nested_split_cond(unlist(comparisons))$line)
  d0  <- data.frame(y = df[[value_col]], Line = cs$line, Age = cs$age,
                    Batch = as.character(df[[batch_col]]),
                    WellU = if (is.null(well_col)) NA_character_ else as.character(df[[well_col]]),
                    Pos   = if (is.null(count_cols)) NA_real_ else as.numeric(df[[count_cols[1]]]),
                    N     = if (is.null(count_cols)) NA_real_ else as.numeric(df[[count_cols[2]]]),
                    stringsAsFactors = FALSE)
  d0  <- d0[is.finite(d0$y) & d0$Line %in% lv & d0$Age %in% c("YOUNG", "AGED") & !is.na(d0$Batch), ]
  d0$Line    <- factor(d0$Line, levels = lv[lv %in% d0$Line])
  d0$Age     <- factor(d0$Age, levels = c("YOUNG", "AGED"))
  d0$Round   <- interaction(d0$Age, d0$Batch, drop = TRUE, sep = ":")
  d0$Culture <- interaction(d0$Line, d0$Age, d0$Batch, drop = TRUE, sep = ":")
  if (!is.null(well_col)) d0$WellU <- interaction(d0$Culture, d0$WellU, drop = TRUE, sep = ":")

  if (!is.null(count_cols)) {
    out <- .binom_rows(d0, fig_prefix, panel_id, value_col)
    out$role <- ifelse(grepl("interaction", out$comparison), "secondary", "primary")
    if (write) {
      dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
      utils::write.csv(out, file.path(res_dir, paste0(fig_prefix, "_", panel_id, "_stats_nested.csv")), row.names = FALSE)
    }
    return(.nested_per_line(out, comparisons, unit, value_col))
  }

  log_scale <- all(d0$y >= 0)
  n_zero    <- if (log_scale) sum(d0$y == 0) else 0L
  d         <- if (log_scale) d0[d0$y > 0, ] else d0
  d$t       <- if (log_scale) log(d$y) else d$y
  d         <- droplevels(d)

  cnt <- function(dd, L, A) {
    s <- dd[dd$Age == A & (L == "ALL" | dd$Line == L), ]
    sprintf("%d %s / %d batches", nrow(s), unit, dplyr::n_distinct(s$Culture))
  }
  bt  <- if (log_scale) exp else identity
  m   <- .nested_fit(d, !is.null(well_col))
  fit <- m$fit
  vc  <- as.data.frame(lme4::VarCorr(fit))
  vget <- function(g) { v <- vc$vcov[vc$grp == g]; if (length(v)) v else NA_real_ }

  rows <- lapply(c(FALSE, TRUE), function(by) {
    r <- .nested_tidy(fit, by)
    r$Comparison <- if (by) "per line, aged vs young" else "GLOBAL aging effect"
    r
  })
  r <- do.call(rbind, rows)
  r$p_BH_lines <- NA_real_
  pl <- r$Comparison == "per line, aged vs young"
  r$p_BH_lines[pl] <- stats::p.adjust(r$p[pl], "BH")

  out <- data.frame(
    figure = fig_prefix, panel = panel_id, parameter = value_col,
    comparison = r$Comparison, line = r$Line,
    n_young = mapply(function(L) cnt(d, L, "YOUNG"), r$Line),
    n_aged  = mapply(function(L) cnt(d, L, "AGED"),  r$Line),
    scale = if (log_scale) "log (ratio AGED/YOUNG)" else "raw (difference AGED-YOUNG)",
    estimate = bt(r$est), conf.low = bt(r$lo), conf.high = bt(r$hi),
    df = r$df, t = r$stat, p_raw = r$p,
    p_BH_across_lines = r$p_BH_lines,
    model = paste("lmer(log(y) ~ Line * Age +", m$random, ")"),
    random_effects = m$random,
    var_round = vget("Round"), var_culture = vget("Culture"), var_well = vget("WellU"),
    var_residual = vget("Residual"), singular = lme4::isSingular(fit),
    n_zero_excluded = n_zero, unit = unit,
    stringsAsFactors = FALSE, row.names = NULL)
  if (!log_scale) out$model <- sub("log\\(y\\)", "y", out$model)

  if (log_scale && n_zero >= 10 && n_zero / nrow(d0) >= 0.10) {
    d0$present <- as.integer(d0$y > 0)
    g <- tryCatch(lme4::glmer(present ~ Line + Age + (1 | Round) + (1 | Culture),
                              family = stats::binomial, data = d0,
                              control = lme4::glmerControl(optimizer = "bobyqa")),
                  error = function(e) NULL)
    if (!is.null(g)) {
      s <- summary(g)$coefficients; i <- grep("^AgeAGED$", rownames(s))
      out <- rbind(out, data.frame(
        figure = fig_prefix, panel = panel_id, parameter = value_col,
        comparison = "GLOBAL presence (value > 0), odds ratio", line = "ALL",
        n_young = sprintf("%d of %d > 0", sum(d0$present[d0$Age == "YOUNG"]), sum(d0$Age == "YOUNG")),
        n_aged  = sprintf("%d of %d > 0", sum(d0$present[d0$Age == "AGED"]),  sum(d0$Age == "AGED")),
        scale = "logit (odds ratio AGED/YOUNG)",
        estimate = exp(s[i, 1]), conf.low = exp(s[i, 1] - 1.96 * s[i, 2]),
        conf.high = exp(s[i, 1] + 1.96 * s[i, 2]), df = Inf, t = s[i, 3], p_raw = s[i, 4],
        p_BH_across_lines = NA_real_,
        model = "glmer(present ~ Line + Age + (1 | Round) + (1 | Culture), binomial)",
        random_effects = "(1 | Round) + (1 | Culture)",
        var_round = NA, var_culture = NA, var_well = NA, var_residual = NA,
        singular = lme4::isSingular(g), n_zero_excluded = 0L, unit = unit,
        stringsAsFactors = FALSE))
    }
  }

  if (unit %in% .workbook_units && log_scale) {
    sens <- out
    sens$comparison <- paste("SENSITIVITY (nested model):", sens$comparison)
    if (unit == "sections") {
      pres <- grepl("presence", out$comparison)
      sens <- sens[!pres, ]
      wb <- .workbook_rows(d0, unit, fig_prefix, panel_id, value_col)
      wb$comparison <- paste("SENSITIVITY (sections as independent units):", wb$comparison)
      out <- rbind(.batch_rows(d0, fig_prefix, panel_id, value_col), out[pres, ], sens, wb)
    } else if (unit == "areas") {
      pres <- grepl("presence", out$comparison)
      sens <- sens[!pres, ]
      wb <- .workbook_rows(d0, unit, fig_prefix, panel_id, value_col)
      wb$comparison <- paste("SENSITIVITY (passage means):", wb$comparison)
      out <- rbind(.batch_rows(d0, fig_prefix, panel_id, value_col, unit = "areas", with_well = TRUE),
                   out[pres, ], sens, wb)
    } else if (unit == "fields") {
      sens$comparison <- sub("^SENSITIVITY \\(nested model\\):",
                             "SENSITIVITY (field-level nested model):", sens$comparison)
      wb <- .workbook_rows(d0, unit, fig_prefix, panel_id, value_col)
      wb$comparison <- paste("SENSITIVITY (wells as independent units):", wb$comparison)
      out <- rbind(.well_rows(d0, fig_prefix, panel_id, value_col), sens, wb)
    } else {
      out <- rbind(.workbook_rows(d0, unit, fig_prefix, panel_id, value_col), sens)
    }
  }
  out$role <- ifelse(grepl("^SENSITIVITY", out$comparison), "sensitivity",
                ifelse(grepl("presence|interaction", out$comparison), "secondary", "primary"))

  if (write) {
    dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
    utils::write.csv(out, file.path(res_dir, paste0(fig_prefix, "_", panel_id, "_stats_nested.csv")),
                     row.names = FALSE)
  }

  .nested_per_line(out, comparisons, unit, value_col)
}

.nested_per_line <- function(out, comparisons, unit, value_col) {
  pl_out <- out[out$comparison == "per line, aged vs young", ]
  key    <- vapply(comparisons, function(cc) .nested_split_cond(cc[1])$line, "")
  res <- do.call(rbind, lapply(seq_along(comparisons), function(k) {
    j <- which(pl_out$line == key[k]); if (!length(j)) return(NULL)
    data.frame(unit = unit, group1 = comparisons[[k]][1], group2 = comparisons[[k]][2],
               n1 = pl_out$n_young[j], n2 = pl_out$n_aged[j],
               estimate = pl_out$estimate[j], conf.low = pl_out$conf.low[j],
               conf.high = pl_out$conf.high[j], p_raw = pl_out$p_raw[j],
               p_BH = pl_out$p_BH_across_lines[j], parameter = value_col,
               stringsAsFactors = FALSE)
  }))
  if (is.null(res)) res <- data.frame(group1 = character(), group2 = character(),
                                      p_raw = numeric(), p_BH = numeric())
  attr(res, "global") <- out[out$comparison != "per line, aged vs young", ]
  res
}

nested_find_up <- function(rel, start = getwd()) {
  d <- normalizePath(start, winslash = "/", mustWork = FALSE)
  repeat {
    f <- file.path(d, rel)
    if (file.exists(f)) return(f)
    p <- dirname(d); if (identical(p, d)) stop("Cannot find ", rel, " above ", start)
    d <- p
  }
}
