######################################################################################################################################
#
# R code for a manuscript entitled "Risk-prediction-based analysis for sex-specific fecal immunochemical cut-off strategies for the Finnish colorectal cancer screening programme"
# Ida Nuortio[1,2], Maiju Pankakoski[1], Aapeli Nevala[1,3]
#
# 1 Finnish Cancer Registry, Finland
# 2 University of Helsinki, Faculty of Medicine, Finland
# 3 University of Helsinki, Department of Mathematics and Statistics
#
# Link to publication: TBA (unpublished)
#
#####################################################################################################################################

# =============================================================================
# FIT screening: tables, figures and regression models
# =============================================================================

library(data.table)
library(ggplot2)
library(mgcv)
library(Epi)

source("plot_functions.R")   # theme_pub(), tag_labeller(), save_tiff(), forest plot

# fcrcl <- fread(...)
# out_dir <- "..."

# Codes used below:
#   interval_cancer_type     2 = interval cancer after negative FIT
#                            3 = interval cancer after positive FIT
#                            6 = screen-detected cancer
#   histology_classification 2 = advanced adenoma
#   sex                      0 = male, 1 = female

FIT_CUTOFF <- 25     # programme cut-off for a positive FIT (ug Hb/g)
FIT_LOD    <- 2.55   # limit of detection


# -----------------------------------------------------------------------------
# Analysis groups (defined once; all NA comparisons are treated as FALSE)
# -----------------------------------------------------------------------------
fcrcl[, `:=`(
  attended     = primary_attended %in% TRUE,
  # reported positive, but numeric value under the cut-off
  inconsistent = (primary_result_boolean & primary_result_numeric < FIT_CUTOFF) %in% TRUE
)]
fcrcl[, no_numeric := inconsistent | (attended & is.na(primary_result_numeric))]
fcrcl[, analysed   := attended & !no_numeric]   # attended, with a valid numeric result

# Values at or below the limit of detection replaced by U(0, LOD)
set.seed(2022)
fcrcl[, primary_result_imputed := primary_result_numeric]
fcrcl[primary_result_numeric <= FIT_LOD, primary_result_imputed := runif(.N, 0, FIT_LOD)]

fcrcl[, `:=`(
  fit_pos = analysed & primary_result_boolean %in% TRUE  & primary_result_numeric >= FIT_CUTOFF,
  fit_neg = analysed & primary_result_boolean %in% FALSE & primary_result_imputed <  FIT_CUTOFF
)]

# Outcomes within the screening round
fcrcl[, `:=`(
  outcome_cancer         = as.integer(interval_cancer_type %in% c(2, 3, 6)),
  outcome_cancer_adenoma = as.integer(interval_cancer_type %in% c(2, 3, 6) |
                                        histology_classification %in% 2)
)]

# Model covariates
fcrcl[, `:=`(
  primary_log         = log(primary_result_imputed),
  sex_factor          = factor(sex, levels = c(1, 0), labels = c("Female", "Male")),  # ref: Female
  scr_agegroup_factor = relevel(factor(scr_agegroup), ref = "64")
)]


# =============================================================================
# Table 1 (formatted elsewhere)
# =============================================================================
table_1 <- fcrcl[, .(
  "Invited"                     = .N,
  "Attended"                    = sum(attended),
  "No numeric result reported"  = sum(no_numeric),
  "Tested positive"             = sum(fit_pos),
  "Interval cancers, negatives" = sum(analysed & interval_cancer_type %in% 2),
  "Interval cancers, positives" = sum(analysed & interval_cancer_type %in% 3),
  "Screen detected cancers"     = sum(analysed & interval_cancer_type %in% 6),
  "Advanced adenomas"           = sum(analysed & histology_classification %in% 2 &
                                        !interval_cancer_type %in% 6)
), keyby = .(sex, scr_agegroup)]
table_1


# =============================================================================
# Figure 1 (flowchart drawn elsewhere; numbers = column totals of Table 1)
# =============================================================================
figure_1 <- table_1[, lapply(.SD, sum), .SDcols = !c("sex", "scr_agegroup")]
figure_1[, "Cancers in positives" := `Interval cancers, positives` + `Screen detected cancers`]
figure_1


# =============================================================================
# Table 2 (formatted elsewhere)
# =============================================================================
table_2 <- fcrcl[analysed == TRUE, .(
  N               = .N,
  cancers_pos_fit = sum(interval_cancer_type %in% c(3, 6)),
  cancers_neg_fit = sum(interval_cancer_type %in% 2)
), keyby = .(
  sex,
  positive  = primary_result_numeric >= FIT_CUTOFF,
  fit_range = cut(primary_result_numeric, c(0, 2.56, 15, 25, 50, 100, Inf), right = FALSE)
)]
table_2


# =============================================================================
# Figure 2: positivity rate, PPV and sensitivity at alternative cut-offs
# =============================================================================
#   Positivity rate = FIT >= cut-off / all analysed
#   PPV             = cancers among FIT >= cut-off
#   Sensitivity     = FIT >= cut-off among all cancers (incl. interval cancers)

cutoffs <- c(FIT_LOD, 15, FIT_CUTOFF)

dt <- fcrcl[analysed == TRUE]
dt[, cancer := (interval_cancer_type > 0) %in% TRUE]

for (k in cutoffs) {
  above <- dt$primary_result_imputed >= k
  set(dt, j = paste0("pos_",  k), value = as.integer(above))
  set(dt, j = paste0("ppv_",  k), value = fifelse(above,     as.integer(dt$cancer), NA_integer_))
  set(dt, j = paste0("sens_", k), value = fifelse(dt$cancer, as.integer(above),     NA_integer_))
}

# outcome.rate.summary(): in-house function returning the proportion (perc) of
# outcome == 1 among non-missing values with 95% CI (ci.lo, ci.hi), by stratum;
# the intervals are calculated using exact binomial model and 95% confidence
outcomes <- CJ(metric = c("pos", "ppv", "sens"), cutoff = cutoffs)[, paste0(metric, "_", cutoff)]
t_rates <- rbindlist(lapply(outcomes, function(o) {
  outcome.rate.summary(dt = dt, outcome.col.name = o, stratum.col.names = "sex")[, outcome := o]
}))

t_rates <- t_rates[!is.na(sex)]
t_rates[, c("metric", "cutoff") := tstrsplit(outcome, "_", fixed = TRUE)]
t_rates[, `:=`(
  metric        = factor(metric, levels = c("pos", "ppv", "sens"),
                         labels = c("Positivity rate", "PPV", "Sensitivity")),
  `FIT cut-off` = factor(cutoff, levels = as.character(cutoffs)),
  sex           = factor(sex, levels = c(0, 1), labels = c("Male", "Female"))
)]
t_rates[, .(`FIT cut-off`, metric, sex, perc, ci.lo, ci.hi, N, y)]

p2 <- ggplot(t_rates, aes(x = sex, y = perc * 100, fill = `FIT cut-off`)) +
  geom_col(position = position_dodge(0.9), width = 0.8, colour = "black", linewidth = 0.3) +
  geom_errorbar(aes(ymin = ci.lo * 100, ymax = ci.hi * 100),
                position = position_dodge(0.9), width = 0.2, linewidth = 0.6) +
  geom_text(aes(y = ci.hi * 100, label = round(perc * 100, 1)),
            position = position_dodge(0.9), vjust = -0.6, size = 5) +
  facet_wrap(vars(metric), ncol = 1, scales = "free", labeller = tag_labeller) +
  scale_fill_brewer(palette = "Set2") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.3))) +
  labs(x = NULL, y = "%") +
  theme_pub(legend_position = "top") +
  theme(plot.margin = margin(15, 10, 5, 5))
p2
# save_tiff(p2, file.path(out_dir, "figure_2.tiff"), width = 8, height = 10)


# =============================================================================
# Figure 3: logistic regression (log FIT score, sex, age group), 2022
# =============================================================================
pos22 <- fcrcl[fit_pos == TRUE]
neg22 <- fcrcl[fit_neg == TRUE]

fit_logit <- function(outcome, data) {
  glm(reformulate(c("primary_log", "sex_factor", "scr_agegroup_factor"), outcome),
      family = binomial("logit"), data = data)
}

models <- list(
  "Cancer or adenoma in Positives" = fit_logit("outcome_cancer_adenoma", pos22),
  "Cancer in Positives"            = fit_logit("outcome_cancer",         pos22),
  "Cancer in Negatives"            = fit_logit("outcome_cancer",         neg22)
)
lapply(models, summary)

p3 <- build_forest_plot(prepare_model_est(models))
p3
# save_tiff(p3, file.path(out_dir, "figure_3.tiff"), width = 10, height = 7)


# =============================================================================
# Figure 4: predicted probability by FIT score (GAM), age group 64
# =============================================================================
predict_by_fit <- function(data, fit_values) {
  m <- gam(reformulate(c("s(primary_result_imputed, bs = 'cr')", "sex_factor",
                         "scr_agegroup_factor"), "outcome_cancer"),
           family = binomial("logit"), data = data)
  gam.check(m)

  nd <- CJ(primary_result_imputed = fit_values, sex = levels(data$sex_factor))
  nd[, `:=`(sex_factor          = factor(sex, levels = levels(data$sex_factor)),
            scr_agegroup_factor = factor("64", levels = levels(data$scr_agegroup_factor)))]
  pr <- predict(m, newdata = nd, type = "response", se.fit = TRUE)
  nd[, .(fit_score = primary_result_imputed, sex, probability = pr$fit, se = pr$se.fit)]
}

pred <- rbind(
  predict_by_fit(pos22, 25:170)[, group := "Positives"],
  predict_by_fit(neg22, 2:24)[,   group := "Negatives"]
)
pred[, group := factor(group, levels = c("Negatives", "Positives"))]

p4 <- ggplot(pred, aes(x = fit_score, y = probability, colour = sex)) +
  geom_ribbon(aes(ymin = probability - 1.96 * se, ymax = probability + 1.96 * se, fill = sex),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.1) +
  facet_grid(cols = vars(group), scales = "free", labeller = tag_labeller) +
  scale_colour_brewer(palette = "Set2", direction = -1) +
  scale_fill_brewer(palette = "Set2", direction = -1) +
  labs(x = "FIT score", y = "Probability") +
  theme_pub() +
  theme(legend.title = element_blank())
p4
# save_tiff(p4, file.path(out_dir, "figure_4.tiff"), width = 10, height = 7)
