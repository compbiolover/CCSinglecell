#!/usr/bin/env Rscript
# Figures for the external validation write-up.  Run from the repository root,
# after validate.R (it reads that script's result tables):
#
#   Rscript analysis/external_validation/figures.R
#
# Writes forest.png and km.png to analysis/external_validation/figures/.  The
# Kaplan-Meier median split is illustrative and was not pre-registered.

suppressPackageStartupMessages({library(survival); library(ggplot2)})
# Reuse validate.R's data loading and scoring: run it up to its analysis section.
src <- readLines("analysis/external_validation/validate.R")
eval(parse(text = src[1:(grep("^# --- Analysis helpers", src) - 1L)]))
out_dir <- "analysis/external_validation/figures"
dir.create(out_dir, showWarnings = FALSE)
blue <- "#257de0"; orange <- "#f47230"; ink <- "#1f1f1f"; mute <- "#6b6b6b"
th <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
  text = element_text(colour = ink), axis.text = element_text(colour = mute),
  plot.title = element_text(face = "bold", size = 13), plot.title.position = "plot",
  plot.subtitle = element_text(colour = mute), strip.text = element_text(face = "bold", hjust = 0))

# --- Forest plot ---------------------------------------------------------------
r <- "analysis/external_validation/results"
p <- read.csv(file.path(r, "primary.csv")); s <- read.csv(file.path(r, "secondary.csv"))
p$analysis <- "Primary: overall survival"
keep <- c("analysis", "cohort", "hr_per_sd", "lower", "upper", "events")
f <- rbind(p[, keep], s[!grepl("^deviation", s$analysis), keep])
f$label <- sub("^[0-9]: ", "", f$analysis)
f$label <- sub("relapse-free survival|progression-free survival", "Relapse- or progression-free survival", f$label)
f$label <- sub("^OS, ", "", f$label); f$label <- sub("^also", "Also", f$label)
f$label <- sub("^stage", "Stage", f$label); f$label <- sub("^the", "The", f$label)
f$label <- factor(f$label, levels = rev(unique(f$label)))
f$txt <- sprintf("%.2f (%.2f–%.2f)", f$hr_per_sd, f$lower, f$upper)
pd <- position_dodge(width = 0.6)
g <- ggplot(f, aes(hr_per_sd, label, colour = cohort, group = cohort)) +
  geom_vline(xintercept = 1, colour = mute, linewidth = 0.4) +
  geom_linerange(aes(xmin = lower, xmax = upper), position = pd, linewidth = 0.7) +
  geom_point(position = pd, size = 2.8) +
  geom_text(aes(x = 2.05, label = txt), position = pd, hjust = 0, size = 3.3, colour = ink, show.legend = FALSE) +
  scale_x_log10(breaks = c(0.9, 1, 1.25, 1.5, 1.75), limits = c(0.85, 2.9)) +
  scale_colour_manual(values = c("GSE39582" = blue, "AC-ICAM" = orange), breaks = c("GSE39582", "AC-ICAM")) +
  labs(title = "Hazard ratio per SD of the signature score, adjusted for age and stage",
    subtitle = "Points are estimates, lines 95% confidence intervals. All rows below the first are exploratory.",
    x = "Hazard ratio per SD (log scale)", y = NULL, colour = NULL) +
  th + theme(legend.position = "top", legend.justification = "left", panel.grid.major.y = element_blank(),
    axis.text.y = element_text(colour = ink, size = 11))
ggsave(file.path(out_dir, "forest.png"), g, width = 9.5, height = 5.2, dpi = 200, bg = "white")

# --- Kaplan-Meier, score split at the cohort median (illustrative; not pre-registered)
km <- do.call(rbind, lapply(names(cohorts), function(nm) {
  d <- cohorts[[nm]]$clin
  d$grp <- ifelse(d$score > median(d$score), "High score", "Low score")
  sf <- survfit(Surv(time, event) ~ grp, d)
  lr <- survdiff(Surv(time, event) ~ grp, d)
  ss <- summary(sf, times = seq(0, 120, by = 1), extend = TRUE)
  data.frame(cohort = sprintf("%s  (n = %d, log-rank p = %.3f)", nm, nrow(d), 1 - pchisq(lr$chisq, 1)),
    grp = sub("grp=", "", ss$strata), time = ss$time, surv = ss$surv, nrisk = ss$n.risk)
}))
km$cohort <- factor(km$cohort, levels = unique(km$cohort))
ends <- km[km$time == 120, ]
risk <- km[km$time %in% seq(0, 120, 24), ]
risk$y <- ifelse(risk$grp == "High score", 0.03, 0.10)
g2 <- ggplot(km, aes(time, surv, colour = grp)) +
  geom_step(linewidth = 0.9) +
  geom_text(data = ends, aes(x = 122, label = grp), hjust = 0, size = 3.6, fontface = "bold", show.legend = FALSE) +
  geom_text(data = risk, aes(y = y, label = nrisk), size = 3.1, show.legend = FALSE) +
  annotate("text", x = -3, y = 0.17, label = "Number at risk", hjust = 0, size = 3.1, colour = mute) +
  facet_wrap(~cohort) +
  scale_colour_manual(values = c("Low score" = blue, "High score" = orange)) +
  scale_x_continuous(breaks = seq(0, 120, 24), limits = c(-3, 150)) +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(100 * x, "%")) +
  labs(title = "Overall survival by signature score, split at each cohort's median",
    subtitle = "Unadjusted Kaplan–Meier estimates. The median split is illustrative and was not pre-registered.",
    x = "Months since diagnosis", y = "Overall survival") +
  th + theme(legend.position = "none")
ggsave(file.path(out_dir, "km.png"), g2, width = 10.5, height = 5, dpi = 200, bg = "white")
print(unique(km$cohort)); print(ends)
