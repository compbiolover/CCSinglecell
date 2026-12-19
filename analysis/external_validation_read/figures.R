#!/usr/bin/env Rscript
# Kaplan-Meier figure for the rectal validation, styled as the colon one.  Run
# from the repository root after validate.R:
#
#   Rscript analysis/external_validation_read/figures.R
#
# The median split is illustrative and was not pre-registered.

suppressPackageStartupMessages({library(survival); library(ggplot2)})
# Reuse validate.R's data loading and scoring: run it up to its analysis section.
src <- readLines("analysis/external_validation_read/validate.R")
eval(parse(text = src[1:(grep("^# --- Analysis helpers", src) - 1L)]))
blue <- "#257de0"; orange <- "#f47230"; ink <- "#1f1f1f"; mute <- "#6b6b6b"
th <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#ececec", linewidth = 0.3),
  text = element_text(colour = ink), axis.text = element_text(colour = mute),
  plot.title = element_text(face = "bold", size = 13), plot.title.position = "plot",
  plot.subtitle = element_text(colour = mute), strip.text = element_text(face = "bold", hjust = 0))

km <- do.call(rbind, lapply(list(c("time", "event", "Cancer-specific survival (primary)"),
                                 c("time2", "event2", "Disease-free survival")), function(e) {
  d <- data.frame(t = clin[[e[1]]], s = clin[[e[2]]],
    grp = ifelse(clin$score > median(clin$score), "High score", "Low score"))
  d <- d[stats::complete.cases(d), ]
  sf <- survfit(Surv(t, s) ~ grp, d)
  lr <- survdiff(Surv(t, s) ~ grp, d)
  ss <- summary(sf, times = seq(0, 120, by = 1), extend = TRUE)
  data.frame(panel = sprintf("%s\n%d events, log-rank p = %.2f", e[3], sum(d$s), 1 - pchisq(lr$chisq, 1)),
    grp = sub("grp=", "", ss$strata), time = ss$time, surv = ss$surv, nrisk = ss$n.risk)
}))
km$panel <- factor(km$panel, levels = unique(km$panel))
ends <- km[km$time == 120, ]
risk <- km[km$time %in% seq(0, 120, 24), ]
risk$y <- ifelse(risk$grp == "High score", 0.03, 0.10)
g <- ggplot(km, aes(time, surv, colour = grp)) +
  geom_step(linewidth = 0.9) +
  geom_text(data = ends, aes(x = 122, label = grp), hjust = 0, size = 3.6, fontface = "bold", show.legend = FALSE) +
  geom_text(data = risk, aes(y = y, label = nrisk), size = 3.1, show.legend = FALSE) +
  annotate("text", x = -3, y = 0.17, label = "Number at risk", hjust = 0, size = 3.1, colour = mute) +
  facet_wrap(~panel) +
  scale_colour_manual(values = c("Low score" = blue, "High score" = orange)) +
  scale_x_continuous(breaks = seq(0, 120, 24), limits = c(-3, 150)) +
  scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(100 * x, "%")) +
  labs(title = "GSE87211 rectal cancer (n = 191) by rectal signature score, split at the median",
    subtitle = "Unadjusted Kaplan-Meier estimates. The median split is illustrative and was not pre-registered.",
    x = "Months", y = "Survival") +
  th + theme(legend.position = "none")
ggsave("analysis/external_validation_read/figures/km.png", g, width = 10.5, height = 5, dpi = 200, bg = "white")
print(levels(km$panel)); print(ends)
