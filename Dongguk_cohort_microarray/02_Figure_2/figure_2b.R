library(stringr)
library(dplyr)
library(tidyr)
library(ggplot2)

load('C:/Users/user/OneDrive - postech.ac.kr/PLC_CRC/submit_final/[261202] BMC Cancer/revision/processing_array7_expression_data_NPT.Rdata')

# Patient ID matching
normal.patient.id <- as.character(as.data.frame(str_split(match$Name_normal, ' ', simplify=T))[,6])
polyp.patient.id <- as.character(as.data.frame(str_split(match$Name_polyp, ' ', simplify=T))[,5])
tumor.patient.id <- as.character(as.data.frame(str_split(match$Name_tumor, ' ', simplify=T))[,5])

stopifnot(
  length(normal.patient.id) == 57L,
  identical(normal.patient.id, polyp.patient.id),
  identical(normal.patient.id, tumor.patient.id),
  !anyNA(normal.patient.id),
  all(nzchar(normal.patient.id)),
  anyDuplicated(normal.patient.id) == 0L
)

table(table(or51e2.match.melt$patientID))
table(table(or51e2.match.melt$patientID, or51e2.match.melt$tissue))
 
# Extract OR51E2 expression (mean across probes)
or51e2.normal <- colMeans(exp.npt[exp.npt$symbol == "OR51E2", 3:59, drop = FALSE])
or51e2.polyp <- colMeans(exp.npt[exp.npt$symbol == "OR51E2", 60:116, drop = FALSE])
or51e2.tumor <- colMeans(exp.npt[exp.npt$symbol == "OR51E2", 117:173, drop = FALSE])

# Generate patient-level expression data
or51e2.wide <- data.frame(
  patientID = c(normal.patient.id, polyp.patient.id, tumor.patient.id),
  tissue = rep(c("N", "P", "C"), each = 57),
  exp = c(or51e2.normal, or51e2.polyp, or51e2.tumor)
) %>%
  pivot_wider(names_from = tissue, values_from = exp) %>%
  arrange(patientID)

head(or51e2.wide)

# Convert wide format to long format
matched <- or51e2.wide %>%
  select(patientID, N, P, C) %>%
  dplyr::rename(id = patientID) %>%
  mutate(id = as.character(id)) %>%
  pivot_longer(cols = c(N, P, C), names_to = "tissue", values_to = "y") %>%
  mutate(tissue = factor(tissue, levels = c("N", "P", "C")))

stopifnot(all(table(matched$id, matched$tissue) == 1L))
table(matched$tissue)
#  N  P  C 
# 57 57 57

# Statistical analysis & Visualization
analyse <- function(dat, tag) {
  lev <- c("N", "P", "C")
  dat <- dat |>
    mutate(id = factor(id), tissue = factor(tissue, levels = lev),
           score = as.integer(tissue) - 1L)
  n <- n_distinct(dat$id)
  stopifnot(n > 1L, nrow(dat) == 3L*n,
            all(table(dat$id, dat$tissue) == 1L),
            all(is.finite(dat$y)))
  
  # 3A. Omnibus one-way repeated-measures ANOVA.
  # Always use Greenhouse-Geisser correction for the omnibus test.
  # summary() also reports the Mauchly test and uncorrected results.
  fit_anova <- afex::aov_ez(
    id = "id", dv = "y", within = "tissue", data = dat,
    anova_table = list(correction = "GG", es = "none")
  )
  print(summary(fit_anova))
  anova_tab <- as.data.frame(anova(fit_anova, correction = "GG"))
  p_anova <- anova_tab[1, "Pr(>F)"]
  stopifnot(length(p_anova) == 1L, is.finite(p_anova))
  # write.csv(anova_tab, file.path(out, paste0(tag, "_ANOVA_GG.csv")))
  # writeLines(capture.output(summary(fit_anova)), file.path(out, paste0(tag, "_ANOVA_diagnostics.txt")))
  
  # 3B. Estimated marginal means (pointwise 95% CIs).
  # Multivariate follow-up uses within-patient covariance and does not
  # impose sphericity on individual contrasts. In complete balanced
  # triplets the EMMs equal the arithmetic group means.
  emm <- emmeans::emmeans(fit_anova, ~ tissue, model = "multivariate")
  m <- as.data.frame(summary(emm, infer = c(TRUE, FALSE),
                             level = .95, adjust = "none"))
  stopifnot(identical(as.character(m$tissue), lev))
  s <- data.frame(tissue = as.character(m$tissue), n = n,
                  mean = m$emmean, se = m$SE, df = m$df,
                  lcl = m$lower.CL, ucl = m$upper.CL,
                  x = match(as.character(m$tissue), lev))
  
  # 3C. Pairwise differences: later minus earlier tissue category.
  # Bonferroni correction across the 3 comparisons applies BOTH
  # to P values and to simultaneous 95% familywise CIs.
  ct <- emmeans::contrast(emm, method = list(
    "P - N" = c(-1, 1, 0),
    "C - N" = c(-1, 0, 1),
    "C - P" = c(0, -1, 1)
  ))
  ctab <- as.data.frame(summary(ct, infer = c(TRUE, TRUE),
                                level = .95, adjust = "bonferroni"))
  raw <- as.data.frame(summary(ct, infer = c(FALSE, TRUE), adjust = "none"))
  stopifnot(identical(as.character(ctab$contrast),
                      c("P - N", "C - N", "C - P")))
  cs <- data.frame(contrast = ctab$contrast, estimate = ctab$estimate,
                   se = ctab$SE, df = ctab$df,
                   lcl = ctab$lower.CL, ucl = ctab$upper.CL,
                   p_raw = raw$p.value, p_adj = ctab$p.value)
  # Optional interpretation on the original scale (ratios of geometric means).
  cs <- cs |> mutate(fold_ratio = 2^estimate, fold_lcl = 2^lcl,
                     fold_ucl = 2^ucl)
  
  # 3D. Trend: tissue scores 0, 1, 2, patient-specific random intercept.
  # The numeric score tests an equally spaced linear contrast, not time.
  # REML and Satterthwaite degrees of freedom.
  fit_trend <- lmerTest::lmer(y ~ score + (1 | id),
                              data = dat, REML = TRUE)
  co <- coef(summary(fit_trend, ddf = "Satterthwaite"))
  b <- co["score", "Estimate"]
  se <- co["score", "Std. Error"]
  df_tr <- co["score", "df"]
  p_tr <- co["score", "Pr(>|t|)"]
  trend <- data.frame(estimate = b, se = se, df = df_tr,
                      lcl = b - qt(.975, df_tr)*se,
                      ucl = b + qt(.975, df_tr)*se,
                      p = p_tr,
                      singular = lme4::isSingular(fit_trend))
  if (trend$singular) warning("Mixed model has a singular fit; inspect before reporting.")
  print(summary(fit_trend, ddf = "Satterthwaite"))
  print(anova_tab); print(s); print(cs); print(trend)
  #write.csv(s, file.path(out, paste0(tag, "_means.csv")), row.names = FALSE)
  #write.csv(cs, file.path(out, paste0(tag, "_contrasts.csv")), row.names = FALSE)
  #write.csv(trend, file.path(out, paste0(tag, "_trend.csv")), row.names = FALSE)
  #writeLines(capture.output(summary(fit_trend)), file.path(out, paste0(tag, "_mixed_model.txt")))
  # Check residuals and fitted values before reporting the trend.
  #pdf(file.path(out, paste0(tag, "_mixed_diagnostics.pdf")), width = 8, height = 4)
  par(mfrow = c(1, 2))
  plot(fitted(fit_trend), resid(fit_trend), xlab = "Fitted values",
       ylab = "Residuals"); abline(h = 0, lty = 2)
  qqnorm(resid(fit_trend)); qqline(resid(fit_trend))
  dev.off()
  
  # 4. Figure: raw dots left; EMM and pointwise 95% CI right.
  dat <- dat |> mutate(x = match(tissue, lev))
  cols <- c(N = "#064777", P = "#18623B", C = "#9B155C")
  yr <- range(c(dat$y, s$lcl, s$ucl))
  span <- diff(yr)
  if (span <= 0) stop("No variation to plot.")
  # Reserve whitespace above data for three comparison brackets.
  # Draw C-P lowest, P-N middle, C-N highest.
  fmtp <- function(p) ifelse(p < .001, "P < 0.001",
                             paste0("P = ", formatC(p, digits=3, format="fg")))
  br <- cs |>
    mutate(x1 = c(1,1,2) + .15, x2 = c(2,3,3) + .15,
           y = yr[2] + span*c(.32,.57,.08),
           lab = paste0(sprintf("%.2f (%.2f, %.2f)", estimate, lcl, ucl),
                        "\n", fmtp(p_adj)))
  cap <- .035 * span
  trend_label <- paste("P for trend", sub("^P ", "", fmtp(p_tr)), sep="\n")
  if (show_anova_p) trend_label <- paste0(
    "ANOVA, ", fmtp(p_anova), "\n", trend_label
  )
  p <- ggplot() +
    geom_point(data=dat, aes(x=x-.15, y=y, color=tissue),
               position=position_jitter(width=.085, height=0, seed=51),
               alpha=.52, size=2.2) +
    geom_errorbar(data=s, aes(x=x+.15, ymin=lcl, ymax=ucl, color=tissue),
                  linewidth=.8, width=.11) +
    geom_point(data=s, aes(x=x+.15, y=mean, color=tissue), shape=15, size=4) +
    geom_segment(data=br, aes(x=x1, xend=x2, y=y, yend=y), linewidth=.65) +
    geom_segment(data=br, aes(x=x1, xend=x1, y=y, yend=y-cap), linewidth=.65) +
    geom_segment(data=br, aes(x=x2, xend=x2, y=y, yend=y-cap), linewidth=.65) +
    geom_text(data=br, aes(x=(x1+x2)/2, y=y+.035*span, label=lab),
              vjust=0, size=3.6, lineheight=.95) +
    annotate("text", x=.62, y=yr[1]-.12*span,
             label=trend_label,
             hjust=0, size=3.5) +
    scale_color_manual(values=cols, guide="none") +
    scale_x_continuous(breaks=1:3, labels=paste0(
      c("Tumor-adjacent\nmucosa","Polyp","Cancer"), "\n(N = ",n,")"),
      limits=c(.5,3.5), expand=c(0,0)) +
    scale_y_continuous(expand=c(0,0)) +
    coord_cartesian(ylim=c(yr[1]-(if(show_anova_p) .29 else .25)*span, yr[2]+.86*span), clip="off") +
    labs(x=NULL, y=expression("RMA-normalized "*italic(OR51E2)*" mRNA expression (log"[2]*" scale)")) +
    theme_classic(base_size=12) +
    theme(axis.title.y=element_text(margin=margin(r=9)),
          axis.text=element_text(color="black"),
          plot.margin=margin(12,15,10,10))
  print(p)
  # ggsave(file.path(out, paste0(tag,"_figure.pdf")), p, width=6.6, height=5.7)
  ggsave(file.path(dirfig, paste0(tag,"fig_2b.svg")), p, width=6.6,height=5.7, dpi=300)
  invisible(list(anova=anova_tab, fit_anova=fit_anova, fit_trend=fit_trend,
                 means=s, contrasts=cs, trend=trend, plot=p))
}

show_anova_p <- FALSE
main <- analyse(matched, "all_matched")

