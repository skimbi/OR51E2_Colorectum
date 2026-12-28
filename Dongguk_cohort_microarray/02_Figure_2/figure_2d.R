## 1) Prepare data =====
df.E <- df.p %>%
  mutate(
    fig1_exp = mrna,
    location = factor(location, levels = c("m4", "m3", "m2", "m1")),
    id = factor(id)
  ) %>%
  filter(is.finite(fig1_exp), !is.na(location), !is.na(id)) %>%
  mutate(
    tissue_score = as.numeric(location) - 1,
    x = as.numeric(location)
  ) %>%
  droplevels()

# Check sample composition
table(df.E$location)
table(table(df.E$id))
table(df.E$id, df.E$location)

## 2) Linear mixed-effects model =====
model <- lmer(fig1_exp ~ location + (1 | id), data = df.E)

# Overall P value for tissue type
p_overall <- anova(model, ddf = "Satterthwaite")["location", "Pr(>F)"]

# Estimated marginal means and 95% CIs
emm <- emmeans(model, ~ location, lmer.df = "satterthwaite")

adjusted <- as.data.frame(confint(emm, level = 0.95))

adjusted$x <- match(adjusted$location, c("m4", "m3", "m2", "m1"))

# Pairwise mean differences
pairwise_contrasts <- contrast(
  emm,
  method = list(
    "m3-m4" = c(-1, 1, 0, 0),
    "m2-m3" = c(0, -1, 1, 0),
    "m1-m2" = c(0, 0, -1, 1),
    "m2-m4" = c(-1, 0, 1, 0),
    "m1-m3" = c(0, -1, 0, 1),
    "m1-m4" = c(-1, 0, 0, 1)
  )
)

# Effect sizes and Bonferroni-adjusted 95% CIs
effects <- as.data.frame(
  summary(pairwise_contrasts, infer = c(TRUE, TRUE), level = 0.95, adjust = "bonferroni")
)

effects$p.nominal <- summary(
  pairwise_contrasts,
  adjust = "none"
)$p.value


print(adjusted)
print(effects)
print(p_overall)

## 3) Linear trend accounting for within-patient correlation =====
model_trend <- lmerTest::lmer(
  fig1_exp ~ tissue_score + (1 | id),
  data = df.E,
  REML = TRUE
)

# Fixed-effect coefficients with Satterthwaite degrees of freedom
co <- summary(model_trend, ddf = "Satterthwaite")$coefficients

b <- co["tissue_score", "Estimate"]
se <- co["tissue_score", "Std. Error"]
df <- co["tissue_score", "df"]
p_trend <- co["tissue_score", "Pr(>|t|)"]

# Effect size and 95% CI
trend_effect <- data.frame(
  estimate = b,
  SE = se,
  df = df,
  lower.CL = b - qt(0.975, df) * se,
  upper.CL = b + qt(0.975, df) * se,
  p.value = p_trend
)

print(trend_effect)



# Tissue colors
tissue_colors <- c(
  "m4" = "#0F747E",
  "m3" = "#4D706A",
  "m2" = "#A5C051",
  "m1" = "#0F5229"
)

# Horizontal offsets
raw_offset <- -0.15
mean_offset <- 0.15

# Sample sizes
n_group <- table(df.E$location)

x_labels <- paste0(
  c("Normal", "Distant-\nnormal", "Adjacent-\nnormal", "Polyp"),
  "\n(N = ", as.integer(n_group[c("m4", "m3", "m2", "m1")]), ")"
)

# Format P values
format_p <- function(p) {
  if (p < 0.001) {
    "< 0.001"
  } else {
    paste0("= ", sprintf("%.3f", p))
  }
}

# Determine data range
y_max <- max(df.E$fig1_exp, adjusted$upper.CL, na.rm = TRUE)
y_min <- min(df.E$fig1_exp, adjusted$lower.CL, na.rm = TRUE)
y_range <- y_max - y_min

# Vertical bracket spacing
spacing <- y_range * 0.05
tip <- y_range * 0.035

# Prepare effect size brackets
brackets <- effects %>%
  mutate(
    x1 = case_when(
      contrast == "m3-m4" ~ 1,
      contrast == "m2-m3" ~ 2,
      contrast == "m1-m2" ~ 3,
      contrast == "m2-m4" ~ 1,
      contrast == "m1-m3" ~ 2,
      contrast == "m1-m4" ~ 1
    ),
    x2 = case_when(
      contrast == "m3-m4" ~ 2,
      contrast == "m2-m3" ~ 3,
      contrast == "m1-m2" ~ 4,
      contrast == "m2-m4" ~ 3,
      contrast == "m1-m3" ~ 4,
      contrast == "m1-m4" ~ 4
    ),
    x_mid = (x1 + x2) / 2,
    y = y_max + spacing * case_when(
      contrast == "m1-m2" ~ 1,
      contrast == "m2-m3" ~ 2,
      contrast == "m3-m4" ~ 3,
      contrast == "m1-m3" ~ 4,
      contrast == "m2-m4" ~ 5,
      contrast == "m1-m4" ~ 6
    ),
    p_label = ifelse(p.value < 0.001, "P < 0.001", paste0("P = ", sprintf("%.3f", p.value))),
    label = paste0(sprintf("%.2f (%.2f, %.2f)", estimate, lower.CL, upper.CL), "\n", p_label)
  )

final_plot <- ggplot() +
  
  # Raw individual observations
  geom_point(
    data = df.E,
    aes(x = x + raw_offset, y = fig1_exp, color = location),
    position = position_jitter(width = 0.09, height = 0, seed = 123),
    size = 2.6, alpha = 0.5
  ) +
  
  # Estimated marginal mean 95% confidence intervals
  geom_errorbar(
    data = adjusted,
    aes(x = x + mean_offset, ymin = lower.CL, ymax = upper.CL, color = location),
    width = 0.12, linewidth = 1.1
  ) +
  
  # Estimated marginal means
  geom_point(
    data = adjusted,
    aes(x = x + mean_offset, y = emmean, color = location),
    shape = 15, size = 4.5
  ) +
  
  # Horizontal bracket lines
  geom_segment(
    data = brackets,
    aes(x = x1, xend = x2, y = y, yend = y),
    linewidth = 0.65
  ) +
  
  # Left bracket tips
  geom_segment(
    data = brackets,
    aes(x = x1, xend = x1, y = y, yend = y - tip),
    linewidth = 0.65
  ) +
  
  # Right bracket tips
  geom_segment(
    data = brackets,
    aes(x = x2, xend = x2, y = y, yend = y - tip),
    linewidth = 0.65
  ) +
  
  # Mean differences and Bonferroni-adjusted 95% CIs
  geom_text(
    data = brackets,
    aes(x = x_mid, y = y + tip, label = label),
    fontface = "bold", size = 3.8, vjust = 0
  ) +
  
  scale_color_manual(values = tissue_colors) +
  
  scale_x_continuous(
    breaks = c(1, 2, 3, 4),
    labels = x_labels,
    limits = c(0.5, 4.5)
  ) +
  
  scale_y_continuous(
    breaks = pretty(c(y_min, y_max), n = 5),
    expand = expansion(mult = c(0.03, 0.10))
  ) +
  
  labs(
    x = NULL,
    y = expression(paste("Normalized ", italic("OR51E2"), " expression")),
    subtitle = paste0(
      "P for trend ", format_p(p_trend),
      "\nMixed-model F-test, P ", format_p(p_overall)
    )
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "none",
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(size = 13, lineheight = 1.1, margin = margin(t = 8)),
    axis.title.y = element_text(size = 13, margin = margin(r = 12)),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks.x = element_blank(),
    plot.subtitle = element_text(hjust = 0.5, size = 13, lineheight = 1.2, margin = margin(b = 8)),
    plot.margin = margin(12, 18, 12, 12)
  )

print(final_plot)

ggsave(file.path(dirfig, "fig_1e.svg"), final_plot, width = 7.5, height = 7.5)
