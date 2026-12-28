# 1. Statistical analysis ========================================

## 1) Prepare data =====
df.D <- df.npc %>%
  mutate(type = case_when(
    type == "N" ~ "N",
    type == "P" & highrisk == 0 ~ "LP",
    type == "P" & highrisk == 1 ~ "HP",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(type), is.finite(fig1_exp)) %>%
  mutate(type = factor(type, levels = c("N", "LP", "HP")))

dat2 <- df.D %>%
  mutate(
    sex = factor(sex)
  ) %>%
  filter(complete.cases(fig1_exp, type, age, sex)) %>%
  mutate(
    tissue_score = as.numeric(type) - 1,
    x = as.numeric(type)
  )

## 2) Age- and sex-adjusted ANCOVA =====
model <- lm(
  fig1_exp ~ type + age + sex,
  data = dat2
)

# Overall P value for tissue type
p_overall <- drop1(model, test = "F")["type", "Pr(>F)"]

# Adjusted means and 95% CIs
emm <- emmeans(model, ~ type, weights = "equal")
adjusted <- as.data.frame(confint(emm, level = 0.95))
adjusted$x <- match(adjusted$type, c("N", "LP", "HP"))

# Pairwise mean differences
pairwise_contrasts <- contrast(
  emm,
  method = list(
    "LP-N" = c(-1, 1, 0),
    "HP-LP" = c(0, -1, 1),
    "HP-N" = c(-1, 0, 1)
  )
)

# Effect sizes and Bonferroni-adjusted 95% CIs
effects <- as.data.frame(
  summary(
    pairwise_contrasts,
    infer = c(TRUE, TRUE),
    level = 0.95,
    adjust = "bonferroni"
  )
)

effects$p.nominal <- summary(
  pairwise_contrasts,
  adjust = "none"
)$p.value


print(adjusted)
print(effects)

## 3) Age- and sex-adjusted linear trend =====
model_trend <- lm(
  fig1_exp ~ tissue_score + age + sex,
  data = dat2
)

p_trend <- summary(model_trend)$coefficients[
  "tissue_score", "Pr(>|t|)"
]

# Effect size & 95% CI
trend_effect <- data.frame(
  estimate = coef(model_trend)["tissue_score"],
  lower.CL = confint(model_trend)["tissue_score", 1],
  upper.CL = confint(model_trend)["tissue_score", 2],
  p.value = p_trend
)

print(trend_effect)



# Colors from your original figure
tissue_colors <- c(
  "N" = "#073B70",
  "LP" = "#D7AB32",
  "HP" = "#9A130F"
)

# Horizontal offsets
raw_offset <- -0.15
mean_offset <- 0.15

# Sample sizes
n_group <- table(dat2$type)

x_labels <- paste0(
  c("Normal", "Low-risk", "High-risk"),
  "\n(N = ", as.integer(n_group), ")"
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
y_max <- max(
  dat2$fig1_exp,
  adjusted$upper.CL,
  na.rm = TRUE
)

y_min <- min(
  dat2$fig1_exp,
  adjusted$lower.CL,
  na.rm = TRUE
)

y_range <- y_max - y_min

# Vertical bracket spacing
spacing <- y_range * 0.18
tip <- y_range * 0.035

# Prepare effect size brackets
# C-P: lowest
# P-N: middle
# C-N: highest

brackets <- effects %>%
  mutate(
    x1 = case_when(contrast == "LP-N" ~ 1, contrast == "HP-LP" ~ 2, contrast == "HP-N" ~ 1),
    x2 = case_when(contrast == "LP-N" ~ 2, contrast == "HP-LP" ~ 3, contrast == "HP-N" ~ 3),
    x_mid = (x1 + x2) / 2,
    y = y_max + spacing * case_when(
      contrast == "HP-LP" ~ 1,
      contrast == "LP-N" ~ 2,
      contrast == "HP-N" ~ 3
    ),
    p_label = ifelse(p.value < 0.001, "P < 0.001", paste0("P = ", sprintf("%.3f", p.value))),
    label = paste0(sprintf("%.2f (%.2f, %.2f)", estimate, lower.CL, upper.CL), "\n", p_label)
  )
spacing <- y_range * 0.24




final_plot <- ggplot() +
  
  # Raw individual observations
  geom_point(
    data = dat2,
    aes(
      x = x + raw_offset,
      y = fig1_exp,
      color = type
    ),
    position = position_jitter(
      width = 0.09,
      height = 0,
      seed = 123
    ),
    size = 2.6,
    alpha = 0.5
  ) +
  
  # Adjusted mean 95% confidence intervals
  geom_errorbar(
    data = adjusted,
    aes(
      x = x + mean_offset,
      ymin = lower.CL,
      ymax = upper.CL,
      color = type
    ),
    width = 0.12,
    linewidth = 1.1
  ) +
  
  # Adjusted means: solid squares
  geom_point(
    data = adjusted,
    aes(
      x = x + mean_offset,
      y = emmean,
      color = type
    ),
    shape = 15,
    size = 4.5
  ) +
  
  # Horizontal bracket lines
  geom_segment(
    data = brackets,
    aes(
      x = x1,
      xend = x2,
      y = y,
      yend = y
    ),
    linewidth = 0.65
  ) +
  
  # Left bracket tips
  geom_segment(
    data = brackets,
    aes(
      x = x1,
      xend = x1,
      y = y,
      yend = y - tip
    ),
    linewidth = 0.65
  ) +
  
  # Right bracket tips
  geom_segment(
    data = brackets,
    aes(
      x = x2,
      xend = x2,
      y = y,
      yend = y - tip
    ),
    linewidth = 0.65
  ) +
  
  # Adjusted mean differences and 95% CIs
  geom_text(
    data = brackets,
    aes(
      x = x_mid,
      y = y + tip,
      label = label
    ),
    fontface = "bold",
    size = 3.8,
    vjust = 0
  ) +
  
  scale_color_manual(
    values = tissue_colors
  ) +
  
  scale_x_continuous(
    breaks = c(1, 2, 3),
    labels = x_labels,
    limits = c(0.5, 3.5)
  ) +
  
  scale_y_continuous(
    breaks = pretty(
      c(y_min, y_max),
      n = 5
    ),
    expand = expansion(
      mult = c(0.03, 0.10)
    )
  ) +
  
  labs(
    x = NULL,
    y = expression(
      paste(
        "Normalized ",
        italic("OR51E2"),
        " fig1_exp level"
      )
    ),
    subtitle = paste0(
      "P for trend ", format_p(p_trend),
      "\nANCOVA, P ", format_p(p_overall)
    )
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "none",
    
    axis.text = element_text(
      color = "black"
    ),
    
    axis.text.x = element_text(
      size = 13,
      lineheight = 1.1,
      margin = margin(t = 8)
    ),
    
    axis.title.y = element_text(
      size = 13,
      margin = margin(r = 12)
    ),
    
    axis.line = element_line(
      linewidth = 0.8
    ),
    
    axis.ticks.x = element_blank(),
    
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 13,
      lineheight = 1.2,
      margin = margin(b = 8)
    ),
    
    plot.margin = margin(12, 18, 12, 12)
  )

print(final_plot)
ggsave(file.path(dirfig, "fig_1d.svg"), final_plot, width = 6, height = 6)

