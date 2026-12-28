library(dplyr)
library(ggplot2)
library(lmerTest)
library(emmeans)

sex_levels <- c("Female", "Male")
tissue_levels <- c("m4", "m3", "m2", "m1")

# Patient-specific demographic information
patient.info <- df.np %>%
  filter(type == "P") %>%
  transmute(
    id = as.character(id),
    age = as.numeric(as.character(age)),
    sex = case_when(
      tolower(trimws(as.character(sex))) %in% c("female", "f", "w") ~ "Female",
      tolower(trimws(as.character(sex))) %in% c("male", "m") ~ "Male",
      TRUE ~ NA_character_
    )
  ) %>%
  distinct()

# Check patient-specific information
stopifnot(!anyNA(patient.info$id), anyDuplicated(patient.info$id) == 0)
stopifnot(!anyNA(patient.info$sex))
stopifnot(all(as.character(df.E$id) %in% patient.info$id))

# Prepare data
dat.S1E <- df.E %>%
  mutate(id = as.character(id)) %>%
  dplyr::select(-any_of(c("age", "sex"))) %>%
  left_join(patient.info, by = "id") %>%
  filter(is.finite(fig1_exp), is.finite(age), !is.na(sex)) %>%
  mutate(
    sex = factor(sex, levels = sex_levels),
    location = factor(location, levels = tissue_levels),
    id = factor(id),
    tissue_score = as.numeric(location) - 1,
    x = as.numeric(location)
  ) %>%
  filter(!is.na(location)) %>%
  droplevels()

# Check sample sizes
table(dat.S1E$sex, dat.S1E$location)

dat.S1E %>%
  dplyr::group_by(sex) %>%
  dplyr::summarise(
    n_patients = n_distinct(id),
    n_observations = n()
  )

# Check duplicated observations
stopifnot(anyDuplicated(dat.S1E[c("id", "location")]) == 0)

# Check paired structure
table(rowSums(table(dat.S1E$id, dat.S1E$location) > 0))

# Statistical analysis
results <- lapply(sex_levels, function(s) {
  
  dat <- dat.S1E %>% filter(sex == s) %>% droplevels()
  
  stopifnot(identical(levels(dat$location), tissue_levels))
  
  # Age-adjusted linear mixed-effects model
  model <- lmer(fig1_exp ~ location + age + (1 | id), data = dat)
  
  if (lme4::isSingular(model)) warning("Singular fit: ", s)
  
  # Overall P value
  p_overall <- anova(model, ddf = "Satterthwaite")["location", "Pr(>F)"]
  
  # Age-adjusted estimated marginal means
  emm <- emmeans(model, ~ location, lmer.df = "satterthwaite")
  
  # Estimated marginal means and 95% CIs
  adjusted <- as.data.frame(confint(emm, level = 0.95)) %>%
    mutate(sex = s, x = match(location, tissue_levels))
  
  # Pairwise adjusted mean differences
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
  
  # Mean differences and unadjusted 95% CIs
  effects <- as.data.frame(
    summary(pairwise_contrasts, infer = c(TRUE, TRUE),
            level = 0.95, adjust = "none")
  ) %>%
    mutate(sex = s)
  
  list(
    model = model,
    adjusted = adjusted,
    effects = effects,
    p_overall = p_overall
  )
})

names(results) <- sex_levels

# Combine estimated marginal means
adjusted <- bind_rows(lapply(results, function(z) z$adjusted)) %>%
  mutate(sex = factor(sex, levels = sex_levels))

# Combine pairwise comparisons
effects <- bind_rows(lapply(results, function(z) z$effects)) %>%
  mutate(sex = factor(sex, levels = sex_levels))

# Combine overall P values
overall <- data.frame(
  sex = factor(sex_levels, levels = sex_levels),
  p.value = sapply(results, function(z) z$p_overall)
)

# Bonferroni correction across 12 pairwise comparisons
n_tests <- nrow(effects)

effects <- effects %>%
  mutate(
    p.value.raw = p.value,
    lower.CL.raw = lower.CL,
    upper.CL.raw = upper.CL,
    p.value = p.adjust(p.value.raw, method = "bonferroni", n = n_tests),
    critical_t = qt(1 - 0.05 / (2 * n_tests), df = df),
    lower.CL = estimate - critical_t * SE,
    upper.CL = estimate + critical_t * SE
  )

# Bonferroni correction across two overall F-tests
overall <- overall %>%
  mutate(
    p.value.raw = p.value,
    p.value = p.adjust(p.value.raw, method = "bonferroni")
  )

print(adjusted)
print(effects)
print(overall)

# Retain results for Supplementary Table S5
adjusted.S1E <- adjusted
effects.S1E <- effects
overall.S1E <- overall

# Tissue colors
tissue_colors <- c(
  "m4" = "#10747E",
  "m3" = "#4D6D67",
  "m2" = "#A6C253",
  "m1" = "#14552F"
)

# Horizontal offsets
raw_offset <- -0.15
mean_offset <- 0.15

# Patient numbers
n_group <- dat.S1E %>%
  dplyr::group_by(sex) %>%
  dplyr::summarise(n = n_distinct(id), .groups = "drop") %>%
  dplyr::mutate(label = paste0(sex, " (N = ", n, ")"))

sex_labels <- setNames(n_group$label, as.character(n_group$sex))

# Format P values
format_p <- function(p) {
  ifelse(p < 0.001, "< 0.001", paste0("= ", sprintf("%.3f", p)))
}

# Determine data range
y_max <- max(dat.S1E$fig1_exp, adjusted$upper.CL, na.rm = TRUE)
y_min <- min(dat.S1E$fig1_exp, adjusted$lower.CL, na.rm = TRUE)
y_range <- y_max - y_min

# Vertical bracket spacing
spacing <- y_range * 0.1
tip <- y_range * 0.025

# Prepare effect size brackets
brackets <- effects %>%
  dplyr::mutate(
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
    p_label = paste0("P ", format_p(p.value)),
    label = paste0(
      sprintf("%.2f (%.2f, %.2f)", estimate, lower.CL, upper.CL),
      "\n", p_label
    )
  )

# Prepare overall P value annotation
overall_labels <- overall %>%
  dplyr::mutate(
    x = 2.5,
    y = y_min - y_range * 0.12,
    label = paste0("Mixed-model F-test, P ", format_p(p.value))
  )


final_plot <- ggplot() +
  
  # Raw individual observations
  geom_point(
    data = dat.S1E,
    aes(x = x + raw_offset, y = fig1_exp, color = location),
    position = position_jitter(width = 0.09, height = 0, seed = 123),
    size = 2.6, alpha = 0.5
  ) +
  
  # Age-adjusted estimated marginal mean 95% CIs
  geom_errorbar(
    data = adjusted,
    aes(x = x + mean_offset, ymin = lower.CL, ymax = upper.CL, color = location),
    width = 0.12, linewidth = 1.1
  ) +
  
  # Age-adjusted estimated marginal means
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
  
  # Overall P values
  geom_text(
    data = overall_labels,
    aes(x = x, y = y, label = label),
    size = 3.8
  ) +
  
  # Sex-specific panels
  facet_wrap(
    ~ sex, nrow = 1, strip.position = "bottom",
    labeller = labeller(sex = sex_labels)
  ) +
  
  scale_color_manual(values = tissue_colors) +
  
  scale_x_continuous(
    breaks = c(1, 2, 3, 4),
    labels = c("Normal", "Distant-\nnormal", "Adjacent-\nnormal", "Polyp"),
    limits = c(0.5, 4.5)
  ) +
  
  scale_y_continuous(
    breaks = pretty(c(y_min, y_max), n = 5),
    expand = expansion(mult = c(0.03, 0.10))
  ) +
  
  labs(
    x = NULL,
    y = expression(paste("Normalized ", italic("OR51E2"), " mRNA level"))
  ) +
  
  theme_classic(base_size = 14) +
  
  theme(
    legend.position = "none",
    axis.text = element_text(color = "black"),
    axis.text.x = element_text(size = 12, lineheight = 1.1, margin = margin(t = 5)),
    axis.title.y = element_text(size = 13, margin = margin(r = 12)),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks.x = element_blank(),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(size = 14, color = "black", margin = margin(t = 10, b = 5)),
    panel.spacing = grid::unit(0.8, "lines"),
    plot.margin = margin(12, 18, 12, 12)
  )

print(final_plot)

plot.S1E <- final_plot

ggsave(file.path(dirfig, "fig_S1e.svg"), plot.S1E, width = 12, height = 7)


comparison_labels <- c(
  "m3-m4" = "Distant-normal vs. Normal",
  "m2-m4" = "Adjacent-normal vs. Normal",
  "m1-m4" = "Polyp vs. Normal",
  "m2-m3" = "Adjacent-normal vs. Distant-normal",
  "m1-m3" = "Polyp vs. Distant-normal",
  "m1-m2" = "Polyp vs. Adjacent-normal"
)

table.S1E <- effects.S1E %>%
  mutate(
    contrast = factor(contrast, levels = names(comparison_labels)),
    comparison = unname(comparison_labels[as.character(contrast)])
  ) %>%
  arrange(sex, contrast) %>%
  transmute(
    sex,
    comparison,
    estimate,
    lower.CL.raw,
    upper.CL.raw,
    p.value.raw,
    lower.CL,
    upper.CL,
    p.value
  )

print(table.S1E)
