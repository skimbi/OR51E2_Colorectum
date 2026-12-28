# Check original variable formats
table(df.np$sex, useNA = "ifany")
summary(df.np$age)

# Prepare data
dat.S1BC <- df.npc %>%
  dplyr::filter(type %in% c("N", "P"), is.finite(fig1_exp)) %>%
  dplyr::mutate(type = factor(type, levels = c("N", "P")))%>%
  dplyr::mutate(
    type = factor(type, levels = c("N", "P")),
    fig1_exp = as.numeric(as.character(fig1_exp)),
    age = as.numeric(as.character(age)),
    sex_gp = case_when(
      sex %in% c("w") ~ "Female",
      sex %in% c("m") ~ "Male",
      TRUE ~ "Male"
    ),
    sex_gp = factor(sex_gp, levels = c("Female", "Male")),
    age_group = factor(ifelse(age < 50, "< 50 years", "\u2265 50 years"), levels = c("< 50 years", "\u2265 50 years")),
    x = as.numeric(type)
  )

# Check sample sizes
table(dat.S1BC$sex, dat.S1BC$type)
table(dat.S1BC$age_group, dat.S1BC$type)

run_subgroup_ancova <- function(data, subgroup, covariates, use_HC3 = FALSE) {
  
  subgroup_levels <- levels(data[[subgroup]])
  
  # Subgroup-specific ANCOVA
  results <- lapply(subgroup_levels, function(s) {
    
    dat <- data %>%
      filter(.data[[subgroup]] == s) %>%
      droplevels()
    
    # ANCOVA model
    model_formula <- reformulate(c("type", covariates), response = "fig1_exp")
    model <- lm(model_formula, data = dat)
    
    # Estimated marginal means
    if (use_HC3) {
      V_HC3 <- sandwich::vcovHC(model, type = "HC3")
      emm <- emmeans(model, ~ type, weights = "equal", vcov. = V_HC3)
    } else {
      emm <- emmeans(model, ~ type, weights = "equal")
    }
    
    # Adjusted means and 95% CIs
    adjusted <- as.data.frame(confint(emm, level = 0.95)) %>%
      dplyr::mutate(subgroup = s, x = match(type, c("N", "P")))
    
    # Adjusted mean difference: Polyp - Normal
    effects <- contrast(emm, method = list("P-N" = c(-1, 1))) %>%
      summary(infer = c(TRUE, TRUE), level = 0.95, adjust = "none") %>%
      as.data.frame() %>%
      dplyr::mutate(subgroup = s)
    
    list(model = model, adjusted = adjusted, effects = effects)
  })
  
  names(results) <- subgroup_levels
  
  # Combine adjusted means
  adjusted <- bind_rows(lapply(results, function(z) z$adjusted)) %>%
    dplyr::mutate(subgroup = factor(subgroup, levels = subgroup_levels))
  
  # Combine adjusted mean differences
  effects <- bind_rows(lapply(results, function(z) z$effects)) %>%
    dplyr::mutate(subgroup = factor(subgroup, levels = subgroup_levels))
  
  # Bonferroni correction across subgroups
  n_tests <- length(subgroup_levels)
  
  effects <- effects %>%
    dplyr::mutate(
      p.value.raw = p.value,
      lower.CL.raw = lower.CL,
      upper.CL.raw = upper.CL,
      p.value = p.adjust(p.value.raw, method = "bonferroni", n = n_tests),
      critical_t = qt(1 - 0.05 / (2 * n_tests), df = df),
      lower.CL = estimate - critical_t * SE,
      upper.CL = estimate + critical_t * SE
    )
  
  # Prepare raw observations
  dat.plot <- data %>%
    dplyr::mutate(subgroup = factor(.data[[subgroup]], levels = subgroup_levels))
  
  list(data = dat.plot, adjusted = adjusted, effects = effects, models = lapply(results, function(z) z$model))
}


# Supplementary Figure 1B
res.S1B <- run_subgroup_ancova(
  data = dat.S1BC,
  subgroup = "sex",
  covariates = c("age"),
  use_HC3 = FALSE
)

print(res.S1B$adjusted)
print(res.S1B$effects)

# Supplementary Figure 1C
res.S1C <- run_subgroup_ancova(
  data = dat.S1BC,
  subgroup = "age_group",
  covariates = c("age", "sex"),
  use_HC3 = FALSE
)

print(res.S1C$adjusted)
print(res.S1C$effects)


draw_subgroup_plot <- function(results) {
  
  dat.plot <- results$data
  adjusted <- results$adjusted
  effects <- results$effects
  
  # Tissue colors
  tissue_colors <- c("N" = "#073B70", "P" = "#14552F")
  
  # Horizontal offsets
  raw_offset <- -0.15
  mean_offset <- 0.15
  
  # Sample sizes
  n_group <- dat.plot %>%
    dplyr::count(subgroup, type, x) %>%
    dplyr::mutate(label = paste0("(N = ", n, ")"))
  
  # Determine data range
  y_max <- max(dat.plot$fig1_exp, adjusted$upper.CL, na.rm = TRUE)
  y_min <- min(dat.plot$fig1_exp, adjusted$lower.CL, na.rm = TRUE)
  y_range <- y_max - y_min
  
  # Vertical bracket spacing
  spacing <- y_range * 0.12
  tip <- y_range * 0.025
  
  # Prepare effect size brackets
  brackets <- effects %>%
    dplyr::mutate(
      x1 = 1,
      x2 = 2,
      x_mid = (x1 + x2) / 2,
      y = y_max + spacing,
      p_label = ifelse(p.value < 0.001, "P < 0.001", paste0("P = ", sprintf("%.3f", p.value))),
      label = paste0(sprintf("%.2f (%.2f, %.2f)", estimate, lower.CL, upper.CL), "\n", p_label)
    )
  
  # Draw plot
  final_plot <- ggplot() +
    
    # Raw individual observations
    geom_point(
      data = dat.plot,
      aes(x = x + raw_offset, y = fig1_exp, color = type),
      position = position_jitter(width = 0.09, height = 0, seed = 123),
      size = 2.6, alpha = 0.5
    ) +
    
    # Adjusted mean 95% confidence intervals
    geom_errorbar(
      data = adjusted,
      aes(x = x + mean_offset, ymin = lower.CL, ymax = upper.CL, color = type),
      width = 0.12, linewidth = 1.1
    ) +
    
    # Adjusted means: solid squares
    geom_point(
      data = adjusted,
      aes(x = x + mean_offset, y = emmean, color = type),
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
    
    # Adjusted mean differences and 95% CIs
    geom_text(
      data = brackets,
      aes(x = x_mid, y = y + tip, label = label),
      fontface = "bold", size = 3.8, vjust = 0
    ) +
    
    # Sample sizes
    geom_text(
      data = n_group,
      aes(x = x, y = y_min - y_range * 0.10, label = label),
      size = 3.8
    ) +
    
    facet_wrap(~ subgroup, nrow = 1, strip.position = "bottom") +
    
    scale_color_manual(values = tissue_colors) +
    
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c("Normal", "Polyp"),
      limits = c(0.5, 2.5)
    ) +
    
    scale_y_continuous(
      breaks = pretty(c(y_min, y_max), n = 5),
      expand = expansion(mult = c(0.03, 0.15))
    ) +
    
    labs(
      x = NULL,
      y = expression(paste("Normalized ", italic("OR51E2"), " mRNA level"))
    ) +
    
    theme_classic(base_size = 14) +
    
    theme(
      legend.position = "none",
      axis.text = element_text(color = "black"),
      axis.text.x = element_text(size = 12, margin = margin(t = 5)),
      axis.title.y = element_text(size = 13, margin = margin(r = 12)),
      axis.line = element_line(linewidth = 0.8),
      axis.ticks.x = element_blank(),
      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text = element_text(size = 14, color = "black", margin = margin(t = 8, b = 5)),
      panel.spacing = grid::unit(0.8, "lines"),
      plot.margin = margin(12, 18, 12, 12)
    )
  
  return(final_plot)
}

# Supplementary Figure 1B
plot.S1B <- draw_subgroup_plot(res.S1B)
print(plot.S1B)

ggsave(file.path(dirfig, "fig_S1b.svg"), plot.S1B, width = 6, height = 4.5)

# Supplementary Figure 1C
plot.S1C <- draw_subgroup_plot(res.S1C)
print(plot.S1C)

ggsave(file.path(dirfig, "fig_S1c.svg"), plot.S1C, width = 6, height = 4.5)

# Sex interaction
model_sex <- lm(fig1_exp ~ type + age + sex, data = dat.S1BC)
model_sex_int <- lm(fig1_exp ~ type * sex + age, data = dat.S1BC)

anova(model_sex, model_sex_int)

# Age group interaction
model_age <- lm(fig1_exp ~ type + age_group + age + sex, data = dat.S1BC)
model_age_int <- lm(fig1_exp ~ type * age_group + age + sex, data = dat.S1BC)

anova(model_age, model_age_int)
