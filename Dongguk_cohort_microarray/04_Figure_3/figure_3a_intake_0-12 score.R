# Check original variable formats
table(df.np$sex, useNA = "ifany")
summary(df.npc$milkfreq)

# Dietary calcium
df.npc$milkfreq[df.npc$milkfreq == 88] <- 0
df.npc$yogurtfreq[df.npc$yogurtfreq == 88] <- 0
df.npc$butterfreq[df.npc$butterfreq == 88] <- 0
df.npc$cheesefreq[df.npc$cheesefreq == 88] <- 0

df.npc <- mutate(df.npc, diet_cal_all = milkfreq+yogurtfreq+butterfreq+cheesefreq)
table(df.npc$diet_cal_all)
summary(df.npc$diet_cal_all)

# Dietary fiber
df.npc$ricetype[df.npc$ricetype == 88] <- 0
df.npc$fruitfreq[df.npc$fruitfreq == 88] <- 0
df.npc$vegefreq[df.npc$vegefreq == 88] <- 0
df.npc$nut_freq[df.npc$nut_freq == 88] <- 0

df.npc <- mutate(df.npc, diet_fiber_all = ricetype+fruitfreq+vegefreq+nut_freq)
table(df.npc$diet_fiber_all)
summary(df.npc$diet_fiber_all)
table(df.npc$type)

df.nplot <- as.data.frame(table(type = df.npc$type, cal_food = df.npc$diet_fiber_all))

# distribution
ggplot(df.nplot, aes(x = cal_food, y = Freq, fill = type)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(aes(label = Freq), position = position_dodge(width = 0.8), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("N" = "#6798B5", "P" = "#CE8B7B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Dietary fiber", y = "Count", fill = "type") +
  theme_classic()

# Prepare data
df.npc$type <- as.character(df.npc$type.x)
dat.2A <- df.npc %>%
  dplyr::filter(type %in% c("N", "P"), is.finite(fig1_exp))

cutoff <- median(dat.2A$diet_fiber_all, na.rm = TRUE)

dat.2A <- dat.2A %>%
  dplyr::mutate(type = factor(type, levels = c("N", "P")))%>%
  dplyr::mutate(
    type = factor(type, levels = c("N", "P")),
    fig1_exp = as.numeric(as.character(fig1_exp)),
    age = as.numeric(as.character(age)),
    #intake = factor(ifelse(diet_cal_all < cutoff, "Low", "High"), levels = c("Low", "High")),
    #intake = factor(ifelse(sup_calcium < 1, "Low", "High"), levels = c("Low", "High")),
    intake = factor(ifelse(diet_fiber_all < cutoff, "Low", "High"), levels = c("Low", "High")),
    sex = factor(sex),
    x = as.numeric(type)
  )

# Check sample sizes
table(dat.2A$sex, dat.2A$type)
table(dat.2A$intake, dat.2A$type)

run_subgroup_ancova <- function(data, subgroup, covariates, use_HC3 = FALSE) {
  
  # Interaction model
  model_formula <- reformulate(c(paste0("type * ", subgroup), covariates), response = "fig1_exp")
  model <- lm(model_formula, data = data)
  
  # Estimated marginal means
  emm_formula <- as.formula(paste("~ type |", subgroup))
  
  if (use_HC3) {
    V <- sandwich::vcovHC(model, type = "HC3")
    emm <- emmeans(model, emm_formula, weights = "equal", vcov. = V)
  } else {
    V <- vcov(model)
    emm <- emmeans(model, emm_formula, weights = "equal")
  }
  
  # Adjusted means and 95% CIs
  adjusted <- as.data.frame(confint(emm, level = 0.95)) %>%
    dplyr::mutate(subgroup = .data[[subgroup]], x = match(type, c("N", "P")))
  
  # Subgroup-specific effects: Polyp - Normal
  con <- contrast(emm, method = list("P-N" = c(-1, 1)))
  
  effects <- as.data.frame(summary(con, infer = c(TRUE, TRUE), level = 0.95, adjust = "none")) %>%
    dplyr::mutate(
      subgroup = .data[[subgroup]],
      p.value.raw = p.value,
      lower.CL.raw = lower.CL,
      upper.CL.raw = upper.CL
    )
  
  # Bonferroni correction across subgroups
  n_tests <- nrow(effects)
  
  effects <- effects %>%
    dplyr::mutate(
      p.value = p.adjust(p.value.raw, method = "bonferroni"),
      critical_t = qt(1 - 0.05 / (2 * n_tests), df = df),
      lower.CL = estimate - critical_t * SE,
      upper.CL = estimate + critical_t * SE
    )
  
  # P for interaction: difference in subgroup-specific effects
  interaction <- as.data.frame(summary(
    contrast(con, method = list("High-Low" = c(-1, 1)), by = NULL),
    infer = c(TRUE, TRUE), adjust = "none"
  ))
  
  # Prepare raw observations
  dat.plot <- data %>%
    dplyr::mutate(subgroup = .data[[subgroup]])
  
  list(data = dat.plot, adjusted = adjusted, effects = effects,
       model = model, interaction = interaction)
}


# Dietary calcium
res.2A <- run_subgroup_ancova(
  data = dat.2A,
  subgroup = "intake",
  covariates = c("age", "sex"),
  use_HC3 = FALSE
)

print(res.2A$adjusted)
print(res.2A$effects)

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
plot.2A <- draw_subgroup_plot(res.2A)

res.2A$effects
res.2A$interaction
p.interaction <- res.2A$interaction$p.value

# Final plot
plot.2A <- draw_subgroup_plot(res.2A) +
  labs(title = paste0("P for interaction = ", signif(p.interaction, 3))) +
  theme(plot.title = element_text(size = 12, hjust = 0.5))

print(plot.2A)

### Prepare data
pal <- c("Low" = "#285B87", "High" = "#B76B25")

df.plot <- res.2A$adjusted %>%
  mutate(
    subgroup = factor(subgroup, levels = c("Low", "High")),
    x = match(type, c("N", "P")) + ifelse(subgroup == "Low", -0.035, 0.035),
    panel = "Dietary fiber intake"
  )

### P-values
format_p <- function(p) {
  ifelse(p < 0.001, "< 0.001", paste0("= ", sprintf("%.3f", p)))
}

p.interaction <- res.2A$interaction$p.value

### Position of P-value labels
y_range <- diff(range(c(df.plot$lower.CL, df.plot$upper.CL)))
y_top <- max(df.plot$upper.CL)
y_polyp <- mean(df.plot$emmean[df.plot$type == "P"])

df.pval <- res.2A$effects %>%
  mutate(
    subgroup = factor(subgroup, levels = c("Low", "High")),
    label = format_p(p.value),
    x = 2.14,
    y = y_polyp + ifelse(subgroup == "Low", 0.045, -0.055) * y_range
  )

### Sample sizes
n_group <- table(model.frame(res.2A$model)$intake)

legend.labels <- c(
  "Low" = paste0("Low intake (N = ", n_group["Low"], ")"),
  "High" = paste0("High intake (N = ", n_group["High"], ")")
)

### Visualization
plot.2A.line <- ggplot(df.plot, aes(x = x, y = emmean, color = subgroup, group = subgroup)) +
  geom_line(linewidth = 0.9) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.04, linewidth = 0.7) +
  geom_point(size = 3) +
  annotate("text", x = 1.5, y = y_top + y_range * 0.10,
           label = paste("P for interaction", format_p(p.interaction)), size = 4.2) +
  annotate("text", x = 2.14, y = y_polyp + y_range * 0.15,
           label = "P for N vs. P", hjust = 0, size = 3.7) +
  geom_text(data = df.pval, aes(x = x, y = y, label = label, color = subgroup),
            inherit.aes = FALSE, hjust = 0, size = 3.7, show.legend = FALSE) +
  scale_color_manual(values = pal, labels = legend.labels) +
  scale_x_continuous(breaks = c(1, 2), labels = c("Normal", "Polyp"),
                     limits = c(0.65, 2.75), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
  facet_wrap(~ panel) +
  labs(x = NULL, y = expression("Normalized " * italic(OR51E2) * " mRNA level"), color = NULL) +
  guides(color = guide_legend(ncol = 1)) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 12),
    legend.key.height = grid::unit(0.6, "cm"),
    axis.text = element_text(color = "black"),
    axis.title.y = element_text(size = 13, margin = margin(r = 8)),
    axis.line = element_line(linewidth = 0.8),
    strip.background = element_rect(fill = "#E5E5E5", color = NA),
    strip.text = element_text(size = 14, color = "black"),
    plot.margin = margin(8, 12, 8, 8)
  )

print(plot.2A.line)

ggsave(file.path(dirfig, "fig_2a_fib.svg"), plot.2A.line, width = 6, height = 4.5)






### P for interaction: median-based score
fit.interaction.median <- lm(fig1_exp ~ type * intake + age + sex, data = dat.2A)
p.median <- coef(summary(fit.interaction.median))["typeP:intakeHigh", "Pr(>|t|)"]
p.median

# Sex interaction
model_sex <- lm(fig1_exp ~ type + age + sex, data = dat.S1BC)
model_sex_int <- lm(fig1_exp ~ type * sex + age, data = dat.S1BC)

anova(model_sex, model_sex_int)

# Age group interaction
model_age <- lm(fig1_exp ~ type + age_group + age + sex, data = dat.S1BC)
model_age_int <- lm(fig1_exp ~ type * age_group + age + sex, data = dat.S1BC)

anova(model_age, model_age_int)







### Numeric variables
# Dietary calcium
### Data preparation
df <- df.npc %>%
  mutate(
    type = factor(type.x, levels = c("N", "P")),
    fig1_exp = as.numeric(as.character(fig1_exp)),
    age = as.numeric(as.character(age)),
    sex = factor(sex)
  ) %>%
  filter(
    is.finite(fig1_exp),
    is.finite(diet_cal_all),
    is.finite(age),
    !is.na(type),
    !is.na(sex)
  ) %>%
  droplevels()

### Check sample sizes
table(df$type)

### Interaction test: numeric dietary score
fit.numeric <- lm(
  fig1_exp ~ type * diet_cal_all + age + sex,
  data = df
)

### Interaction coefficient and 95% CI
stat <- coef(summary(fit.numeric))["typeP:diet_cal_all", ]

beta <- stat["Estimate"]
se <- stat["Std. Error"]
df.res <- df.residual(fit.numeric)
p.numeric <- stat["Pr(>|t|)"]

lower <- beta - qt(0.975, df = df.res) * se
upper <- beta + qt(0.975, df = df.res) * se

### Formatted results
sprintf("%.4f (%.4f, %.4f)", beta, lower, upper)
p.numeric


# Dietary fiber
df.npc <- df.npc %>%
  mutate(diet_fiber_all = ricetype + fruitfreq + vegefreq + nut_freq)

table(df.npc$diet_fiber_all)
summary(df.npc$diet_fiber_all)

### Data preparation
df <- df.npc %>%
  mutate(
    type = factor(type.x, levels = c("N", "P")),
    fig1_exp = as.numeric(as.character(fig1_exp)),
    age = as.numeric(as.character(age)),
    sex = factor(sex)
  ) %>%
  filter(
    is.finite(fig1_exp),
    is.finite(diet_fiber_all),
    is.finite(age),
    !is.na(type),
    !is.na(sex)
  ) %>%
  droplevels()

### Check sample sizes
table(df$type)

### Interaction test: numeric dietary score
fit.numeric <- lm(
  fig1_exp ~ type * diet_fiber_all + age + sex,
  data = df
)

### Interaction coefficient and 95% CI
stat <- coef(summary(fit.numeric))["typeP:diet_fiber_all", ]

beta <- stat["Estimate"]
se <- stat["Std. Error"]
df.res <- df.residual(fit.numeric)
p.numeric <- stat["Pr(>|t|)"]

lower <- beta - qt(0.975, df = df.res) * se
upper <- beta + qt(0.975, df = df.res) * se

### Formatted results
sprintf("%.4f (%.4f, %.4f)", beta, lower, upper)
p.numeric
