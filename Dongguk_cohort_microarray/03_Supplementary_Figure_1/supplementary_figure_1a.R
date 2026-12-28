# Check anatomical location
table(df.np$plocation, useNA = "ifany")
colnames(df.np)
table(df.np$type)

site_levels <- c("Proximal", "Distal", "Rectal")

normal_cols <- c(
  Proximal = "proxM",
  Distal = "disM",
  Rectal = "RM"
)
lapply(df.np[, c("proxM", "disM", "RM", "anypm")], function(x) {
  unique(x[!is.na(x) & is.na(suppressWarnings(as.numeric(as.character(x))))])
})

# Convert expression variables to numeric
df.np.tmp <- df.np

df.np.tmp$disM[df.np.tmp$disM == "."] <- 0
df.np.tmp$RM[df.np.tmp$RM == "."] <- 0
df.np.tmp <- df.np.tmp %>%
  mutate(across(all_of(c("proxM", "disM", "RM", "anypm")), ~ as.numeric(as.character(.x))))

df.np.tmp$disM <- as.numeric(df.np.tmp$disM)
df.np.tmp$RM <- as.numeric(df.np.tmp$RM)

sapply(df.np.tmp[, c("proxM", "disM", "RM", "anypm")], class)

# Prepare location-specific expression data
dat.S1A <- bind_rows(lapply(site_levels, function(s) {
  df.np.tmp %>%
    dplyr::filter(type == "N" | (type == "P" & plocation == tolower(s))) %>%
    dplyr::mutate(
      site = s,
      fig1_exp = ifelse(type == "P", anypm, .data[[normal_cols[[s]]]])
    )
})) %>%
  dplyr::mutate(
    site = factor(site, levels = site_levels),
    type = factor(type, levels = c("N", "P")),
    sex = factor(sex),
    x = as.numeric(type)
  ) %>%
  filter(is.finite(fig1_exp), is.finite(age), !is.na(sex))

table(dat.S1A$site, dat.S1A$type)

# Settings
test_sites <- c("Proximal", "Distal")
use_HC3 <- FALSE

# Location-specific ANCOVA
results <- lapply(test_sites, function(s) {
  
  dat <- dat.S1A %>% filter(site == s) %>% droplevels()
  
  # Age- and sex-adjusted ANCOVA
  model <- lm(fig1_exp ~ type + age + sex, data = dat)
  
  # Estimated marginal means
  if (use_HC3) {
    V_HC3 <- sandwich::vcovHC(model, type = "HC3")
    emm <- emmeans(model, ~ type, weights = "equal", vcov. = V_HC3)
  } else {
    emm <- emmeans(model, ~ type, weights = "equal")
  }
  
  # Adjusted means and 95% CIs
  adjusted <- as.data.frame(confint(emm, level = 0.95)) %>%
    mutate(site = s, x = match(type, c("N", "P")))
  
  # Adjusted mean difference: Polyp - Normal
  effects <- contrast(emm, method = list("P-N" = c(-1, 1))) %>%
    summary(infer = c(TRUE, TRUE), level = 0.95, adjust = "none") %>%
    as.data.frame() %>%
    mutate(site = s)
  
  list(model = model, adjusted = adjusted, effects = effects)
})

names(results) <- test_sites

# Combine adjusted means
adjusted <- bind_rows(lapply(results, function(z) z$adjusted)) %>%
  mutate(site = factor(site, levels = site_levels))

# Combine adjusted mean differences
effects <- bind_rows(lapply(results, function(z) z$effects)) %>%
  mutate(site = factor(site, levels = site_levels))

# Bonferroni correction across anatomical locations
n_tests <- length(test_sites)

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

print(adjusted)
print(effects)

# Tissue colors
tissue_colors <- c(
  "N" = "#073B70",
  "P" = "#14552F"
)

# Horizontal offsets
raw_offset <- -0.15
mean_offset <- 0.15

# Sample sizes
n_group <- dat.S1A %>%
  dplyr::count(site, type, x) %>%
  mutate(label = paste0("(N = ", n, ")"))

# Determine data range
y_max <- max(dat.S1A$fig1_exp, adjusted$upper.CL, na.rm = TRUE)
y_min <- min(dat.S1A$fig1_exp, adjusted$lower.CL, na.rm = TRUE)
y_range <- y_max - y_min

# Vertical bracket spacing
spacing <- y_range * 0.12
tip <- y_range * 0.035

# Prepare effect size brackets
brackets <- effects %>%
  mutate(
    x1 = 1,
    x2 = 2,
    x_mid = (x1 + x2) / 2,
    y = y_max + spacing,
    p_label = ifelse(p.value < 0.001, "P < 0.001", paste0("P = ", sprintf("%.3f", p.value))),
    label = paste0(sprintf("%.2f (%.2f, %.2f)", estimate, lower.CL, upper.CL), "\n", p_label)
  )

# Rectal subgroup annotation
rectal_label <- data.frame(
  site = factor("Rectal", levels = site_levels),
  x = 1.5,
  y = y_max + spacing,
  label = "Not tested"
)

final_plot <- ggplot() +
  
  # Raw individual observations
  geom_point(
    data = dat.S1A,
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
  
  # Rectal subgroup annotation
  geom_text(
    data = rectal_label,
    aes(x = x, y = y, label = label),
    size = 3.8, color = "grey40"
  ) +
  
  facet_wrap(~ site, nrow = 1, strip.position = "bottom") +
  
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

print(final_plot)

ggsave(file.path(dirfig, "fig_S1a.svg"), final_plot, width = 9, height = 4.5)
