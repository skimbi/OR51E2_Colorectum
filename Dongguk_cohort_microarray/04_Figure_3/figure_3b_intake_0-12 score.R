colnames(df.p)

table(df.p$highrisk)

dim(df.p)
table(df.p$location)
summary(df.p$mrna)

table(df.p$diet_fiber_all < 7)
table(df.p$sup_calcium)

# Dietary calcium
df.p$milkfreq[df.p$milkfreq == 88] <- 0
df.p$yogurtfreq[df.p$yogurtfreq == 88] <- 0
df.p$butterfreq[df.p$butterfreq == 88] <- 0
df.p$cheesefreq[df.p$cheesefreq == 88] <- 0

df.p <- mutate(df.p, diet_cal_all = milkfreq+yogurtfreq+butterfreq+cheesefreq)
table(df.p$diet_cal_all)
summary(df.p$diet_cal_all)

df.plot <- as.data.frame(table(type = df.p$highrisk, cal_food = df.p$diet_cal_all))

# distribution
ggplot(df.plot, aes(x = cal_food, y = Freq)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  #geom_text(aes(label = Freq), position = position_dodge(width = 0.8), vjust = -0.5, size = 3.5) +
  #scale_fill_manual(values = c("0" = "#6798B5", "1" = "#CE8B7B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Dietary calcium", y = "Count", fill = "type") +
  theme_classic()

### Data preparation
cutoff <- median(df.p$diet_cal_all, na.rm = TRUE)

df <- df.p %>%
  mutate(
    id = factor(id),
    location = factor(location, levels = c("m4", "m3", "m2", "m1")),
    location_score = as.numeric(location) - 1,
    intake = factor(ifelse(diet_cal_all < cutoff, "Low", "High"), levels = c("Low", "High"))
  ) %>%
  filter(!is.na(mrna), !is.na(diet_cal_all), !is.na(location), !is.na(id)) %>%
  group_by(id) %>%
  filter(n() == 4, n_distinct(location) == 4) %>%
  ungroup()

### Interaction test: numeric dietary score
fit.numeric <- lmer(mrna ~ location_score * diet_cal_all + (1 | id), data = df)
p.numeric <- coef(summary(fit.numeric))["location_score:diet_cal_all", "Pr(>|t|)"]

### Interaction coefficient and 95% CI
stat <- coef(summary(fit.numeric))["location_score:diet_cal_all", ]

beta <- stat["Estimate"]
se <- stat["Std. Error"]
df.res <- stat["df"]
p.numeric <- stat["Pr(>|t|)"]

lower <- beta - qt(0.975, df = df.res) * se
upper <- beta + qt(0.975, df = df.res) * se

### Formatted results
sprintf("%.3f (%.3f, %.3f)", beta, lower, upper)
p.numeric

### Interaction test: median-based dietary score
fit.median <- lmer(mrna ~ location_score * intake + (1 | id), data = df)
p.median <- coef(summary(fit.median))["location_score:intakeHigh", "Pr(>|t|)"]

### Interaction coefficient and 95% CI
stat <- coef(summary(fit.median))["location_score:intakeHigh", ]

beta <- stat["Estimate"]
se <- stat["Std. Error"]
df.res <- stat["df"]
p.median <- stat["Pr(>|t|)"]

lower <- beta - qt(0.975, df = df.res) * se
upper <- beta + qt(0.975, df = df.res) * se

### Formatted results
sprintf("%.3f (%.3f, %.3f)", beta, lower, upper)
p.median

### Estimated marginal means for visualization
fit.plot <- lmer(mrna ~ location * intake + (1 | id), data = df)

df.plot <- as.data.frame(emmeans(fit.plot, ~ location * intake, lmer.df = "satterthwaite"))

### P for trend within each intake group
fit.low <- lmer(mrna ~ location_score + (1 | id), data = filter(df, intake == "Low"))
fit.high <- lmer(mrna ~ location_score + (1 | id), data = filter(df, intake == "High"))

p.low <- coef(summary(fit.low))["location_score", "Pr(>|t|)"]
p.high <- coef(summary(fit.high))["location_score", "Pr(>|t|)"]

p.low
p.high

### Visualization
pd <- position_dodge(width = 0.15)

p <- ggplot(df.plot, aes(x = location, y = emmean, color = intake, group = intake)) +
  geom_line(position = pd, linewidth = 0.85) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), position = pd, width = 0.08, linewidth = 0.55) +
  geom_point(position = pd, size = 2.4) +
  scale_color_manual(values = c("Low" = "#285B87", "High" = "#B76B25")) +
  labs(
    title = "Dietary calcium score",
    subtitle = paste0(
      "P for interaction (numeric) = ", signif(p.numeric, 3),
      "\nP for interaction (median-based) = ", signif(p.median, 3),
      "\nP for trend (Low) = ", signif(p.low, 3),
      "\nP for trend (High) = ", signif(p.high, 3)
    ),
    x = NULL,
    y = expression("Normalized " * italic(OR51E2) * " mRNA level"),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.subtitle = element_text(size = 10)
  )

p
ggsave(file.path(dirfig, "fig_2b.svg"), p, width = 6, height = 4)



# Supplemental calcium
df.plot <- as.data.frame(table(type = df.p$highrisk, cal_food = df.p$sup_calcium))

# distribution
ggplot(df.plot, aes(x = cal_food, y = Freq)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  #geom_text(aes(label = Freq), position = position_dodge(width = 0.8), vjust = -0.5, size = 3.5) +
  #scale_fill_manual(values = c("0" = "#6798B5", "1" = "#CE8B7B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Supplemental calcium", y = "Count", fill = "type") +
  theme_classic()

### Data preparation
cutoff <- 2

df <- df.p %>%
  mutate(sup_calcium = as.numeric(sup_calcium)) %>%
  mutate(
    id = factor(id),
    location = factor(location, levels = c("m4", "m3", "m2", "m1")),
    location_score = as.numeric(location) - 1,
    intake = factor(ifelse(sup_calcium < cutoff, "Low", "High"), levels = c("Low", "High"))
  ) %>%
  filter(!is.na(mrna), !is.na(sup_calcium), !is.na(location), !is.na(id)) %>%
  group_by(id) %>%
  filter(n() == 4, n_distinct(location) == 4) %>%
  ungroup()


### Interaction test: numeric dietary score
fit.numeric <- lmer(mrna ~ location_score * sup_calcium + (1 | id), data = df)
p.numeric <- coef(summary(fit.numeric))["location_score:sup_calcium", "Pr(>|t|)"]

### Interaction test: median-based dietary score
fit.median <- lmer(mrna ~ location_score * intake + (1 | id), data = df)
p.median <- coef(summary(fit.median))["location_score:intakeHigh", "Pr(>|t|)"]

### Interaction coefficient and 95% CI
stat <- coef(summary(fit.median))["location_score:intakeHigh", ]

beta <- stat["Estimate"]
se <- stat["Std. Error"]
df.res <- stat["df"]
p.median <- stat["Pr(>|t|)"]

lower <- beta - qt(0.975, df = df.res) * se
upper <- beta + qt(0.975, df = df.res) * se

### Formatted results
sprintf("%.3f (%.3f, %.3f)", beta, lower, upper)
p.median

### Estimated marginal means for visualization
fit.plot <- lmer(mrna ~ location * intake + (1 | id), data = df)

df.plot <- as.data.frame(emmeans(fit.plot, ~ location * intake, lmer.df = "satterthwaite"))

### P for trend within each intake group
fit.low <- lmer(mrna ~ location_score + (1 | id), data = filter(df, intake == "Low"))
fit.high <- lmer(mrna ~ location_score + (1 | id), data = filter(df, intake == "High"))

p.low <- coef(summary(fit.low))["location_score", "Pr(>|t|)"]
p.high <- coef(summary(fit.high))["location_score", "Pr(>|t|)"]

p.low
p.high

### Visualization
pd <- position_dodge(width = 0.15)

p <- ggplot(df.plot, aes(x = location, y = emmean, color = intake, group = intake)) +
  geom_line(position = pd, linewidth = 0.85) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), position = pd, width = 0.08, linewidth = 0.55) +
  geom_point(position = pd, size = 2.4) +
  scale_color_manual(values = c("Low" = "#285B87", "High" = "#B76B25")) +
  labs(
    title = "Supplemental calcium score",
    subtitle = paste0(
      "P for interaction (numeric) = ", signif(p.numeric, 3),
      "\nP for interaction (median-based) = ", signif(p.median, 3),
      "\nP for trend (Low) = ", signif(p.low, 3),
      "\nP for trend (High) = ", signif(p.high, 3)
    ),
    x = NULL,
    y = expression("Normalized " * italic(OR51E2) * " mRNA level"),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.subtitle = element_text(size = 10)
  )

p

ggsave(file.path(dirfig, "fig_2b_supp.svg"), p, width = 6, height = 4)






table(df.p$ricetype, df.p$rice_new)
table(df.p$nut_freq)

# Dietary fiber
df.p$ricetype[df.p$ricetype == 88] <- 0
df.p$fruitfreq[df.p$fruitfreq == 88] <- 0
df.p$vegefreq[df.p$vegefreq == 88] <- 0
df.p$nut_freq[df.p$nut_freq == 88] <- 0

df.p <- mutate(df.p, diet_fiber_all = ricetype+fruitfreq+vegefreq+nut_freq)
table(df.p$diet_fiber_all)
summary(df.p$diet_fiber_all)

df.plot <- as.data.frame(table(type = df.p$highrisk, cal_food = df.p$diet_fiber_all))

# distribution
ggplot(df.plot, aes(x = cal_food, y = Freq)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  #geom_text(aes(label = Freq), position = position_dodge(width = 0.8), vjust = -0.5, size = 3.5) +
  #scale_fill_manual(values = c("0" = "#6798B5", "1" = "#CE8B7B")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Dietary fiber", y = "Count", fill = "type") +
  theme_classic()

### Data preparation
cutoff <- median(df.p$diet_fiber_all, na.rm = TRUE)

df <- df.p %>%
  mutate(
    id = factor(id),
    location = factor(location, levels = c("m4", "m3", "m2", "m1")),
    location_score = as.numeric(location) - 1,
    intake = factor(ifelse(diet_fiber_all < cutoff, "Low", "High"), levels = c("Low", "High"))
  ) %>%
  filter(!is.na(mrna), !is.na(diet_fiber_all), !is.na(location), !is.na(id)) %>%
  group_by(id) %>%
  filter(n() == 4, n_distinct(location) == 4) %>%
  ungroup()

### Interaction test: numeric dietary score
fit.numeric <- lmer(mrna ~ location_score * diet_fiber_all + (1 | id), data = df)
p.numeric <- coef(summary(fit.numeric))["location_score:diet_fiber_all", "Pr(>|t|)"]

### Interaction coefficient and 95% CI
stat <- coef(summary(fit.numeric))["location_score:diet_fiber_all", ]

beta <- stat["Estimate"]
se <- stat["Std. Error"]
df.res <- stat["df"]
p.numeric <- stat["Pr(>|t|)"]

lower <- beta - qt(0.975, df = df.res) * se
upper <- beta + qt(0.975, df = df.res) * se

### Formatted results
sprintf("%.3f (%.3f, %.3f)", beta, lower, upper)
p.numeric

### Interaction test: median-based dietary score
fit.median <- lmer(mrna ~ location_score * intake + (1 | id), data = df)
p.median <- coef(summary(fit.median))["location_score:intakeHigh", "Pr(>|t|)"]

### Interaction coefficient and 95% CI
stat <- coef(summary(fit.median))["location_score:intakeHigh", ]

beta <- stat["Estimate"]
se <- stat["Std. Error"]
df.res <- stat["df"]
p.median <- stat["Pr(>|t|)"]

lower <- beta - qt(0.975, df = df.res) * se
upper <- beta + qt(0.975, df = df.res) * se

### Formatted results
sprintf("%.3f (%.3f, %.3f)", beta, lower, upper)
p.median

### Estimated marginal means for visualization
fit.plot <- lmer(mrna ~ location * intake + (1 | id), data = df)

df.plot <- as.data.frame(emmeans(fit.plot, ~ location * intake, lmer.df = "satterthwaite"))

### P for trend within each intake group
fit.low <- lmer(mrna ~ location_score + (1 | id), data = filter(df, intake == "Low"))
fit.high <- lmer(mrna ~ location_score + (1 | id), data = filter(df, intake == "High"))

p.low <- coef(summary(fit.low))["location_score", "Pr(>|t|)"]
p.high <- coef(summary(fit.high))["location_score", "Pr(>|t|)"]

p.low
p.high

### Visualization
pd <- position_dodge(width = 0.15)

p <- ggplot(df.plot, aes(x = location, y = emmean, color = intake, group = intake)) +
  geom_line(position = pd, linewidth = 0.85) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), position = pd, width = 0.08, linewidth = 0.55) +
  geom_point(position = pd, size = 2.4) +
  scale_color_manual(values = c("Low" = "#285B87", "High" = "#B76B25")) +
  labs(
    title = "Dietary fiber score",
    subtitle = paste0(
      "P for interaction (numeric) = ", signif(p.numeric, 3),
      "\nP for interaction (median-based) = ", signif(p.median, 3),
      "\nP for trend (Low) = ", signif(p.low, 3),
      "\nP for trend (High) = ", signif(p.high, 3)
    ),
    x = NULL,
    y = expression("Normalized " * italic(OR51E2) * " mRNA level"),
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "bottom",
    plot.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    plot.subtitle = element_text(size = 10)
  )

p

ggsave(file.path(dirfig, "fig_2b_fiber.svg"), p, width = 6, height = 4)
