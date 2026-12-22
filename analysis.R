# Kinase Inhibitor PMC Portfolio — beginner-friendly R analysis
# All data are synthetic and created for education only.
# Run from the project folder in RStudio (Session > Set Working Directory > To Project Directory).

# Install packages once if needed:
# install.packages(c("ggplot2", "dplyr", "cowplot", "ggpubr", "rmarkdown"))
library(ggplot2)
library(dplyr)

# 1. Import and inspect
kinase_library <- read.csv("data/synthetic_kinase_pmc_library.csv")
head(kinase_library)
dim(kinase_library)
str(kinase_library)

# 2. Quality checks
sum(duplicated(kinase_library$Compound_ID))
colSums(is.na(kinase_library))
summary(kinase_library)

# 3. Classify potency. These thresholds are educational, not validated hit criteria.
kinase_library <- kinase_library %>%
  mutate(Potency_Class = case_when(
    is.na(IC50_nM) ~ "Not measured",
    IC50_nM < 50 ~ "Potent (<50 nM)",
    IC50_nM < 500 ~ "Moderate (50 to <500 nM)",
    TRUE ~ "Weak (>=500 nM)"
  ))
kinase_library$Potency_Class <- factor(
  kinase_library$Potency_Class,
  levels = c("Potent (<50 nM)", "Moderate (50 to <500 nM)",
             "Weak (>=500 nM)", "Not measured")
)

# 4. Explore IC50 on a log10 scale (only positive measured values)
p1 <- ggplot(filter(kinase_library, !is.na(IC50_nM), IC50_nM > 0),
             aes(x = IC50_nM)) +
  geom_histogram(bins = 35, fill = "#3975A6", color = "white") +
  scale_x_log10() +
  labs(title = "Kinase inhibitor potency distribution",
       x = "IC50 (nM, log10 scale)", y = "Number of compounds") +
  theme_minimal(base_size = 12)
print(p1)
ggsave("figures/01_potency_histogram.png", p1, width = 8, height = 5, dpi = 300)

# 5. Compare potency classes across PMC libraries
p2 <- ggplot(kinase_library, aes(x = Potency_Class)) +
  geom_bar(fill = "#448F80") +
  facet_wrap(~ PMC_Library, ncol = 2) +
  coord_flip() +
  labs(title = "Potency classes by PMC library", x = "Potency class", y = "Count") +
  theme_minimal(base_size = 11) 
 print(p2)
ggsave("figures/02_library_potency_classes.png", p2, width = 11, height = 7, dpi = 300)

# 6. Look for potency / solubility tradeoffs
p3 <- ggplot(filter(kinase_library, !is.na(IC50_nM), !is.na(Solubility_uM),
             IC50_nM > 0,
             Solubility_uM > 0),
             aes(x = IC50_nM, y = Solubility_uM, color = PMC_Library)) +
  geom_point(alpha = 0.65) +
  scale_x_log10() +
  scale_y_log10() +
  labs(title = "Potency versus aqueous solubility",
       x = "IC50 (nM, log10 scale)", y = "Solubility (uM, log10 scale)") +
  theme_minimal(base_size = 12)
print(p3)
ggsave("figures/03_potency_solubility.png", p3, width = 8, height = 5, dpi = 300)

# 7. Educational hit-filter rule: simple multi-parameter prioritization
# Missing values do not pass these filters. Cutoffs are illustrative only.
prioritized_hits <- kinase_library %>%
  filter(!is.na(IC50_nM), !is.na(Solubility_uM), !is.na(LogD),
         IC50_nM < 100, Solubility_uM >= 10,
         LogD >= 1, LogD <= 3.5, TPSA_A2 <= 100, MW_g_mol <= 500) %>%
  arrange(IC50_nM) %>%
  select(Compound_ID, PMC_Library, IC50_nM, Solubility_uM,
         LogD, TPSA_A2, MW_g_mol, Potency_Class)
head(prioritized_hits, 10)
write.csv(prioritized_hits, "results/prioritized_hits.csv", row.names = FALSE)

# 8. Library summary: report denominators explicitly
library_summary <- kinase_library %>%
  group_by(PMC_Library) %>%
  summarise(Total_Compounds = n(),
            Measured_IC50 = sum(!is.na(IC50_nM)),
            Potent_Compounds = sum(IC50_nM < 50, na.rm = TRUE),
            Prioritized_Hits = sum(Compound_ID %in% prioritized_hits$Compound_ID),
            .groups = "drop") %>%
  mutate(
    Potent_Rate_Percent = round(100 * Potent_Compounds / Measured_IC50, 1),
    Hit_Rate_Percent = round(100 * Prioritized_Hits / Total_Compounds, 1)
  )
print(library_summary)
write.csv(library_summary, "results/library_summary.csv", row.names = FALSE)

# 9. Optional: combine plots (install these packages first)
if (requireNamespace("cowplot", quietly = TRUE)) {
  combined <- cowplot::plot_grid(p1, p3, labels = c("A", "B"), ncol = 2)
  ggsave("figures/04_combined_plots.png", combined, width = 13, height = 5, dpi = 300)
}
# Alternative after installing ggpubr:
# ggpubr::ggarrange(p1, p3, labels = c("A", "B"), ncol = 2)

# Later exercises: cut() for property bins, facet_grid() for two-way comparisons,
# and sensitivity analysis to see how hit counts change with different cutoffs.

# 10. Descriptive statistics of IC50 by PMC library

potency_stats <- kinase_library %>%
  group_by(PMC_Library) %>%
  summarise(
    Sample_Size = sum(!is.na(IC50_nM)),
    Mean_IC50 = mean(IC50_nM, na.rm = TRUE),
    Median_IC50 = median(IC50_nM, na.rm = TRUE),
    SD_IC50 = sd(IC50_nM, na.rm = TRUE),
    Q1 = quantile(IC50_nM, 0.25, na.rm = TRUE),
    Q3 = quantile(IC50_nM, 0.75, na.rm = TRUE),
    IQR_IC50 = IQR(IC50_nM, na.rm = TRUE),
    .groups = "drop"
  )

print(potency_stats)

write.csv(potency_stats, "results/potency_statistics.csv",
          row.names = FALSE)

# 11. Compare IC50 distributions across PMC libraries

p4 <- ggplot(
  filter(kinase_library, !is.na(IC50_nM), IC50_nM > 0),
  aes(x = PMC_Library, y = IC50_nM, fill = PMC_Library)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  scale_y_log10() +
  labs(
    title = "IC50 distributions across PMC libraries",
    x = "PMC library",
    y = "IC50 (nM, log10 scale)"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none")

print(p4)

ggsave("figures/05_library_potency_boxplot.png",
       p4, width = 9, height = 6, dpi = 300)

# 12. Calculate 95% confidence intervals for hit rates

hit_ci <- library_summary %>%
  rowwise() %>%
  mutate(
    Lower_CI = prop.test(
      Prioritized_Hits, Total_Compounds,
      conf.level = 0.95, correct = FALSE
    )$conf.int[1] * 100,
    
    Upper_CI = prop.test(
      Prioritized_Hits, Total_Compounds,
      conf.level = 0.95, correct = FALSE
    )$conf.int[2] * 100
  ) %>%
  ungroup() %>%
  select(PMC_Library, Total_Compounds,
         Prioritized_Hits, Hit_Rate_Percent,
         Lower_CI, Upper_CI)

print(hit_ci)

write.csv(hit_ci, "results/hit_rate_confidence_intervals.csv",
          row.names = FALSE)

# 13. Visualize hit rates with 95% confidence intervals

p5 <- ggplot(hit_ci,
             aes(x = PMC_Library, y = Hit_Rate_Percent)) +
  geom_point(size = 3, color = "#3975A6") +
  geom_errorbar(
    aes(ymin = Lower_CI, ymax = Upper_CI),
    width = 0.15,
    color = "#3975A6"
  ) +
  geom_text(
    aes(label = paste0(Hit_Rate_Percent, "%")),
    nudge_x = 0.25,
    size = 3.5
  ) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 60)) +
  labs(
    title = "Prioritized hit rates across PMC libraries",
    subtitle = "Point estimates with 95% Wilson confidence intervals",
    x = "PMC library",
    y = "Prioritized hit rate (%)",
    caption = "Synthetic kinase inhibitor dataset"
  ) +
  theme_minimal(base_size = 12)

print(p5)

ggsave("figures/06_hit_rate_confidence_intervals.png",
       p5, width = 9, height = 6, dpi = 300)

# 14. Chi-square test for differences in hit proportions

hit_table <- cbind(
  Hit = library_summary$Prioritized_Hits,
  Non_Hit = library_summary$Total_Compounds -
    library_summary$Prioritized_Hits
)

rownames(hit_table) <- library_summary$PMC_Library

print(hit_table)

# Perform chi-square test
chi_result <- chisq.test(hit_table)

print(chi_result)

# Examine expected frequencies
chi_result$expected

# Check minimum expected frequency
min(chi_result$expected)

# 15. Correlation analysis of potency and physicochemical properties

cor_data <- kinase_library %>%
  select(IC50_nM, Solubility_uM, LogD, TPSA_A2, MW_g_mol)

# Pearson correlation matrix
pearson_cor <- cor(
  cor_data,
  use = "pairwise.complete.obs",
  method = "pearson"
)

# Spearman correlation matrix
spearman_cor <- cor(
  cor_data,
  use = "pairwise.complete.obs",
  method = "spearman"
)

# Display correlation coefficients
round(pearson_cor, 2)

round(spearman_cor, 2)

# Export correlation matrices
write.csv(pearson_cor, "results/pearson_correlation.csv")

write.csv(spearman_cor, "results/spearman_correlation.csv")

# 15B. Visualize Spearman correlation matrix

cor_long <- as.data.frame(as.table(spearman_cor))

colnames(cor_long) <- c("Variable1", "Variable2", "Correlation")

p6 <- ggplot(cor_long,
             aes(x = Variable1, y = Variable2,
                 fill = Correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(Correlation, 2)),
            size = 4) +
  scale_fill_gradient2(
    low = "#BE3C3C",
    mid = "white",
    high = "#3975A6",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  labs(
    title = "Spearman correlation of compound properties",
    x = NULL,
    y = NULL,
    fill = "Correlation",
    caption = "Synthetic kinase inhibitor dataset"
  ) +
  coord_fixed() +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p6)

ggsave("figures/07_spearman_correlation_heatmap.png",
       p6, width = 9, height = 7, dpi = 300)

# 16A. Multiple linear regression of compound potency

regression_data <- kinase_library %>%
  filter(
    !is.na(IC50_nM),
    !is.na(Solubility_uM),
    !is.na(LogD),
    !is.na(TPSA_A2),
    !is.na(MW_g_mol),
    IC50_nM > 0,
    Solubility_uM > 0
  ) %>%
  mutate(
    Log_IC50 = log10(IC50_nM),
    Log_Solubility = log10(Solubility_uM),
    PMC_Library = factor(PMC_Library)
  )

# Check sample size
dim(regression_data)

# Fit multiple linear regression model
potency_model <- lm(
  Log_IC50 ~ LogD + Log_Solubility +
    TPSA_A2 + MW_g_mol + PMC_Library,
  data = regression_data
)

# Examine regression results
summary(potency_model)

# 16B. Regression diagnostic plots

par(mfrow = c(2, 2))

plot(potency_model)

par(mfrow = c(1, 1))

# 16C. Assess multicollinearity

library(car)

vif(potency_model)

# 16D. Export regression results and diagnostics

# Extract regression coefficients
regression_results <- as.data.frame(
  summary(potency_model)$coefficients
)

# Calculate 95% confidence intervals
regression_results <- cbind(
  regression_results,
  confint(potency_model, level = 0.95)
)

# Export regression results
write.csv(
  regression_results,
  "results/regression_results.csv"
)

# Export multicollinearity results
write.csv(
  vif(potency_model),
  "results/multicollinearity_results.csv"
)

# Save regression diagnostic plots
png(
  "figures/08_regression_diagnostics.png",
  width = 12,
  height = 10,
  units = "in",
  res = 300
)

par(mfrow = c(2, 2))

plot(potency_model)

dev.off()

# View regression results
print(regression_results)

# 17A. Sensitivity analysis of potency thresholds

sensitivity_results <- data.frame(
  IC50_Threshold = c(25, 50, 100, 200, 500)
)

sensitivity_results$Prioritized_Hits <- sapply(
  sensitivity_results$IC50_Threshold,
  function(threshold) {
    nrow(
      filter(
        kinase_library,
        IC50_nM < threshold,
        Solubility_uM >= 10,
        LogD >= 1,
        LogD <= 3.5,
        TPSA_A2 <= 100,
        MW_g_mol <= 500
      )
    )
  }
)

sensitivity_results$Hit_Rate_Percent <-
  100 * sensitivity_results$Prioritized_Hits /
  nrow(kinase_library)

print(sensitivity_results)

# 17B. Visualize sensitivity analysis

p7 <- ggplot(
  sensitivity_results,
  aes(x = IC50_Threshold, y = Hit_Rate_Percent)
) +
  geom_line(color = "#3975A6", linewidth = 1) +
  geom_point(color = "#3975A6", size = 3) +
  geom_text(
    aes(label = paste0(Hit_Rate_Percent, "%")),
    vjust = -1,
    size = 3.5
  ) +
  geom_vline(
    xintercept = 100,
    linetype = "dashed",
    color = "red"
  ) +
  scale_x_log10(
    breaks = c(25, 50, 100, 200, 500)
  ) +
  scale_y_continuous(limits = c(0, 50)) +
  labs(
    title = "Sensitivity analysis of potency thresholds",
    subtitle = "Other physicochemical criteria held constant",
    x = "IC50 threshold (nM, log10 scale)",
    y = "Prioritized hit rate (%)",
    caption = "Synthetic kinase inhibitor dataset"
  ) +
  theme_minimal(base_size = 12)

print(p7)

ggsave("figures/09_sensitivity_analysis.png",
       p7, width = 9, height = 6, dpi = 300)

write.csv(sensitivity_results,
          "results/sensitivity_analysis.csv",
          row.names = FALSE)
