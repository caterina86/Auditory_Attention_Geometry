# === Install necessary packages if not already installed ===
# install.packages(c("tidyverse", "readxl", "writexl", "emmeans"))

# === Load packages ===
library(tidyverse)
library(readxl)
library(writexl)
library(emmeans)

# === Base contrast settings (sum coding for factors) ===
options(contrasts = c("contr.sum", "contr.poly"))

# === Parameters ===
baseDir <- "" # define the path here
label <- "70VarExp"  # e.g., "70VarExp" or "3PCs"
exp_name <- "Exp1"
cond_filter <- "att"
task_filter <- "AUD"
variable <- "ED_noShift" # "ED_noShift" or "ED_Shift_Category"

folder_name  <- paste0("Hyperalignment_scores_", label)
folder2_name <- "aligned_NoScaling_EDObjects_Runs"

outputDir <- file.path(
  baseDir,
  "CSC/results_balanced/figures/examplers/copes/mean/",
  folder_name,
  "ED_Behavioural/Regression_Correct"
)
output_name <- paste0("behavioral_stats_", exp_name, "_bothHemi_", label, "_", variable, ".xlsx")

fig_dir <- file.path(outputDir, paste0(exp_name, "_", label, "_", variable))
if (!dir.exists(fig_dir)) dir.create(fig_dir, recursive = TRUE)


# === Load input files and combine sheets named "AllData" ===
if (label == "70VarExp") {
  files_to_combine <- list.files(
    path = file.path(baseDir, "CSC/results_balanced/figures/examplers/copes/mean/", folder_name, folder2_name),
    pattern = paste0("ED_results_.*_", exp_name, "_Hyper_", label, "_Complete\\.xlsx$"),
    full.names = TRUE
  )
} else {
  files_to_combine <- list.files(
    path = file.path(baseDir, "CSC/results_balanced/figures/examplers/copes/mean/", folder_name, folder2_name),
    pattern = paste0("ED_results_.*_", exp_name, "_Hyper_", label, ".*\\.xlsx$"),
    full.names = TRUE
  )
}

cat("Found", length(files_to_combine), "files to combine.\n")

full_df <- files_to_combine %>%
  map_dfr(~ read_excel(.x, sheet = "AllData") %>%
            filter(
              Condition == cond_filter,
              Task == task_filter,
              Behavioral > 0
            ) %>%
            mutate(
              subject = factor(subject),
              Object = factor(Object),
              hemisphere = factor(hemisphere, levels = c("lh", "rh")),
              SourceFile = basename(.x)
            )
  )

cat("Combined data has", nrow(full_df), "rows across", n_distinct(full_df$ROI), "ROIs.\n")

# correct the object of EetuP
full_df <- full_df %>%
  mutate(
    Object = if_else(grepl("EetuP", Exemplar), "speech", as.character(Object))
  )


# check ROI counts
roi_counts <- full_df %>% count(ROI, sort = TRUE)
print(roi_counts)

objects_counts <- full_df %>% count(Object, sort = TRUE)
print(objects_counts)


full_df <- full_df[full_df$ROI != "6d", ]

# === Define auditory-ventral ROIs including STS ===
#auditory_ventral_ROIs <- c(
#  "A1", "A4", "A5", "PBelt", "LBelt", "MBelt", "STSda", "STSdp", "STSva", "STSvp"
#)

# === Filter the full table ===
#full_df <- full_df %>%
#  filter(ROI %in% auditory_ventral_ROIs)



# === Loop over hemispheres and ROIs ===
hemis <- unique(full_df$hemisphere)
all_results <- list()
plot_data_list <- list()
plot_slopes <- list()

for (hemi in hemis) {
  
  df_hemi <- full_df %>% filter(hemisphere == hemi)
  rois <- unique(df_hemi$ROI)
  
  for (roi in rois) {
    
    df_roi <- df_hemi %>% filter(ROI == roi)
    if (nrow(df_roi) < 2) next  # skip if too few rows
    
    subjects <- unique(df_roi$subject)
    
    # --- Fit per-subject slopes & intercepts (category-controlled with contr.sum) ---
    coefs_df <- tibble(subject = subjects, slope = NA_real_, intercept = NA_real_)
    
    for (i in seq_along(subjects)) {
      s <- subjects[i]
      df_sub <- df_roi %>% filter(subject == s)
      df_sub$Object <- as.factor(df_sub$Object)
      df_sub$Behavioral <- as.numeric(df_sub$Behavioral)
      
      model <- tryCatch(
        lm(
          reformulate(c("Behavioral * Object"), response = variable),
          data = df_sub,
          contrasts = list(Object = contr.sum)
        ),
        error = function(e) NULL
      )
      
      if (!is.null(model)) {
        coefs <- coef(model)
        coefs_df$slope[i] <- coefs["Behavioral"]       # average slope across categories
        coefs_df$intercept[i] <- coefs["(Intercept)"]
      }
    }
    
    coefs_df <- coefs_df %>% drop_na(slope)
    if (nrow(coefs_df) < 2) next  # skip if too few subjects
    
    # --- One-sample t-test on per-subject slopes (trimmed) ---
    tt <- t.test(coefs_df$slope, mu = 0, trim = 0.1)
    p_two <- tt$p.value
    t_val  <- tt$statistic
    df_val <- tt$parameter
    p_one <- ifelse(t_val < 0, p_two/2, 1 - p_two/2)
    
    # --- Store per-ROI t-test results ---
    all_results[[paste(roi, hemi, sep="_")]] <- tibble(
      ROI = roi,
      hemisphere = hemi,
      df = df_val,
      t_value = t_val,
      p_one = p_one
    )
    
    # --- Plot per-subject slopes ---
    p_slope <- ggplot(coefs_df, aes(x = subject, y = slope)) +
      geom_point(size = 3, color = "blue") +
      geom_hline(yintercept = 0, linetype = "dashed") +
      theme_classic() +
      ylab("Slope (avg across categories)") +
      xlab("Subject") +
      ggtitle(paste0("Per-subject slopes | ROI: ", roi, " | Hemi: ", hemi)) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    ggsave(file.path(fig_dir, paste0("SlopePlot_", roi, "_", hemi, ".png")),
           plot = p_slope, width = 6, height = 4, dpi = 300)
    
    
    # --- Group-level model for mean ± 95% CI & per-category slopes ---
    df_roi$Object <- as.factor(df_roi$Object)
    df_roi$Behavioral <- as.numeric(df_roi$Behavioral)
    
    lm_all <- lm(
      reformulate(c("Behavioral * Object"), response = variable),
      data = df_roi,
      contrasts = list(Object = contr.sum)
    )
    
    # Overall population slope (averaged across categories)
    em_overall <- emtrends(lm_all, ~1, var = "Behavioral")
    overall_slope <- summary(em_overall)
    
    # Slopes per category + pairwise differences
    em_by_cat <- emtrends(lm_all, ~ Object, var = "Behavioral")
    slopes_by_cat <- summary(em_by_cat)
    slopes_pairwise <- pairs(em_by_cat)
    
    # Store for plotting predicted lines
    fe <- coef(lm_all)
    vcov_fe <- vcov(lm_all)
    x_grid <- seq(min(df_roi$Behavioral), max(df_roi$Behavioral), length.out = 100)
    
    mean_y <- sapply(x_grid, function(x) as.numeric(c(1, x) %*% fe[1:2]))
    se_pred <- sapply(x_grid, function(x) sqrt(as.numeric(t(c(1, x)) %*% vcov_fe[1:2,1:2] %*% c(1, x))))
    
    mean_df <- tibble(
      Behavioral = x_grid,
      y = as.numeric(mean_y),
      y_lower = y - 1.96 * se_pred,
      y_upper = y + 1.96 * se_pred
    )
    
    lines_df <- coefs_df %>% crossing(Behavioral = x_grid) %>% mutate(y = intercept + slope * Behavioral)
    
    plot_data_list[[paste(roi, hemi, sep="_")]] <- list(lines_df = lines_df, mean_df = mean_df)
    plot_slopes[[paste(roi, hemi, sep="_")]] <- list(coefs_df = coefs_df, em_overall = overall_slope,
                                                     slopes_by_cat = slopes_by_cat, slopes_pairwise = slopes_pairwise)
  }
}

# === Combine results and FDR-correct ===
results_df <- bind_rows(all_results) %>%
  mutate(
    p_one_fdr = p.adjust(p_one, method = "fdr"),
    sig_one = ifelse(p_one < 0.05, "sig", "ns"),
    sig_one_fdr = ifelse(p_one_fdr < 0.05, "sig", "ns")
  )

# Print results
print(results_df)
write_xlsx(results_df, file.path(fig_dir, output_name))


# Histogram of p-values
ggplot(results_df, aes(x = p_one)) +
  geom_histogram(bins = 50, fill = "steelblue", color = "black") +
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed", size = 1) +
  scale_x_continuous(limits = c(0, 1)) +
  theme_classic() +
  xlab("p-value (one-tailed)") +
  ylab("Count") +
  ggtitle("Distribution of per-ROI p-values")


# Optional: density plot
ggplot(results_df, aes(x = p_one)) +
  geom_density(fill = "lightblue", alpha = 0.5) +
  geom_vline(xintercept = 0.05, color = "red", linetype = "dashed", size = 1) +
  scale_x_continuous(limits = c(0, 1)) +
  theme_classic() +
  xlab("p-value (one-tailed)") +
  ylab("Density") +
  ggtitle("Density of per-ROI p-values")




################################################################################

# === Optional: Bar plot of t-values per ROI ===
q <- ggplot(results_df, aes(x = ROI, y = t_value, fill = sig_one)) +
  geom_bar(stat="identity") +
  scale_fill_manual(values = c("sig"="red", "ns"="steelblue")) +
  facet_wrap(~hemisphere, scales="free_x") +
  theme_classic() +
  theme(axis.text.x = element_text(angle=45, hjust=1, size=8),
        strip.background = element_blank(),
        strip.text = element_text(face="bold")) +
  ylab("t-value (one-sample test of slopes)") +
  ggtitle("Behavioral Effect t-values per ROI (both hemispheres)")

# Save figure
ggsave(file.path(fig_dir, "BehavioralPlotBars_Faceted.png"),
       plot = q, width = 12, height = 5, dpi = 300)


# Bar plot faceted by hemisphere
q <- ggplot(results_df, aes(x = ROI, y = t_value, fill = sig_one_fdr)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("sig" = "red", "ns" = "steelblue")) +
  facet_wrap(~ hemisphere, scales = "free_x") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  ) +
  ylab("t-value (one-sample test of slopes)") +
  ggtitle("Behavioral Effect t-values per ROI (both hemispheres)")

# Save figure
ggsave(file.path(fig_dir, "BehavioralPlotBars_Faceted_FDR.png"),
       plot = q, width = 12, height = 5, dpi = 300)



# --- Loop over ROIs and hemispheres for improved visualization ---
for (hemi in hemis) {
  for (roi in rois) {
    plot_name <- paste(roi, hemi, sep="_")
    if (!plot_name %in% names(plot_data_list)) next
    
    plot_data <- plot_data_list[[plot_name]]
    lines_df <- plot_data$lines_df
    mean_df  <- plot_data$mean_df
    p_fdr <- results_df %>% filter(ROI==roi, hemisphere==hemi) %>% pull(p_one_fdr)
    
    # --- 1) Per-subject regression lines + group-level regression ± 95% CI ---
    p1 <- ggplot() +
      geom_line(data = lines_df, aes(x = Behavioral, y = y, group = subject, color = subject),
                alpha = 0.6, size = 1.5) +  # transparent lines per subject
      geom_ribbon(data = mean_df, aes(x = Behavioral, ymin = y_lower, ymax = y_upper),
                  fill = "black", alpha = 0.15) +  # group-level CI
      geom_line(data = mean_df, aes(x = Behavioral, y = y), color = "black", size = 1.5) +  # group-level mean
      geom_hline(yintercept = 0, linetype = "dashed") +
      labs(
        x = "Behavioral", y = variable,
        title = paste("ROI:", roi, "-", hemi),
        subtitle = paste0("Colored lines = subjects; black = model mean ± 95% CI\nFDR-corrected p = ", signif(p_fdr, 3))
      ) +
      theme_classic() +
      theme(legend.position = "right")
    
    ggsave(file.path(fig_dir, paste0("ROI_", roi, "_", hemi, "_BehavioralPlot_Lines.png")),
           plot = p1, width = 6, height = 5, dpi = 300)
    
    
    
    # --- 2) Bar plot of mean slope ± SE with individual points ---
    # Use coefs_df to get per-subject slopes for this ROI/hemi
    plot_data_slopes <- plot_slopes[[plot_name]]
    df_plot <- plot_data_slopes$coefs_df
    
    p2 <- ggplot(df_plot, aes(x = roi, y = slope)) +
      # Error bars = SEM (group-level)
      stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, color = "black") +
      # Individual subject points
      geom_jitter(aes(color = subject), width = 0.1, size = 3) +
      # Mean point (black)
      stat_summary(fun = mean, geom = "point", color = "black", size = 2) +
      # Dashed line at zero
      geom_hline(yintercept = 0, linetype = "dashed") +
      labs(
        x = "ROI",
        y = "Slope (ED ~ Behavioral)",
        title = paste("Mean slope with SE | ROI:", roi, "-", hemi)
      ) +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "none")  # remove any remaining legend
    
    # Save figure
    ggsave(file.path(fig_dir, paste0("ROI_", roi, "_", hemi, "_SlopePointsOnly.png")),
           plot = p2, width = 6, height = 5, dpi = 300)
    
  }
}


