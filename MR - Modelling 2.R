# MR modelling - 2 (Mixed Skew-t Distributions using ECM)

# Load necessary libraries
library(tidyverse) # For data manipulation and plotting
library(readxl)
library(EMMIXcskew) # For Skew-t mixture models using ECM
library(MixGHD)

# --- Step 1: Data Loading and Cleaning ---

data_2013 <- read_excel("D:\\CMC-WTRL\\MR\\MR modelling\\Mixture modelling.xlsx", sheet = "2013")
data_2022 <- read_excel("D:\\CMC-WTRL\\MR\\MR modelling\\Mixture modelling.xlsx", sheet = "2022")

# Combine datasets
my_data <- bind_rows(data_2013, data_2022)

# Ensure no negative antibody titres
my_data <- my_data %>%
  mutate(antibodytitre = pmax(0.1, antibodytitre))

# --- Step 2: Define Serostatus ---

my_data <- my_data %>%
  mutate(serostatus = case_when(
    disease == "Measles" & antibodytitre < 9 ~ "Negative",
    disease == "Measles" & antibodytitre >= 9 & antibodytitre <= 11 ~ "Equivocal",
    disease == "Measles" & antibodytitre > 11 ~ "Positive",
    disease == "Rubella" & antibodytitre < 8 ~ "Negative",
    disease == "Rubella" & antibodytitre >= 8 & antibodytitre <= 11 ~ "Equivocal",
    disease == "Rubella" & antibodytitre > 11 ~ "Positive",
    TRUE ~ NA_character_
  ))

# --- Step 3: Exploratory Plots ---

folder_path <- "D:\\CMC-WTRL\\MR\\MR modelling\\Plots"
if (!dir.exists(folder_path)) dir.create(folder_path)

distribution_abtitre <- my_data %>%
  ggplot(aes(x = antibodytitre, fill = as.factor(year))) +
  geom_density(alpha = 0.5) +
  scale_x_log10() +
  facet_wrap(~ disease, scales = "free") +
  labs(
    title = "Distribution of antibody titres by disease",
    x = "Antibody titre (Log10 scale)",
    y = "Density",
    fill = "Year"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", size = 14),
    plot.title = element_text(face = "bold", size = 16),
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 10),
    strip.text = element_text(face = "bold", size = 12)
  )

ggsave(
  filename = file.path(folder_path, "Antibody_titres_skew_ECM.tiff"),
  plot = distribution_abtitre,
  device = "tiff",
  width = 12, height = 8, dpi = 300
)

# --- Step 4: Skew-t Mixture Modeling using ECM ---

R0_values <- c("Measles" = 12, "Rubella" = 5)

results_df <- tibble(
  year = numeric(),
  disease = character(),
  seronegative_prop = numeric(),
  Re = numeric()
)

# Loop through diseases and years
for (d in c("Measles", "Rubella")) {
  for (y in c(2013, 2022)) {
    
    # Exclude Equivocal samples
    data_subset <- my_data %>%
      filter(disease == d, year == y, serostatus %in% c("Negative", "Positive"))
    
    if (nrow(data_subset) > 5) {
      set.seed(123)
      
      # --- Fit 2-component Skew-t mixture with ECM ---
      # fmcfust() from EMMIXcskew uses ECM internally
      mix_model <- fmcfust(
        dat = matrix(log(data_subset$antibodytitre), ncol = 1),
        g = 2,        # number of components
        itmax = 500,  # max iterations
        eps = 1e-6    # convergence threshold
      )
      
      
      # Extract mixture proportions and means
      proportions <- mix_model$pro
      means <- mix_model$mu
      
      # Identify seronegative component (smaller mean)
      seronegative_prop <- proportions[which.min(means)]
      
      # Calculate Re
      immune_prop <- 1 - seronegative_prop
      Re <- R0_values[[d]] * (1 - immune_prop)
      
      # Store results
      results_df <- results_df %>%
        add_row(
          year = y,
          disease = d,
          seronegative_prop = seronegative_prop,
          Re = Re
        )
    }
  }
}

cat("\n--- Skew-t Mixture Results (ECM) ---\n")
print(results_df)

# --- Step 5: Geographic Cluster Analysis with Multilevel Model ---

# For the multilevel model, we must exclude the equivocal cases
# as the model requires a binary outcome (Positive/Negative)
my_data_binary <- my_data %>%
  filter(serostatus != "Equivocal") %>%
  mutate(seronegative_binary = ifelse(serostatus == "Negative", 1, 0))

# Loop through each disease and fit a multilevel model
for (d in c("Measles", "Rubella")) {
  cat(paste0("\n--- Fitting multilevel model for ", toupper(d), " using manufacturer's cutoffs ---\n"))
  data_subset <- my_data_binary %>% filter(disease == d)
  
  if (nrow(data_subset) > 5) {
    model_with_clusters <- glmer(
      seronegative_binary ~ factor(year) + age + gender + (1 | cluster),
      data = data_subset,
      family = binomial
    )
    print(summary(model_with_clusters))
  }
}


# --- Step 6: Data Visualization ---

# --- Step 3: Corrected Data Visualization ---
# Plot serostatus proportions by age group (stacked bar chart)
my_data_binned <- my_data %>%
  mutate(age_group = cut(age,
                         breaks = seq(0, 80, by = 5),
                         right = FALSE,
                         labels = paste0(seq(0, 75, by = 5), "-", seq(4, 79, by = 5))))

serostatus_by_age <- my_data_binned %>%
  filter(!is.na(serostatus)) %>%
  group_by(year, disease, age_group, serostatus) %>%
  summarise(n = n(), .groups = 'drop') %>%
  group_by(year, disease, age_group) %>%
  mutate(prop = n / sum(n))

# Assign the plot to a variable named `plot_age`
plot_age <- ggplot(serostatus_by_age, aes(x = age_group, y = prop, fill = serostatus)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_grid(disease ~ year, scales = "free_x") +
  labs(
    title = "Serostatus proportions by age group, year, and disease",
    x = "Age group (years)",
    y = "Proportion",
    fill = "Serostatus"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("Negative" = "tomato", "Equivocal" = "gold", "Positive" = "seagreen")) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", colour = "black", size = 12),
    axis.text.y = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 14),
    plot.title = element_text(face = "bold", colour = "black", size = 16),
    legend.title = element_text(face = "bold", colour = "black", size = 12),
    legend.text = element_text(face = "bold", colour = "black", size = 10),
    # Add styling for facet text
    strip.text = element_text(face = "bold", colour = "black", size = 12)
  );plot_age 

# Plot serostatus proportions by cluster
serostatus_by_cluster <- my_data %>%
  filter(!is.na(serostatus)) %>%
  group_by(year, disease, cluster, serostatus) %>%
  summarise(n = n(), .groups = 'drop') %>%
  group_by(year, disease, cluster) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  mutate(cluster = factor(cluster, levels = paste0("C", 1:12)))

# Assign the plot to a variable named `plot_cluster`
plot_cluster <- ggplot(serostatus_by_cluster, aes(x = cluster, y = prop, fill = serostatus)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_grid(disease ~ year, scales = "free_x") +
  labs(
    title = "Serostatus proportions by geographic cluster",
    x = "Cluster",
    y = "Proportion",
    fill = "Serostatus"
  ) +
  theme_minimal() +
  scale_fill_manual(values = c("Negative" = "tomato", "Equivocal" = "gold", "Positive" = "seagreen")) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", colour = "black", size = 12),
    axis.text.y = element_text(face = "bold", colour = "black", size = 12),
    axis.title = element_text(face = "bold", colour = "black", size = 14),
    plot.title = element_text(face = "bold", colour = "black", size = 16),
    legend.title = element_text(face = "bold", colour = "black", size = 12),
    legend.text = element_text(face = "bold", colour = "black", size = 10),
    # Add styling for facet text
    strip.text = element_text(face = "bold", colour = "black", size = 12)
  );plot_cluster


# Save the age group plot using the correct plot variable
ggsave(
  filename = file.path(folder_path, "proportions by age-skew.tiff"),
  plot = plot_age,
  device = "tiff",
  width = 12,
  height = 8,
  dpi = 300
)

# Save the geographic cluster plot using the correct plot variable
ggsave(
  filename = file.path(folder_path, "proportions by cluster-skew.tiff"),
  plot = plot_cluster,
  device = "tiff",
  width = 12,
  height = 8,
  dpi = 300
)




# Make a folder for plots
plot_folder <- "D:/CMC-WTRL/MR/MR modelling/Plots"
if (!dir.exists(plot_folder)) dir.create(plot_folder)

for (d in c("Measles", "Rubella")) {
  for (y in c(2013, 2022)) {
    data_subset <- my_data %>%
      filter(disease == d, year == y, !is.na(antibodytitre))
    
    if (nrow(data_subset) > 5) {
      set.seed(123)
      mix_model <- normalmixEM(log(data_subset$antibodytitre), k = 2, fast = TRUE)
      
      # Base histogram of log titres
      hist(log(data_subset$antibodytitre),
           breaks = 30, freq = FALSE, col = "lightgray",
           main = paste(d, y, "Mixture Model"),
           xlab = "Log antibody titre")
      
      # Add the two fitted normal curves
      curve(mix_model$lambda[1] * dnorm(x, mix_model$mu[1], mix_model$sigma[1]),
            add = TRUE, col = "red", lwd = 2)
      curve(mix_model$lambda[2] * dnorm(x, mix_model$mu[2], mix_model$sigma[2]),
            add = TRUE, col = "blue", lwd = 2)
      
      # Add the combined mixture density
      curve(mix_model$lambda[1] * dnorm(x, mix_model$mu[1], mix_model$sigma[1]) +
              mix_model$lambda[2] * dnorm(x, mix_model$mu[2], mix_model$sigma[2]),
            add = TRUE, col = "darkgreen", lwd = 2, lty = 2)
      
      # Save each plot
      fname <- file.path(plot_folder, paste0(d, "_", y, "_mixture-skew.png"))
      dev.copy(png, fname, width = 800, height = 600)
      dev.off()
    }
  }
}
