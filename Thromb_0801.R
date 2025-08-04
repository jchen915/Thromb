rm(list = ls())

library(readxl)
library(Hmisc)
library(ggplot2)
library(dplyr)

Thromb <- read_excel("/Users/jackiechen/Desktop/Thromb/Thrombus_bevacizumab_record_CRF_combined_0801.xlsx")
View(Thromb)


Thromb <- Thromb %>%
  mutate(bev_group = case_when(
    bev == 0 ~ 1,                                     # Never used Bev
    bev == 1 & thromb_bev_timing == 1 ~ 2,            # Thrombstage_valueis BEFORE Bev
    bev == 1 & thromb_bev_timing == 2 ~ 3             # Thrombchemo_response_valueis AFTER Bev
  ))

table(Thromb$bev_group, useNA = "ifany")

install.packages("tableone")
library(tableone)
CreateTableOne(vars = c("chemo_response", "age", "chemo_response", "ecog", "chemo_response", "chemo_response", "chemo_response", 
                        "htn", "dm", "hyperlipid", "chemo_responseology", "stage", "chemo_response", 
                        "residual_tumor", "PFS", "chemo_response_value"), strata = "bev_group", data = Thromb)



summary(Thromb$cadx_age)
table(Thromb$bev_group, Thromb$cadx_age)
install.packages("janitor")
library(janitor)
library(dplyr)
library(tidyr)

# === categorical variables ===

# Re-name a variable 
Thromb <- Thromb %>%
  rename(chemo_response = `chemo-response`)

Thromb <- Thromb %>%
  rename_with(~ "chemo-response", .cols = contains("Chemo-response"))

# Re-group an existing variable column
Thromb <- Thromb %>%
  mutate(chemo_response = case_when(     # create a new variable column called "chemo_response"
    residual_tumor %in% 1:2 ~ 1,  # Combine 1-2 into 1
    residual_tumor %in% 3 ~ 2,    # change 3 to 2
    TRUE ~ NA_real_               # Handle any unexpected values
  ))

# Step 1: Count by bev_group and chemo_response
group_counts <- Thromb %>%
  group_by(bev_group, chemo_response) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(bev_group) %>%
  mutate(
    total = sum(n),
    percent = round(100 * n / total, 1),
    label = paste0(n, " (", percent, "%)")
  ) %>%
  select(bev_group, chemo_response, label) %>%
  pivot_wider(names_from = chemo_response, values_from = label, names_prefix = "chemo_response_")

# Step 2: Total counts (acrchemo_response_values all bev_group)
total_counts <- Thromb %>%
  group_by(chemo_response) %>%
  summarise(n = n(), .groups = "drop") %>%
  mutate(
    total = sum(n),
    percent = round(100 * n / total, 1),
    label = paste0(n, " (", percent, "%)")
  ) %>%
  select(chemo_response, label) %>%
  pivot_wider(names_from = chemo_response, values_from = label, names_prefix = "chemo_response_") %>%
  mutate(
    bev_group = 0,
    p_value = ""
  )

# Step 3: Add p-value using Fisher’s exact test
table_for_test <- table(Thromb$bev_group, Thromb$chemo_response)
p_val <- fisher.test(table_for_test)$p.value
p_val_formatted <- ifelse(p_val < 0.001, "<0.001", as.character(round(p_val, 3)))

# Step 4: Add p-value to first group row
group_counts <- group_counts %>%
  mutate(p_value = ifelse(row_number() == 1, p_val_formatted, ""))

# Step 5: Combine total + group rows
summary_cat <- bind_rows(total_counts, group_counts) %>%
  mutate(
    bev_group = factor(bev_group,
                       levels = c(0, 1, 2, 3),
                       labels = c("Total", "Never used Bev", "Thrombchemo_response_valueis before Bev", "Thrombchemo_response_valueis after Bev"))
  )

summary_cat


# === numerical variables ===

# Step 0: check if the value is considered "numeric" by R
str(Thromb$chemo_response_value)
Thromb <- Thromb %>%
  mutate(chemo_response_value = as.numeric(as.character(chemo_response_value)))

# Step 1: Calculate Kruskal-Wallis p-value
p_val <- kruskal.test(chemo_response_value ~ bev_group, data = Thromb)$p.value
p_val_formatted <- ifelse(p_val < 0.001, "<0.001", round(p_val, 3))

# Step 2: Summary per group
group_summary <- Thromb %>%
  group_by(bev_group) %>%
  summarise(
    mean_age = mean(chemo_response_value, na.rm = TRUE),
    sd_age = sd(chemo_response_value, na.rm = TRUE),
    label = paste0(round(mean_age, 1), " (", round(sd_age, 1), ")")
  ) %>%
  select(bev_group, label) %>%
  mutate(p_value = ifelse(row_number() == 1, p_val_formatted, ""))

# Step 3: Add total summary
total_summary <- Thromb %>%
  summarise(
    bev_group = 0,
    label = paste0(round(mean(chemo_response_value, na.rm = TRUE), 1), 
                   " (", round(sd(chemo_response_value, na.rm = TRUE), 1), ")"),
    p_value = ""
  )

# Step 4: Bind total and group summaries
summary_table <- bind_rows(total_summary, group_summary)

# Step 5 (Optional): Label the bev_group column as a factor with labels
summary_table <- summary_table %>%
  mutate(
    bev_group = factor(bev_group,
                       levels = c(0, 1, 2, 3),
                       labels = c("Total", "Never used Bev", "Thrombchemo_response_valueis before Bev", "Thrombchemo_response_valueis after Bev"))
  )

summary_table


