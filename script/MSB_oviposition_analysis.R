#loading data 
egg_counts <- read.csv("input/MSB_egg_counts_cleaned.csv")
caterpillar_counts <- read.csv("input/MSB_caterp_counts_cleaned.csv")

library(janitor)                       
library(dplyr)
library(ggplot2)
library(esquisse)
library(ordinal)
library(tidyr)
library(ordinal)
library(DHARMa)
library(Matrix)
library(lme4)
library(glmmTMB)
library(forcats)
library(emmeans)
library(scales)

#install.packages("TMB")
#install.packages("glmmTMB", type = "source")
#install.packages("emmeans")


# organize data -----------------------------------------------------------


summary(egg_counts)
str(egg_counts)

unique(egg_counts$site_name)
unique(egg_counts$human_use)
unique(egg_counts$egg_count)
unique(egg_counts$count_height)

# Remove missing observations
egg_data <- egg_counts %>%
  filter(!is.na(egg_count),
         !is.na(count_height))

# Remove unwanted spaces and standardise case
egg_data$count_height <- tolower(trimws(egg_data$count_height))
egg_data$egg_count <- tolower(trimws(egg_data$egg_count))

# Convert to ordered factors
egg_data$count_height <- factor(
  egg_data$count_height,
  levels = c("low", "medium", "high"),
  ordered = TRUE
)

egg_data$egg_count <- factor(
  egg_data$egg_count,
  levels = c("0", "low", "medium", "high"),
  ordered = TRUE
)

# Check sample sizes
table(egg_data$count_height, egg_data$egg_count)

#filter out 0 counts, to be able to test whether the distribution of 
#low, medium and high egg counts varies with count_height

egg_data <- egg_counts %>%
  filter(
    !is.na(egg_count),
    !is.na(count_height),
    egg_count != "0"
  ) %>%
  mutate(
    site_name = factor(trimws(site_name)),
    count_height = factor(
      tolower(trimws(count_height)),
      levels = c("low", "medium", "high"),
      ordered = TRUE
    ),
    egg_count = factor(
      tolower(trimws(egg_count)),
      levels = c("low", "medium", "high"),
      ordered = TRUE
    )
  )

#add column for total (sum) dbh per site

egg_data <- egg_data %>%
  mutate(dbh_site = case_when(
    site_name == "H01" ~ 541.60,
    site_name == "H010" ~ 371.70,
    site_name == "H011" ~ 502.20,
    site_name == "H012" ~ 557.50,
    site_name == "H013" ~ 541.70,
    site_name == "H014" ~ 822.10,
    site_name == "H015" ~ 524.80,
    site_name == "H016" ~ 178.90,
    site_name == "H017" ~ 240.10,
    site_name == "H018" ~ 344.20,
    site_name == "H02" ~ 339.60,
    site_name == "H03" ~ 670.20,
    site_name == "H04" ~ 209.40,
    site_name == "H05" ~ 597.10,
    site_name == "H06" ~ 989.10,
    site_name == "H07" ~ 370.50,
    site_name == "H08" ~ 268.70,
    site_name == "H09" ~ 459.80,
    site_name == "L01" ~ 196.60,
    site_name == "L010" ~ 371.70,
    site_name == "L011" ~ 296.00,
    site_name == "L012" ~ 367.60,
    site_name == "L013" ~ 429.00,
    site_name == "L014" ~ 78.70,
    site_name == "L015" ~ 346.20,
    site_name == "L016" ~ 312.50,
    site_name == "L017" ~ 386.70,
    site_name == "L02" ~ 544.00,
    site_name == "L03" ~ 519.60,
    site_name == "L04" ~ 476.70,
    site_name == "L05" ~ 518.10,
    site_name == "L06" ~ 409.40,
    site_name == "L07" ~ 213.20,
    site_name == "L08" ~ 250.00,
    site_name == "L09" ~ 201.20,
    
    TRUE ~ NA_real_
  ))

egg_data %>%
  distinct(site_name, dbh_site)

#add column for calculating surface area of outer bark, total per site
#area = 3.1416(pi)*site dbh*survey level area

egg_data <- egg_data %>%
  mutate(level_surface_area = case_when(
    count_height == "low" ~ 3.1416 * dbh_site * 40,
    count_height == "medium" ~ 3.1416 * dbh_site * 160,
    count_height == "high" ~ NA_real_,
    TRUE ~ NA_real_
  ))

egg_data %>%
  select(site_name, count_height, dbh_site, level_surface_area) %>%
  distinct()

str(egg_data)

#add column showing height in cm, still kept as a categorical variable

egg_data <- egg_data %>%
  mutate(height_cm = factor(case_when(
    count_height == "low" ~ "0-40",
    count_height == "medium" ~ "40-120",
    count_height == "high" ~ "120+",
    TRUE ~ NA_character_
  ), levels = c("0-40", "40-120", "120+")))

egg_data %>%
  select(site_name, count_height, height_cm, dbh_site, level_surface_area) %>%
  distinct()

str(egg_data)

# Check sample sizes
table(egg_data$height_cm, egg_data$egg_count)

# egg count analysis accounting for surface area --------------------------

#as the egg mass count variable is categorical (low, medium, high), use an 
#ordinal logistic mixed-effects model. In it:
#egg_count  - ordered response variable.
#height_cm  - main explanatory variable.
#log(level_surface_area) accounts for differences in available surface area.
#(1 | site_name) accounts for variation between sites.

egg_model <- clmm(
  egg_count ~ height_cm +
    log(level_surface_area) +
    (1 | site_name),
  data = egg_data,
  link = "logit"
)

summary(egg_model)

#comparing only between low and medium heights

egg_data_lm <- egg_data %>%
  filter(height_cm %in% c("0-40", "40-120")) %>%
  droplevels()

egg_model_lm <- clmm(
  egg_count ~ height_cm +
    log(level_surface_area) +
    (1 | site_name),
  data = egg_data_lm,
  link = "logit"
)

summary(egg_model_lm)

#check for missing values and non-positive values
egg_data_lm %>%
  summarise(
    total_observations = n(),
    missing_surface_area = sum(is.na(level_surface_area)),
    zero_surface_area = sum(level_surface_area == 0, na.rm = TRUE),
    negative_surface_area = sum(level_surface_area < 0, na.rm = TRUE),
    positive_surface_area = sum(level_surface_area > 0, na.rm = TRUE)
  )

#Check whether any observations have problematic values
egg_data_lm %>%
  filter(
    is.na(level_surface_area) |
      level_surface_area <= 0
  ) %>%
  select(site_name, height_cm, egg_count, level_surface_area)

summary(egg_data_lm$level_surface_area)

#visualize distribution of observations by surface area and verify there are 
#no missing or negative values - sum equals 0, no missing/neg values
ggplot(egg_data_lm, aes(x = level_surface_area)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white") +
  theme_classic() +
  labs(
    x = "Surface area",
    y = "Number of observations"
  )

summary(log(egg_data_lm$level_surface_area))

sum(!is.finite(log(egg_data_lm$level_surface_area)))

# visual explorations -----------------------------------------------------

#stacked bar graph of egg counts by sample height, only low and medium heights
ggplot(egg_data_lm, aes(x = height_cm, fill = egg_count)) +
  geom_bar(position = "fill") +
  labs(
    x = "Count height",
    y = "Proportion of observations",
    fill = "Egg count",
    title = "Egg count distribution by count height"
  ) +
  theme_classic()

egg_data_lm %>%
  count(height_cm, egg_count) %>%
  group_by(height_cm) %>%
  mutate(proportion = n / sum(n)) %>%
  ggplot(aes(x = height_cm, y = proportion, fill = egg_count)) +
  geom_col(width = 0.7) +
  scale_y_continuous(labels = percent) +
  scale_fill_manual(
    values = c(
      "low" = "#91BFDB",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Tree height (cm)",
    y = "Proportion of observations",
    fill = "Egg abundance"
  ) +
  theme_classic() +
  theme(legend.position = "right")


#side by side
ggplot(egg_data_lm, aes(x = height_cm, fill = egg_count)) +
  geom_bar(position = "dodge") +
  scale_fill_manual(
    values = c(
      "low" = "#91BFDB",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Tree height (cm)",
    y = "Number of observations",
    fill = "Egg abundance"
  ) +
  theme_classic()

#egg abundance by surface area - box and whisker plot
ggplot(egg_data_lm,
       aes(x = height_cm,
           y = level_surface_area,
           fill = egg_count)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    alpha = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "low" = "#91BFDB",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Tree height (cm)",
    y = "Surface area",
    fill = "Egg abundance"
  ) +
  theme_classic()

#stacked bar graph of egg counts of all heights
ggplot(egg_data, aes(x = height_cm, fill = egg_count)) +
  geom_bar(position = "fill") +
  labs(
    x = "Count height",
    y = "Proportion of observations",
    fill = "Egg count",
    title = "Egg count distribution by count height"
  ) +
  theme_classic()

egg_data %>%
  count(height_cm, egg_count) %>%
  group_by(height_cm) %>%
  mutate(proportion = n / sum(n)) %>%
  ggplot(aes(x = height_cm, y = proportion, fill = egg_count)) +
  geom_col(width = 0.7) +
  scale_y_continuous(labels = percent) +
  scale_fill_manual(
    values = c(
      "low" = "#91BFDB",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Tree height (cm)",
    y = "Proportion of observations",
    fill = "Egg abundance"
  ) +
  theme_classic() +
  theme(legend.position = "right")

#side by side
ggplot(egg_data, aes(x = height_cm, fill = egg_count)) +
  geom_bar(position = "dodge") +
  scale_fill_manual(
    values = c(
      "low" = "#91BFDB",
      "medium" = "#FC8D59",
      "high" = "#D73027"
    )
  ) +
  labs(
    x = "Tree height (cm)",
    y = "Number of observations",
    fill = "Egg abundance"
  ) +
  theme_classic()


median_area <- median(
  egg_data_lm$level_surface_area,
  na.rm = TRUE
)

predictions <- emmeans(
  egg_model_lm,
  ~ height_cm,
  mode = "prob",
  at = list(
    `log(level_surface_area)` = log(median_area)
  )
)

predictions

pred_df <- as.data.frame(predictions)

ggplot(pred_df,
       aes(x = height_cm, y = prob,
           group = egg_count)) +
  
  geom_line(colour = "steelblue", linewidth = 1) +
  
  geom_point(colour = "steelblue", size = 3) +
  
  geom_errorbar(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    width = 0.1,
    colour = "steelblue"
  ) +
  
  facet_wrap(~ egg_count) +
  
  scale_y_continuous(
    labels = scales::percent,
    limits = c(0, 1)
  ) +
  
  labs(
    x = "Tree height (cm)",
    y = "Predicted probability",
    title = "Predicted egg abundance by tree height",
    subtitle = "Adjusted for surface area"
  ) +
  
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold")
  )



# Egg count analyses - all heights ------------------------------------------------------

### Ordinal mixed effects model to tests whether the probability of observing 
#higher egg counts changes depending on count height, accounting for variation
#between sites

eggs_by_height_mixed <- clmm(
  egg_count ~ count_height + (1 | site_name),
  data = egg_data,
  link = "logit"
)

summary(eggs_by_height_mixed)

#to Test the significance of count height
#Compare the model with a null model that excludes count height

model_null <- clmm(
  egg_count ~ 1 + (1 | site_name),
  data = egg_data,
  link = "logit"
)

anova(model_null, eggs_by_height_mixed)

#calculate odds ratios; an an odds ratio greater than 1 
#indicates higher odds of observing a higher egg-count between 2 catergories

exp(coef(eggs_by_height_mixed))



#highly significant relationship between count height and egg-count category, 
#even after accounting for variation between sites

#count_height.L represents the linear trend across low, medium and high count heights.
#count_height.Q represents the quadratic trend, indicating whether the relationship is nonlinear.

#random effects show that variation in egg-count distributions between sites.
#some sites tend to have higher egg-count categories than others, independently of count height.
#will address this is human-use thesis chapter...

#the odds ratios indicate exponentiated polynomial contrast coefficients, which is
#not straightforward comparisons between count heights --> therefore:

#refitting the model with treatment contrasts to directly compare medium and 
#high count heights against low count height

egg_data$count_height <- factor(
  egg_data$count_height,
  levels = c("low", "medium", "high"),
  ordered = FALSE
)

eggs_by_height_mixed2 <- clmm(
  egg_count ~ count_height + (1 | site_name),
  data = egg_data,
  link = "logit"
)

summary(eggs_by_height_mixed2)

#calculate interpretable odds ratios

exp(coef(eggs_by_height_mixed2))

#and confidence intervals

exp(confint(eggs_by_height_mixed2))

#calculate the predicted probabilities of observing low, medium and high egg 
#counts at each count height

predicted <- emmeans(
  eggs_by_height_mixed2,
  ~ count_height,
  mode = "prob"
)

predicted

