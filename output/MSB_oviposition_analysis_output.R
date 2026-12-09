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

# visual explorations -----------------------------------------------------

ggplot(egg_data, aes(x = count_height, fill = egg_count)) +
  geom_bar(position = "fill") +
  labs(
    x = "Count height",
    y = "Proportion of observations",
    fill = "Egg count",
    title = "Egg count distribution by count height"
  ) +
  theme_classic()

table(egg_data$count_height, egg_data$egg_count)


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

# egg count analysis accounting for surface area --------------------------

### to model egg abundance with surface area as an exposure, to see if per unit
#of surface area, there are likely to be more or less egg masses at 'low' vs 
#'medium' heights on the tree, use a negative binomial generalized linear 
#mixed-effects model (GLMM) with a log-transformed surface-area offset.
#This will have: A response variable representing the total number of egg masses
#observed per sampled surface; A predictor (count_height) with two categories: 
#low and medium; Different sampled surface areas at each height; Repeated 
#observations within sites, requiring a site-level random effect.

#Exclude observations from the high count-height category 
#and any observations without a defined surface area

egg_data_lm <- egg_data %>%
  filter(
    count_height %in% c("low", "medium"),
    !is.na(level_surface_area),
    level_surface_area > 0
  ) %>%
  droplevels()

#fit the nb mixed effects model with a numeric index corresponding to the
#categorical egg mass counts
eggs_by_height_nb <- glmmTMB(
  egg_count_index ~ count_height +
    offset(log(level_surface_area)) +
    (1 | site_name),
  data = egg_data_lm,
  family = nbinom2(link = "log")
)

summary(eggs_by_height_nb)

sim_res <- simulateResiduals(eggs_by_height_nb)

plot(sim_res)

testDispersion(sim_res)
testZeroInflation(sim_res)

#using original CLMM, restricted to low and medium heights

egg_data_lm <- egg_data %>%
  filter(
    count_height %in% c("low", "medium")
  ) %>%
  droplevels()

eggs_by_height_mixed <- clmm(
  egg_count ~ count_height + (1 | site_name),
  data = egg_data_lm,
  link = "logit",
  Hess = TRUE
)

summary(eggs_by_height_mixed)

#conduct a sensitivity analysis using a linear mixed-effects model

eggs_by_height_lmm <- lmer(
  egg_count_index ~ count_height + (1 | site_name),
  data = egg_data_lm,
  REML = TRUE
)

summary(eggs_by_height_lmm)

