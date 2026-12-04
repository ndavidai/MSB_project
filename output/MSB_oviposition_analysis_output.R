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


### egg counts analyses -------------------------------------------------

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

##visual explorations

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

#random effects show that ndicates variation in egg-count distributions between sites.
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



