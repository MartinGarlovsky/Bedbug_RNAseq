library(tidyverse)
library(emmeans)

# > copulation duration data ####
mating_times <- read_csv("data/cimex_Matings_BM_2024.csv")

mating_times %>% drop_na(Minutes) %>%
  ggplot(aes(x = Minutes)) +
  geom_histogram()

hist(mating_times$Minutes)
summary(mating_times)

mating_times %>%
  summarise(N = n(),
            cop.mn = mean(Cop_duration, na.rm = TRUE),
            cop.se = sd(Cop_duration, na.rm = TRUE)/sqrt(N),
            cop.min = min(Cop_duration, na.rm = TRUE),
            cop.max = max(Cop_duration, na.rm = TRUE)
            )


# > repeated counts ####
blinddat <- read_csv("../../student_projects/Lucas_Kullman/repeated_counts.csv") %>% drop_na()
plot(log10(blinddat$count_1), log10(blinddat$count_2))
cor.test(log10(blinddat$count_1 + 1), log10(blinddat$count_2 + 1), method = "p")


# > sperm counts ####
# load data
sperm_numbers <- read.csv("data/wrangled/sperm_counts_noduplicates.csv") %>%
  mutate(time_point = fct_relevel(time_point, "0h", "1h", "3h", "6h", "24h"),
         sperm_ml = as.integer(sperm_ml))

sperm_numbers %>%
  ggplot(aes(x = time_point, y = sperm_ml)) +
  geom_jitter() +
  NULL

# Calculate mean numbers of sperm for each female
mean_counts <- sperm_numbers %>%
  group_by(ID, time_hours, time_point) %>%
  summarise(N = n(),
            sperm_count = mean(sperm_ml, na.rm = TRUE)) %>%
  ungroup() %>%
  mutate(time_cont = as.numeric(as.character(time_hours)),
         time_c = as.numeric(time_point),
         log10_sperm = log10(sperm_count + 1),
         rnd_sperm = round(sperm_count))

mean_counts %>%
  ggplot(aes(x = time_point, y = rnd_sperm)) +
  geom_jitter(alpha = .15, width = .25) +
  stat_summary(pch = 21, fill = MetBrewer::met.brewer("Johnson", n = 5)[3]) +
  scale_x_discrete(#breaks = sort(unique(log10(mean_counts$time_cont + 1))),
                     labels = c("0h", "1h", "3h", "6h", "24h", "1 week", "2 weeks")) +
  labs(x = "Time after mating", y = "No. sperm in the mesospermalege\n(mean ± standard error)") +
  theme_bw() +
  NULL

# summary statistics
mean_counts %>%
  group_by(time_point) %>%
  summarise(N = n(),
            sp.mean = mean(rnd_sperm, na.rm = TRUE),
            sp.min = min(rnd_sperm, na.rm = TRUE),
            sp.max = max(rnd_sperm, na.rm = TRUE),
            sp.sd = sd(rnd_sperm, na.rm = TRUE),
            sp.se = sp.sd/sqrt(N)
            )

# test difference in variance between 0h and 1h
var.test(log10(mean_counts$rnd_sperm[mean_counts$time_point == "0h"]),
         log10(mean_counts$rnd_sperm[mean_counts$time_point == "1h"]),
         alternative = "two.sided")

# t-test for 0h vs 1h
t.test(mean_counts$rnd_sperm[mean_counts$time_point == "0h"],
       mean_counts$rnd_sperm[mean_counts$time_point == "1h"])


# mean data models
g1 <- glm(rnd_sperm ~ time_c, data = mean_counts, family = "quasipoisson")

# diagnostics
par(mfrow = c(2, 2))
plot(g1)
par(mfrow = c(1, 1))

anova(g1)
summary(g1)

# get model predicted values prediction
new_dat <- data.frame(time_c = seq(from = min(mean_counts$time_c),
                                      to = max(mean_counts$time_c), length = 100))

new_dat

# now use newX's with predict to generate fits and 95% CI
mod_preds <- predict(g1, newdata = new_dat, type = "response", se.fit = TRUE)
mod_preds

# combine newX and newY together
mod_preds <- data.frame(new_dat, mod_preds) %>%
  mutate(sperm_count = fit,
         # 1.96 * se = confidence intervals
         ucl = fit + 1.96 * se.fit,
         lcl = fit - 1.96 * se.fit)


# plot predicted values
msl_sperm_counts <- mean_counts %>%
  filter(time_c < 6) %>%
  ggplot(aes(x = time_c, y = sperm_count)) +
  geom_smooth(data = mod_preds, aes(ymin = lcl, ymax = ucl),
              stat = 'identity', lty = 2,
              fill = MetBrewer::met.brewer("Johnson", n = 5)[3], colour = "black") +
  geom_jitter(alpha = .5, width = .25) +
  stat_summary(pch = 21, fill = MetBrewer::met.brewer("Johnson", n = 5)[3]) +
  scale_x_continuous(breaks = 1:7,
                     labels = c("0h", "1h", "3h", "6h", "24h", "1 wks", "2 wks")) +
  labs(x = "Time after mating", y = "No. sperm in mesospermalege") +
  theme_bw() +
  theme(axis.title = element_text(size = 15)) +
  NULL

msl_sperm_counts
#ggsave('plots/sperm_counts.pdf', height = 4, width = 4, dpi = 600, useDingbats = FALSE)

