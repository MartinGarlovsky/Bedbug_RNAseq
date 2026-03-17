library(tidyverse)

sperm_pres <- read_csv("data/wrangled/sperm_pres.csv") %>%
  pivot_longer(cols = 3:4, names_to = "tissue") %>%
  # some data wrangling/releveling
  mutate(Timepoint = base::as.factor(recode(Timepoint, virgin = "unmated")),
         Timepoint = fct_relevel(Timepoint, c("unmated", "0h", "1h", "3h", "6h", "24h")),
         tissue = gsub("Sperm_", "", x = tissue),
         tissue = base::as.factor(recode(tissue, LRT = "Lower reproductive tract", MSL = "Mesospermalege")),
         tissue = fct_relevel(tissue, c("Mesospermalege", "Lower reproductive tract")))

# plot the data
sperm_pres %>% filter(Timepoint != "unmated") %>%
  group_by(Timepoint, tissue) %>%
  summarise(mn = mean(value)) %>%

  ggplot(aes(x = Timepoint, y = mn * 100, fill = tissue)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)[c(3, 2, 1, 4)]) +
  #scale_y_continuous(labels = scales::percent) +
  labs(x = "Time after mating", y = "% females") +
  facet_wrap(~tissue, nrow = 1) +
  theme_bw() +
  theme(legend.position = "",
        legend.title = element_blank(),
        legend.background = element_blank(),
        strip.text = element_text(size = 20),
        axis.title = element_text(size = 15)) +
  NULL
#ggsave('plots/sperm_presence.pdf', height = 4, width = 7, dpi = 600, useDingbats = FALSE)
#ggsave('plots/sperm_presence.pdf', height = 2.2, width = 7, dpi = 600, useDingbats = FALSE)

# lineplot
sperm_pres %>% filter(Timepoint != "unmated") %>%
  group_by(Timepoint, tissue) %>%
  summarise(mn = mean(value)) %>% #mutate(mn = if_else(mn == 0, NA, mn)) %>%

  ggplot(aes(x = Timepoint, y = mn, colour = tissue)) +
  geom_line(aes(group = tissue), position = position_dodge(width = 0.5), lwd = 2) +
  #geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = MetBrewer::met.brewer("Johnson", 5)[c(3, 2, 1, 4)]) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "Time after mating", y = "% females") +
  #facet_wrap(~tissue, nrow = 1) +
  theme_bw() +
  theme(legend.position = "") +
  NULL

# filled barplots
sperm_pres %>% filter(Timepoint != "unmated") %>%
  group_by(Timepoint, tissue) %>%
  summarise(mn = mean(value)) %>%

  ggplot(aes(x = Timepoint, y = mn, fill = tissue)) +
  geom_col(position = "fill") +
  scale_fill_manual(values = MetBrewer::met.brewer("Johnson", 5)[c(3, 1, 2, 4)]) +
  theme_bw() +
  NULL
