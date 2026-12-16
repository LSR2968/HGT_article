rm(list=ls())
setwd("/eaas/default/groups/ProHuShiX/home/xiashufen/hgt/meta/case_control/")

load("./data/meta_with_acc20261013.RData")

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)

meta <- valid_samples %>%
  mutate(ProjectID = ifelse(ProjectID %in% c("PRJNA531273", "PRJNA397112"),
                            "PRJNA531273+PRJNA397112", as.character(ProjectID)),
         Group = factor(ifelse(Disease == "Control", "Control", "Case"),
                        levels = c("Control", "Case")),
         Disease = as.character(Disease))


cohort_disease <- meta %>%
  filter(Group == "Case") %>%
  distinct(ProjectID, Disease)

meta$DiseaseDisplay <- cohort_disease$Disease[match(meta$ProjectID, cohort_disease$ProjectID)]
meta$DiseaseDisplay <- factor(meta$DiseaseDisplay, levels = unique(meta$DiseaseDisplay))
meta$Group <- factor(meta$Group, levels = c("Control", "Case"))

table(meta$Disease,meta$DiseaseDisplay)

count_df <- meta %>% count(DiseaseDisplay, Group)

p_count <- ggplot(count_df, aes(x = DiseaseDisplay, y = Group,
                                size = n, color = Group)) +
  geom_point(alpha = 0.85) +
  geom_text(aes(label = n), vjust = -1.1, show.legend = FALSE) +
  scale_size_area(max_size = 12, name = "Samples") +
  scale_color_manual(values = c(Control = "#2482BC", Case = "#E73133")) +
  labs(x = NULL, y = NULL, title = "Case and control sample counts") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "top")
p_count

geo_df <- meta %>%
  count(DiseaseDisplay, Continent) %>%
  complete(DiseaseDisplay, Continent, fill = list(n = 0)) %>%
  mutate(log_n = ifelse(n > 0, log10(n), NA_real_))

p_geo <- ggplot(geo_df, aes(x = Continent, y = DiseaseDisplay, fill = log_n)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(n > 0, n, "")), size = 3) +
  scale_fill_gradient(low = "#F4F7FB", high = "#2166AC",
                      na.value = "white", name = "log10(samples)") +
  labs(x = NULL, y = NULL, title = "Geographic distribution") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
p_geo


p_age <- ggplot(meta %>% filter(!is.na(Age)),
                aes(x = DiseaseDisplay, y = Age, fill = Group)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               outlier.size = 0.6, width = 0.7) +
  scale_fill_manual(values = c(Control = "#2482BC", Case = "#E73133")) +
  labs(x = NULL, y = "Age", title = "Age") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "top")
p_age

p_bmi <- ggplot(meta %>% filter(!is.na(BMI)),
                aes(x = DiseaseDisplay, y = BMI, fill = Group)) +
  geom_boxplot(position = position_dodge(width = 0.8),
               outlier.size = 0.6, width = 0.7) +
  scale_fill_manual(values = c(Control = "#2482BC", Case = "#E73133")) +
  labs(x = NULL, y = "BMI", title = "BMI") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "top")
p_bmi

gender_df <- meta %>%
  mutate(Gender = replace_na(as.character(Gender), "Unknown")) %>%
  count(DiseaseDisplay, Group, Gender) %>%
  group_by(DiseaseDisplay, Group) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

p_gender <- ggplot(gender_df, aes(x = DiseaseDisplay, y = prop, fill = Gender)) +
  geom_col(width = 0.75) +
  facet_wrap(~Group) +
  scale_y_continuous(labels = percent) +
  labs(x = NULL, y = "Sex (%)", title = "Sex distribution", fill = NULL) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        legend.position = "top")
p_gender

p_demo <- (p_age | p_bmi | p_gender)
p_figure1 <- (p_count | p_geo) / p_demo +
  plot_annotation(tag_levels = "A")

p_figure1

ggsave("./fig/Figure1/metadata.pdf",p_figure1,width = 12,height = 10)
