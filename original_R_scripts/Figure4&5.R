library(ggpubr)
library(tidyverse)
library(visdat)
library(ggrepel)
library(egg)
library(ggbeeswarm)
library(RColorBrewer)


###### Themes 
############
my_theme <- theme_bw() +
  theme(axis.text.x = element_text(size=14), 
        axis.text.y = element_text(size=14), 
        strip.text.x = element_text(size = 14),
        axis.title = element_text(size = 14))   

# Set working directory 
# Working directory: original project root.


########### Figure 3 RNAseq
###################### 
data_RNAseq <- read_tsv("RNAseqTrimmed.tsv") %>% 
  select(Gene_name:RPKM_male) %>%
  rename(Reference = Gender) 

lib_rat <- sum(data_RNAseq$library_female)/sum(data_RNAseq$library_male)

data_RNAseq_norm <- data_RNAseq %>%
  # mutate(n_female = library_female/lib_rat) %>%
  # select(-library_female) %>%
  rename(Male = library_male) %>%
  rename(Female = library_female) %>%
  pivot_longer(Male:Female, values_to = "counts",  names_to = "speciment_sex") %>%
  mutate(counts = ifelse(speciment_sex == "Female", counts/0.9006773, counts)) %>%
  mutate(log_count = log10((counts*150)/Gene_length)) %>%
  mutate(log_count = ifelse(log_count > 0, log_count, 0))

######### calculate the proportion of the libraries
  data_RNAseq_norm %>% group_by(speciment_sex) %>%
    summarise(total_count = sum(counts))
  corr_coef = 1224405/1359427

data_RNAseq_norm %>% 
  ggplot(aes(x = Gene_name, y = log_count, fill = Reference)) + 
  geom_col(position = position_dodge(), alpha = 0.7,
           color = "black") + 
  scale_fill_brewer(palette = "Dark2") +
  my_theme +
  theme(axis.text.x = element_text(angle = 90, face = "italic")) + 
  facet_wrap( ~ speciment_sex, ncol = 1)

glimpse(data_RNAseq)

########### suppl
data_RNAseq_norm_MinF <- data_RNAseq_norm %>% 
  select(-counts) %>% 
  filter(Reference == "male") %>% 
  pivot_wider(names_from = "speciment_sex", values_from = "log_count") 
  
FigS1_MinF <- data_RNAseq_norm_MinF %>% 
  ggplot(aes(x = Male, y = Female)) + 
  geom_point(shape = 21, size = 3, fill = "#D95F02") +
  geom_smooth(method = "lm") + 
  geom_text_repel(aes(label = Gene_name, size = 4)) + 
  ylim(0,3.6) +
  xlim(0,5.5) +
  stat_regline_equation(aes(label =  paste(..eq.label.., ..rr.label.., sep = "~~~~"))) +
  my_theme

data_RNAseq_norm_FinM <- data_RNAseq_norm %>% 
  select(-counts) %>% 
  filter(Reference == "female") %>% 
  pivot_wider(names_from = "speciment_sex", values_from = "log_count") 

FigS1_FinM <- data_RNAseq_norm_FinM %>% 
  ggplot(aes(x = Female, y = Male)) + 
  geom_point(shape = 21, size = 3, fill = "#1B9E77") +
  geom_smooth(method = "lm") + 
  geom_text_repel(aes(label = Gene_name, size = 4)) + 
  ylim(0,3.6) +
  xlim(0,5.5) +
  stat_regline_equation(aes(label =  paste(..eq.label.., ..rr.label.., sep = "~~~~"))) +
  my_theme

RColorBrewer::brewer.pal(3, "Dark2")
ggarrange(FigS1_FinM, FigS1_MinF, ncol = 2)
