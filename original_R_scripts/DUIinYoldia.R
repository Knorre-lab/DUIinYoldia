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


########### Figure 1
######################

data_dist <- read_tsv("Mollusca_distances.tsv") %>% 
  mutate(Spec_name = str_replace(Species, "_", " ")) %>% 
  group_by(Spec_name) %>%
  mutate(mean_div = median(Divergence)) %>% 
  mutate(div_rank = ifelse(Spec_name == "Yoldia hyperborea", rank(Divergence), NA)) %>%
  ungroup() %>% 
  group_by(Gene) %>%
  fill(div_rank, .direction = "downup")



data_dist_Y <- data_dist %>% filter(Species == "Yoldia hyperborea")


data_dist_MinMax <- data_dist %>%
  group_by(Spec_name, Taxa, mean_div) %>%
  summarise(min =  min(Divergence), max = max(Divergence))

data_dist %>% 
  ggplot(aes(y = reorder(Spec_name, mean_div))) + 
  geom_point(aes(x = Divergence, fill = as.factor(div_rank), group = Gene), 
             shape = 21, size = 5, alpha = 1) + 
  # geom_linerange(data = data_dist_MinMax, 
  #                aes(ymin = min, ymax = max, group = Taxa, color = Taxa),
  #                size = 3, alpha = 0.3) +
  # geom_text(aes(label = Gene)) + 
  # geom_line(aes(group = Gene, color = Gene, x = Divergence), size = 2, alpha = 0.1) +
  # ggrepel::geom_text_repel(data = data_dist_Y, aes(label = Gene, x = Divergence)) +
  xlim(0, NA) + 
  scale_fill_viridis_d(option = "magma") + 
  # scale_fill_brewer(palette = "BrBG") +
  my_theme +
  theme(axis.text.y = element_text(face = "italic"))  # 
#   facet_wrap(~ Taxa, nrow = 1, scale = "free_x")

data_dist %>% ungroup() %>% distinct(Species, Taxa)
data_dist %>% filter(Species == "Yoldia hyperborea") %>% select(Gene, div_rank) %>%
  arrange(div_rank)

###### stats
data_dist_AnadA <- data_dist %>% filter(Species == "Anodonta_anatina")
rY <- data_dist_Y %>% arrange(Gene) %>% pull(Divergence)
rAA <- data_dist_AnadA %>% arrange(Gene) %>% pull(Divergence)

cor.test(rY, rAA, method = "kendall")

                                      
rankCorrelations <- data_dist %>% group_by(Species) %>%
  arrange(Gene) %>% 
  summarise(rank_cor = cor.test(rY, Divergence, method = "kendall")$estimate, 
            Pvalue = cor.test(rY, Divergence, method = "kendall")$p.value, 
            mean_div = mean(mean_div))

write_csv(rankCorrelations, "rankCorrelations_nucleotides.csv")

rankCorrelations %>% 
  ggplot(aes(x = Species, y = rank_cor, fill = mean_div)) + 
  geom_col() + 
  my_theme +
  theme(axis.text.x = element_text(angle=90, face = 'italic'))
  
?write_csv

########### Figure S1 aa distances
###################### 
data_dist_aa <- read_tsv("Mollusca_distances_aa.tsv") %>% 
  mutate(Spec_name = str_replace(Species, "_", " ")) %>% 
  group_by(Spec_name) %>%
  mutate(mean_div = median(Divergence)) %>% 
  mutate(div_rank = ifelse(Spec_name == "Yoldia hyperborea", rank(Divergence), NA)) %>%
  ungroup() %>% 
  group_by(Gene) %>%
  fill(div_rank, .direction = "downup")

data_dist_Y_aa <- data_dist_aa %>% filter(Species == "Yoldia hyperborea")
data_dist_MinMax_aa <- data_dist_aa %>%
  group_by(Spec_name, Taxa, mean_div) %>%
  summarise(min =  min(Divergence), max = max(Divergence))

data_dist_aa %>% 
  ggplot(aes(y = reorder(Spec_name, mean_div))) + 
  geom_point(aes(x = Divergence, fill = as.factor(div_rank), group = Gene), 
             shape = 21, size = 5, alpha = 1) + 
  # geom_linerange(data = data_dist_MinMax, 
  #                aes(ymin = min, ymax = max, group = Taxa, color = Taxa),
  #                size = 3, alpha = 0.3) +
  # geom_text(aes(label = Gene)) + 
  # geom_line(aes(group = Gene, color = Gene, x = Divergence), size = 2, alpha = 0.1) +
  # ggrepel::geom_text_repel(data = data_dist_Y, aes(label = Gene, x = Divergence)) +
  xlim(0, NA) + 
  scale_fill_viridis_d(option = "magma") + 
  # scale_fill_brewer(palette = "BrBG") +
  my_theme +
  theme(axis.text.y = element_text(face = "italic"))  # 
#   facet_wrap(~ Taxa, nrow = 1, scale = "free_x")

data_dist_aa %>% filter(Species == "Yoldia hyperborea") %>% select(Gene, div_rank) %>%
  arrange(div_rank)


########### Figure 2 dN/dS
###################### 

data_dNdS <- read_tsv("dN_dS.tsv") 
glimpse(data_dNdS)
data_dNdS <- data_dNdS %>% 
  mutate(Gene = factor(Gene, levels = 
                         c(
                           "cox1",
                           "cox3",
                           "nad4l",
                           "nad4",
                           "nad3",
                           "nad5",
                           "cob",
                           "cox2",
                           "nad1",
                           "nad6",
                           "atp6",
                           "nad2"
                         )))
unique(data_dNdS$Gene)

data_dNdS_Yoldia <- data_dNdS %>% filter(Species == "Yoldia hyperborea")
data_dNdS_Nuculana <- data_dNdS %>% filter(str_detect(Species, "Nuculana"))
  
data_dNdS %>%
  ggplot(aes(x = Gender, y = dN_dS, fill = Gender)) + 
  geom_boxplot(outlier.alpha = 0, alpha = 0.6) + 
  geom_beeswarm(shape = 21, size = 2, 
             alpha = 0.6,
             position = position_dodge(width = 0.75)) +
  scale_fill_brewer(palette = "Set2") + 
  geom_point(data = data_dNdS_Yoldia, 
             shape = 21, size = 4, 
             fill = "darkred", 
             alpha = 0.6,
             position = position_dodge(width = 0.75)) + 
    # geom_line(aes(group = Species, color = Species), alpha = 0.2) +
  geom_point(data = data_dNdS_Nuculana, 
             shape = 21, size = 4, 
             alpha = 0.6,
             fill = "darkblue", position = position_dodge(width = 0.75)) + 
  geom_line(aes(group = Species), alpha = 0.4) +
  my_theme +
  theme(axis.text.x = element_blank()) + 
  facet_wrap(  ~ Gene, nrow = 1)


cv_dN_dS <- data_dNdS %>% 
  group_by(Gene, Gender) %>%
  summarise(cv = sd(dN_dS, na.rm = TRUE)/mean(dN_dS, na.rm = TRUE))

cv_dN_dS %>% 
  ggplot(aes(x = Gender, y = cv)) + 
  geom_boxplot(alpha = 0.5) + 
  geom_beeswarm(size = 4, alpha = 0.5) + 
  geom_line(aes(group = Gene), alpha = 0.1) +
  my_theme
  
########### Figure s2 dN/dS model2
###################### 

data_dNdS_model2 <- read_tsv("dN_dS_model2.tsv")


########### Figure 3 RNAseq
###################### 
data_RNAseq <- read_tsv("RNAseqTrimmed.tsv") %>% 
  select(Gene_name:library_male) %>%
  rename(Reference = Gender) 

lib_rat <- sum(data_RNAseq$library_female)/sum(data_RNAseq$library_male)

data_RNAseq_norm <- data_RNAseq %>% 
  mutate(n_female = library_female/lib_rat) %>% 
  select(-library_female) %>% 
  rename(M = library_male) %>%
  rename(F = n_female) %>%
  pivot_longer(M:F, values_to = "counts",  names_to = "speciment_sex") %>%
  mutate(log_count = log2(counts)) %>% 
  mutate(log_count = ifelse(log_count > 0, log_count, 0)) 

data_RNAseq_norm %>% 
  ggplot(aes(x = Gene_name, y = log_count, fill = Reference)) + 
  geom_col(position = position_dodge(), alpha = 0.7,
           color = "black") + 
  scale_fill_brewer(palette = "Dark2") +
  my_theme +
  theme(axis.text.x = element_text(angle = 90, face = "italic")) + 
  facet_wrap( ~ speciment_sex, ncol = 1)

########### suppl
data_RNAseq_norm_MinF <- data_RNAseq_norm %>% 
  select(-counts) %>% 
  filter(Reference == "male") %>% 
  pivot_wider(names_from = "speciment_sex", values_from = "log_count") 
  
FigS1_MinF <- data_RNAseq_norm_MinF %>% 
  ggplot(aes(x = M, y = F)) + 
  geom_point(shape = 21, size = 3, fill = "#D95F02") +
  geom_smooth(method = "lm") + 
  geom_text_repel(aes(label = Gene_name, size = 4)) + 
  xlim(0,22) + 
  ylim(-5,17) +
  stat_regline_equation(aes(label =  paste(..eq.label.., ..rr.label.., sep = "~~~~"))) +
  my_theme

data_RNAseq_norm_FinM <- data_RNAseq_norm %>% 
  select(-counts) %>% 
  filter(Reference == "female") %>% 
  pivot_wider(names_from = "speciment_sex", values_from = "log_count") 

FigS1_FinM <- data_RNAseq_norm_FinM %>% 
  ggplot(aes(x = F, y = M)) + 
  geom_point(shape = 21, size = 3, fill = "#1B9E77") +
  geom_smooth(method = "lm") + 
  geom_text_repel(aes(label = Gene_name, size = 4)) + 
  xlim(0,22) +
  ylim(-5,17) +
  stat_regline_equation(aes(label =  paste(..eq.label.., ..rr.label.., sep = "~~~~"))) +
  my_theme

RColorBrewer::brewer.pal(3, "Dark2")
ggarrange(FigS1_FinM, FigS1_MinF)