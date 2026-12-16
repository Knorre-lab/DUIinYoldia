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


########### Figure 7
######################

data_dist <- read_tsv("Mollusca_distances.tsv") %>% 
  mutate(Spec_name = str_replace(Species, "_", " ")) %>% 
  group_by(Spec_name) %>%
  mutate(mean_div = median(Divergence)) %>% 
  mutate(div_rank = ifelse(Spec_name == "Yoldia hyperborea", rank(Divergence), NA)) %>%
  ungroup() %>% 
  group_by(Gene) %>%
  fill(div_rank, .direction = "downup")

data_dist_co1 <- data_dist %>% 
  filter(Gene == "cob") %>%
  mutate(Species = str_replace(Species, "_", " ")) 
  

dNdS_dataset <- read_csv2("dNdS.csv")  %>%
  left_join(data_dist_co1, by = "Species") %>%
  mutate(w = as.double(w))
  
dNdS_dataset %>% filter(!is.na(Gene)) %>%
  ggplot(aes(x = Divergence, y = w, fill = Taxa.x)) + 
  geom_point(shape = 21, size = 3) + 
  my_theme + 
  facet_wrap(~ Sex)


dNdS_dataset %>% 
  ggplot(aes(x = Sex, y = w)) + 
  geom_violin(fill = "darkgrey", alpha = 0.5) + 
  geom_line(aes(x = Sex, y = w, group = Species)) + 
  geom_point(aes(fill = Taxa.x), shape = 21, alpha = 0.7, size = 5) +
  my_theme
  
################### remainings from script fork
data_dist_Y <- data_dist %>% filter(Species == "Yoldia hyperborea")


data_dist_MinMax <- data_dist %>%
  group_by(Spec_name, Taxa, mean_div) %>%
  summarise(min =  min(Divergence), max = max(Divergence))

data_dist %>% 
  ggplot(aes(y = reorder(Spec_name, mean_div))) + 
  geom_point(aes(x = Divergence, fill = as.factor(div_rank), group = Gene), 
             shape = 21, size = 5, alpha = 1) + 
  xlim(0, NA) + 
  scale_fill_viridis_d(option = "magma") + 
  my_theme +
  theme(axis.text.y = element_text(face = "italic")) 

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


rankCorrelations_aa <- data_dist_aa %>% group_by(Species) %>%
  arrange(Gene) %>% 
  summarise(rank_cor = cor.test(rY, Divergence, method = "kendall")$estimate, 
            Pvalue = cor.test(rY, Divergence, method = "kendall")$p.value, 
            mean_div = mean(mean_div))

write_csv(rankCorrelations_aa, "rankCorrelations_aa.csv")

rankCorrelations_aa %>% 
  ggplot(aes(x = Species, y = rank_cor, fill = mean_div)) + 
  geom_col() + 
  my_theme +
  theme(axis.text.x = element_text(angle=90, face = 'italic'))


