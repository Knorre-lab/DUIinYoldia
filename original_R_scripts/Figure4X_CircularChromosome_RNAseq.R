
library(tidyverse)
library(RColorBrewer)
library(Biostrings)
library("biomaRt")
library(IRanges)
library(rtracklayer)
library(circlize)
library(zoo)
library(egg)


my_theme <- theme_bw() +
  theme(axis.text.x = element_text(size=14, angle=00,hjust=0.95,vjust=0.5), 
        axis.text.y = element_text(size=14), 
        strip.text.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.title.x = element_blank(),
        legend.position = "none")   

########################################################################  
#################################### FUNCTIONS
 
############################## 
################ Circular maps
# ############################## 
# 
# # ###### debug
# GenomeSize = GenomeSize_Nuc
# mtDNAfeatures = mtDNAfeatures_Nuc
# GC_data = GC_Nuc


mapMtDNA <- function (GenomeSize, mtDNAfeatures, RNAseq_cov) {
  ### BioCircus Yoldiia Male
  circos.clear()
  circos.par("gap.degree" = 0, 
             "cell.padding" = c(0, 0, 0, 0), 
             "start.degree" = 90,
             "track.height" = 0.1)
  circos.initialize("a", xlim = c(0, GenomeSize))
  # circos.track(ylim = c(0,1),bg.border = "red")
  
  BEDmtDNAfeatures <- mtDNAfeatures %>% 
    mutate(chr = "a") %>% 
    dplyr::select(chr, start, end, label)
  
  circos.genomicLabels(BEDmtDNAfeatures, 
                       labels.column = 4, 
                       side = "outside", 
                       # col = FeatureColor[mtDNAfeatures$type],
                       cex = 1)
  
  circos.info()
  
  circos.par("track.height" = 0.05)
  
  circos.track(ylim = c(0,1),bg.border = "white")
  for (row in 1:nrow(mtDNAfeatures)) 
  {arrowsize = ifelse(mtDNAfeatures$type[row] ==  "tRNA", 35, 100)
  circos.arrow(mtDNAfeatures$start[row],
               mtDNAfeatures$end[row], 
               y= 0.5,
               width = 0.8,
               arrow.head.width = 0.8,
               arrow.head.length =  arrowsize,
               arrow.position = ifelse(mtDNAfeatures$strand[row] == "+", "end", "start"),
               col = FeatureColor_YoM[mtDNAfeatures$type[row]]
  )
  }
  circos.track(ylim = c(0,1),bg.border = "white")
  
  circos.axis(h = "bottom", major.at = seq.int(0, GenomeSize, 2000), minor.ticks = 4)
  
  # # RNAseq track
  circos.par("cell.padding" = c(0, 0, 0, 0), 
             "track.height" = 0.15)
  circos.track(ylim = c(0,max(log10(RNAseq_cov$cov))))
  
  circos.barplot(pos = RNAseq_cov$pos, value = log10(RNAseq_cov$cov), 
                 bar_width = 8,
                 border = NA, 
               col =  "coral3")
           
  # circos.barplot( gc$GC, gc$start+25, bar_width = 40, border = NA, 
  #                 col = ifelse(gc$GC > mean(gc$GC), "blue", "orange")
  par(cex = 0.8)
  circos.yaxis(side = "right", labels.cex = 0.5)
  
 
  
}


###################################
###################### LOAD DATA
###################################

  #Set working directory & import files
  # Working directory: Genomes/ in the original project.
  
  #### Genomes
  mtDNA_fasta_YoF <- readDNAStringSet("Yoldia_female/Yoldia_female.fasta")
  mtDNA_fasta_YoM <- readDNAStringSet("Yoldia_male/Yoldia_male.fasta")
  
  ####RNAseq data
  # Working directory: original project root.
  RNAseq_YoF <- read_tsv("transcriptomic_coverage_female.txt")
  
  RNAseq_YoF_bin10 <- RNAseq_YoF %>% 
    mutate(pos100 = (pos+5) %/% 10) %>%
    group_by(pos100) %>%
    summarise(cov = mean(cov)) %>% 
    mutate(pos = pos100 * 10)

  RNAseq_YoM <- read_tsv("transcriptomic_coverage_male.txt")

  RNAseq_YoM_bin10 <- RNAseq_YoM %>% 
    mutate(pos100 = (pos+5) %/% 10) %>%
    group_by(pos100) %>%
    summarise(cov = mean(cov)) %>% 
    mutate(pos = pos100 * 10)  
 

  
  #####parse MtDNA genomic features
  # Working directory: Genomes/ in the original project.
  
  
  gff_YoM <- import.gff3("Yoldia_male/yoldia_male_featurerich.gff3") 
  gff_YoF <- import.gff3("Yoldia_female/yoldia_female_featurerich.gff3")
  unique(gff_YoM)
  
  mtDNAfeatures_YoM <- as.data.frame(ranges(gff_YoM)) %>% 
    cbind(as.data.frame(strand(gff_YoM))) %>%
    dplyr::rename(strand = value) %>%
    cbind(data.frame(type = gff_YoM$type,
                     Name = gff_YoM$Name,
                     gbkey = gff_YoM$gbkey,
                     gene = gff_YoM$gene,
                     product = gff_YoM$product)) %>%
    mutate(type = factor(type, levels= c("gene", "rRNA", "tRNA"))) %>%
    filter(!is.na(type)) %>%
    mutate(label = case_when(
      str_detect(product, "tRNA") ~ product,
      str_detect(product, "small subunit ribosomal RNA") ~ "SSU rRNA",
      str_detect(product, "large subunit ribosomal RNA") ~ "LSU rRNA",
      type == "gene"  ~ Name,
      TRUE ~ "CHECK IT!"
    ))
    
    mtDNAfeatures_YoF <- as.data.frame(ranges(gff_YoF)) %>%
      cbind(as.data.frame(strand(gff_YoF))) %>%
      dplyr::rename(strand = value) %>%
      cbind(data.frame(type = gff_YoF$type,
                       Name = gff_YoF$Name,
                       gbkey = gff_YoF$gbkey,
                       gene = gff_YoF$gene,
                       product = gff_YoF$product)) %>%
      mutate(type = factor(type, levels= c("gene", "rRNA", "tRNA"))) %>%
      filter(!is.na(type)) %>%
      mutate(label = case_when(
        str_detect(product, "tRNA") ~ product,
        str_detect(product, "12S ribosomal RNA") ~ "SSU rRNA",
        str_detect(product, "16S ribosomal RNA") ~ "LSU rRNA",
        type == "gene"  ~ Name,
        TRUE ~ "CHECK IT!"
      ))
 
      
  FeatureColor_YoM <- brewer.pal(length(levels(mtDNAfeatures_YoM$type)),"Set2") %>%
    set_names(levels(mtDNAfeatures_YoM$type))
  
  FeatureColor_YoF <- brewer.pal(length(levels(mtDNAfeatures_YoM$type)),"Set2") %>%
    set_names(levels(mtDNAfeatures_YoF$type))
  
  
  GenomeSize_YoM = length(mtDNA_fasta_YoM[[1]])
  sequence_YoM <- mtDNA_fasta_YoM
  GenomeSize_YoF = length(mtDNA_fasta_YoF[[1]])
  sequence_YoF <- mtDNA_fasta_YoF
 
 
  mapMtDNA(GenomeSize = GenomeSize_YoM, 
           mtDNAfeatures = mtDNAfeatures_YoM, 
           RNAseq_cov = RNAseq_YoM_bin10)
  mapMtDNA(GenomeSize = GenomeSize_YoF, 
           mtDNAfeatures = mtDNAfeatures_YoF, 
           RNAseq_cov = RNAseq_YoF_bin10)

