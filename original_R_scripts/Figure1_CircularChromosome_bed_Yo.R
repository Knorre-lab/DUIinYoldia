
library(tidyverse)
# library(Rbowtie2)
# library(Rsamtools)
library(RColorBrewer)
library(Biostrings)
library("biomaRt")
library(IRanges)
library(rtracklayer)
library(circlize)
# library(genbankr)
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
###############Calculate GC and skews ############################### 

############ #Analyze complete genome GCcontent v0.1
########### to fix: handling genome tail, overlapping window, ...
analyseGC <-function (window = 100, step = 100, fasta_file) {  
  GenomeSize = length(fasta_file[[1]])
  sequence <- fasta_file 
  steps <- GenomeSize %/% step
  
  GCcontent =  data.frame(pos = as.numeric(), 
                          GC = as.numeric(), 
                          ATskew = as.numeric(),
                          GCskew = as.numeric(),
                          coverage = as.numeric()
  )
  
  for (i in seq(1, steps))
  {
    
    
    position <- i*(step)
    chunk <- sequence[[1]][(position-(window/2)):
                             min((position+(window/2)),
                                 length(sequence[[1]]))]
    GC <- letterFrequency(chunk, "GC", as.prob = TRUE)
    Aa <- letterFrequency(chunk, "A")
    Tt <- letterFrequency(chunk, "T")
    Gg <- letterFrequency(chunk, "G")
    Cc <- letterFrequency(chunk, "C")
    ATskew <- (Aa-Tt)/(Aa+Tt) # AT skew = (A − T)/(A + T)
    GCskew <- (Gg-Cc)/(Gg+Cc)  # GC skew = (G − C)/(G + C)
    
    
    # 
    GCcontent <- rbind(GCcontent,
                       data.frame(pos = position, 
                                  GC = GC, 
                                  ATskew = ATskew, 
                                  GCskew = GCskew))
    # coverage = max(chunk_cov, 1)))
  }
  
  GCcontent <-GCcontent %>% mutate(cumulativeATskew = cumsum(GCcontent$ATskew)) %>%
    mutate(cumulativeGCskew = cumsum(GCcontent$GCskew))
  
  return(GCcontent)
  
}
#####################################################################



############################## 
################ Circular maps
# ############################## 
# 
# # ###### debug
# GenomeSize = GenomeSize_Nuc
# mtDNAfeatures = mtDNAfeatures_Nuc
# GC_data = GC_Nuc


mapMtDNA <- function (GenomeSize, mtDNAfeatures, GC_data) {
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
  # # GC track
  circos.par("cell.padding" = c(0, 0, 0, 0), 
             "track.height" = 0.15)
  circos.track(ylim = c(0,max(GC_data$GC)))
  

  
  circos.barplot(pos = GC_data$pos, value = GC_data$GC, 
                 bar_width = 80,
                 border = NA, 
               col = ifelse(GC_data$GC > quantile(GC_data$GC, probs = 0.1), "darkblue", "royalblue1"))
  # circos.barplot( gc$GC, gc$start+25, bar_width = 40, border = NA, 
  #                 col = ifelse(gc$GC > mean(gc$GC), "blue", "orange")
  par(cex = 0.8)
  circos.yaxis(side = "right", labels.cex = 0.5)
  
  
  ###### #AT skew track
  circos.track(ylim = c(-1,1))
  circos.lines(x = GC_data$pos, y = GC_data$ATskew, type = 'l', col = 'orange', lwd = 2)
  circos.segments(0, 0, max(GC_data$pos),0, type = "l", lwd = 1, lty = 2, col  = "red")
  circos.lines(x = GC_data$pos, y = GC_data$GCskew, type = 'l', col = 'red', lwd = 2)
  par(cex = 0.8)
  circos.yaxis(side = "left", labels.cex = 0.5)
  
}


###################################
###################### LOAD DATA
###################################

  #Set working directory & import files
  # Working directory: Genomes/ in the original project.
  dir()
  # mtDNA <- readGenBank("submission1.gb", ret.seq = TRUE)
  
  mtDNA_fasta_YoF <- readDNAStringSet("Yoldia_female/Yoldia_female.fasta")
  mtDNA_fasta_YoM <- readDNAStringSet("Yoldia_male/Yoldia_male.fasta")
  mtDNA_fasta_Nuc <- readDNAStringSet("Nucculana/Nucculana_cleared.fa")
  
    # mtDNA_fasta_Nuc <- readDNAStringSet("Nucculana_cleared.fa")

  
  #####parse MtDNA genomic features
  dir()
  
  gff_YoM <- import.gff3("Yoldia_male/yoldia_male_featurerich.gff3") 
  gff_YoF <- import.gff3("Yoldia_female/yoldia_female_featurerich.gff3")
  gff_Nuc <- read_tsv("Nucculana/Nuculana_feature_rich.gff")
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

    glimpse(gff_Nuc)
    unique(gff_Nuc$type)
    unique(mtDNAfeatures_YoF$product)
    
    
    mtDNAfeatures_Nuc <- gff_Nuc %>%
      mutate(type = factor(type, levels= c("gene", "rRNA", "tRNA", "rep_origin"))) %>%
      filter(!is.na(type))  %>%
      mutate(label = Name)
    
    
        
  FeatureColor_YoM <- brewer.pal(length(levels(mtDNAfeatures_YoM$type)),"Set2") %>%
    set_names(levels(mtDNAfeatures_YoM$type))
  
  FeatureColor_YoF <- brewer.pal(length(levels(mtDNAfeatures_YoM$type)),"Set2") %>%
    set_names(levels(mtDNAfeatures_YoF$type))
  
  FeatureColor_Nuc <- brewer.pal(length(levels(mtDNAfeatures_Nuc$type)),"Set2") %>%
    set_names(levels(mtDNAfeatures_Nuc$type))
  
  
  GenomeSize_YoM = length(mtDNA_fasta_YoM[[1]])
  sequence_YoM <- mtDNA_fasta_YoM
  GenomeSize_YoF = length(mtDNA_fasta_YoF[[1]])
  sequence_YoF <- mtDNA_fasta_YoF
  GenomeSize_Nuc= length(mtDNA_fasta_Nuc[[1]])
  sequence_Nuc <- mtDNA_fasta_Nuc
  
  GC_YoM <- analyseGC(fasta_file = sequence_YoM)
  GC_YoF <- analyseGC(fasta_file = sequence_YoF)
  GC_Nuc <- analyseGC(fasta_file = sequence_Nuc)
  
  mapMtDNA(GenomeSize = GenomeSize_YoM, mtDNAfeatures = mtDNAfeatures_YoM, GC_data = GC_YoM)
  mapMtDNA(GenomeSize = GenomeSize_YoF, mtDNAfeatures = mtDNAfeatures_YoF, GC_data = GC_YoF)
  mapMtDNA(GenomeSize = GenomeSize_Nuc, mtDNAfeatures = mtDNAfeatures_Nuc, GC_data = GC_Nuc)

