dir.create('build',showWarnings=FALSE)
#!/usr/bin/env Rscript
# Yoldia hyperborea: branch-specific omega / F and M among four specimens
# R/ggplot2 reconstruction of the reference-styled violin plot.
# To run: Rscript optional/R/omega.R
# Required: ggplot2. Inputs in data/omega.
# The source from the Google Sheets tab dN/dS_model1 is marked separately
# (diamonds) from new PAML model=2 pooled sample estimates (circles).
# Only the 4 new pooled samples enter the violin kernel density estimate.
# The polygons are precomputed on the LOG10 omega scale to reproduce the
# delivered plot exactly. Samples with fewer than three values show points only.

suppressPackageStartupMessages(library(ggplot2))
command <- commandArgs(trailingOnly=FALSE)
file_arg <- grep('^--file=',command,value=TRUE)
script_dir <- if(length(file_arg)) dirname(normalizePath(sub('^--file=','',file_arg[[1]]))) else getwd()

inputs <- function(filename) {
  file <- file.path('data/omega',filename)
  if(!file.exists(file)) stop('Missing file: ',file)
  read.csv(file,stringsAsFactors=FALSE,check.names=FALSE,na.strings=c('','NA'))
}
poly <- inputs('yoldia_omega_violin_polygons.csv')
data <- inputs('yoldia_omega_plot_positions.csv')
for(column in c('gene','mitotype','omega','x')) {
  if(!column %in% names(data)) stop('Missing column in data: ',column)
}
stopifnot(all(c('x_poly','omega_poly','group_id','mitotype') %in% names(poly)))
levels_m <- c('F','M')
poly$mitotype <- factor(poly$mitotype,levels=levels_m)
data$mitotype <- factor(data$mitotype,levels=levels_m)
order_genes <- read.csv('checks/S12_order.csv',check.names=FALSE)[[1]]
old_order <- unique(data$gene[order(data$x)])
offset <- function(g) match(g,order_genes) - match(g,old_order)
data$x <- data$x + offset(data$gene)
poly$x_poly <- poly$x_poly + offset(poly$gene)
sample_points <- data[data$sample!='Species',]
reference_points <- data[data$sample=='Species',]

x_genes <- data$gene_label[match(order_genes,data$gene)]
color_fills <- c(F='#E8B6B7',M='#C8B3CE')
color_dots <- c(F='#B45A61',M='#78618C')

p <- ggplot() +
  geom_polygon(data=poly,aes(x=x_poly,y=omega_poly,fill=mitotype,group=group_id),
               colour='#35343A',linewidth=0.55,alpha=0.90,show.legend=TRUE) +
  geom_point(data=sample_points,aes(x=x,y=omega,colour=mitotype),
             shape=16,size=2.95,alpha=.98,show.legend=FALSE) +
  geom_point(data=reference_points,aes(x=x,y=omega),
             shape=18,colour='#222222',size=4.0,show.legend=FALSE) +
  geom_point(data=reference_points,aes(x=x,y=omega,colour=mitotype),
             shape=18,size=3.0,show.legend=FALSE) +
  scale_x_continuous(limits=c(0.35,13.65),breaks=1:13,
                     labels=x_genes,expand=expansion(mult=0)) +
  scale_y_log10(limits=c(0.002,0.65),
                breaks=c(0.003,0.01,0.03,0.1,0.3),
                labels=c('0.003','0.01','0.03','0.1','0.3'),
                expand=expansion(mult=0)) +
  scale_fill_manual(values=color_fills,name='Mitotype',breaks=levels_m,drop=FALSE) +
  scale_colour_manual(values=color_dots,name='Mitotype',breaks=levels_m,guide='none') +
  labs(x='Mitochondrial gene',y='\u03c9 = dN/dS  (log\u2081\u2080 scale)',
       caption='Circles: pooled samples 647, 648, 664 and 665 (model 2)   |   Diamonds: Y. hyperborea species reference (model 1)') +
  theme_classic(base_family='sans',base_size=15) +
  theme(panel.grid=element_blank(),
        panel.background=element_rect(fill='white',colour=NA),
        plot.background=element_rect(fill='white',colour=NA),
        axis.line=element_line(colour='#1D1D1D',linewidth=1.0),
        axis.ticks=element_line(colour='#1D1D1D',linewidth=0.65),
        axis.text.x=element_text(colour='#171717',size=11.4,angle=42,hjust=1,vjust=1),
        axis.text.y=element_text(colour='#171717',size=13),
        axis.title.x=element_text(colour='#141414',face='bold',size=16,
                                  margin=margin(t=11)),
        axis.title.y=element_text(colour='#141414',face='bold',size=16,
                                  margin=margin(r=13)),
        legend.position='bottom',legend.direction='horizontal',
        legend.title=element_text(size=13),legend.text=element_text(size=12),
        plot.caption=element_text(hjust=0.5,size=10,colour='#525252',
                                  margin=margin(t=10)))

print(p)
ggsave(file.path('build','Yoldia_omega_violin_F_M_ggplot2.png'),p,
       width=17,height=8,units='in',dpi=185,bg='white')
ggsave(file.path('build','Yoldia_omega_violin_F_M_ggplot2.pdf'),p,
       width=17,height=8,units='in',useDingbats=FALSE,bg='white')
message('Wrote Yoldia_omega_violin_F_M_ggplot2.{png,pdf}')
