dir.create('build',showWarnings=FALSE)
#!/usr/bin/env Rscript
# Reproduce Yoldia M-ORFan protein alignment + sequence logos from the FASTA file
# Requirements (once on user's computer):
# install.packages(c('ggplot2','ggseqlogo','patchwork'))
# Run from the repository root.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggseqlogo)
  library(patchwork)
})

args <- commandArgs(trailingOnly=FALSE)
farg <- grep('^--file=', args, value=TRUE)
dir <- if (length(farg)) dirname(normalizePath(sub('^--file=', '', farg[1]))) else getwd()

read_fasta_simple <- function(file) {
  x <- readLines(file, warn=FALSE)
  starts <- which(grepl('^>',x))
  names <- sub('^>\\s*', '', x[starts])
  ends <- c(starts[-1]-1,length(x))
  seqs <- vapply(seq_along(starts), function(i) {
    paste(x[(starts[i]+1):ends[i]], collapse='')
  }, character(1))
  stats::setNames(seqs,names)
}

seqs <- read_fasta_simple(file.path('data/orfan','orfan_all7_M_orf_proteins.fasta'))
stopifnot(length(unique(nchar(seqs)))==1L)
stopifnot('M_reference' %in% names(seqs))

residues <- strsplit('ACDEFGHIKLMNPQRSTVWY','')[[1]]

# Palette approximates amino-acid chemical-property coloring of the submitted Cadlina reference.
col_scheme <- c(
  A='#f0c248', C='#f0c248', D='#e77d87', E='#e77d87', F='#f0c248',
  G='#f0c248', H='#6a9ccc', I='#f0c248', K='#6a9ccc', L='#f0c248',
  M='#f0c248', N='#7dc8a5', P='#f0c248', Q='#7dc8a5', R='#6a9ccc',
  S='#7dc8a5', T='#7dc8a5', V='#f0c248', W='#f0c248', Y='#f0c248',
  X='#d7d9dc')

make_panel <- function(first,last) {
  cropped <- substring(seqs, first, last)
  aligned <- do.call(rbind, lapply(names(cropped), function(id) {
    x <- strsplit(cropped[[id]], '')[[1]]
    data.frame(sample=id, pos=first:last, residue=x, stringsAsFactors=FALSE)
  }))
  aligned$sample <- factor(aligned$sample, levels=rev(names(seqs)))
  aligned$sample <- factor(aligned$sample,
    levels=levels(aligned$sample),
    labels=gsub('M_reference','Y. hyperborea M (ref)',levels(aligned$sample),fixed=TRUE))

  p_align <- ggplot(aligned,aes(x=pos,y=sample)) +
    geom_tile(aes(fill=residue),width=0.98,height=0.98,color='white',linewidth=.25) +
    geom_text(aes(label=residue),size=2.7,color='#242424') +
    scale_fill_manual(values=col_scheme,drop=FALSE,guide='none') +
    scale_x_continuous(breaks=seq(first,last,5),expand=expansion(mult=0)) +
    labs(x='Amino-acid position',y=NULL) +
    theme_classic(base_family='Arial',base_size=11) +
    theme(axis.ticks.y=element_blank(),axis.line=element_blank(),axis.text.y=element_text(face='italic'))

  # Exclude reference from sequence logo and treat X (missing) as unknown,
  # rather than as a 21st amino acid. IMPORTANT: low coverage remains missing.
  observed <- lapply(seqs[names(seqs)!='M_reference'],function(x) {
    strsplit(substring(x,first,last),'')[[1]]
  })
  pfm <- matrix(0,nrow=length(residues),ncol=last-first+1,
    dimnames=list(residues,NULL))
  coverage <- integer(last-first+1)
  for (j in seq_len(ncol(pfm))) {
    calls <- vapply(observed,function(x)x[j],character(1))
    calls <- calls[calls %in% residues]
    coverage[j] <- length(calls)
    if (length(calls)) {
      tab <- table(calls)
      pfm[names(tab),j] <- as.numeric(tab)/sum(tab)
    }
  }

  # ggseqlogo supports position-frequency matrices; here each covered
  # position is normalized to frequency 1. Empty positions stay 0.
  p_logo <- ggseqlogo::ggseqlogo(pfm,method='prob',seq_type='aa',col_scheme='chemistry') +
    labs(x=NULL,y='Frequency',title=sprintf('M-ORFan residues %d-%d',first,last)) +
    theme_classic(base_family='Arial',base_size=11) +
    theme(plot.title=element_text(face='bold',hjust=0),axis.line.x=element_line())

  # Align the x scales with sequence positions; ggseqlogo uses 1..window_width.
  # To make axes comparable in the rendered page, the logo is printed over
  # the same window without gaps in the sequence alignment below.
  p_logo / p_align + plot_layout(heights=c(1.1,2.2))
}

p <- make_panel(1,40) / make_panel(41,80) / make_panel(81,119) +
  plot_layout(heights=c(1,1,1))

ggsave(file.path('build','Yoldia_ORFan_ggplot2_protein_logo.png'),p,
       width=17,height=15,units='in',dpi=200,bg='white')
ggsave(file.path('build','Yoldia_ORFan_ggplot2_protein_logo.pdf'),p,
       width=17,height=15,units='in',bg='white')

# Nucleotide alignment: all seven libraries plus the M reference, including N calls
nseqs <- read_fasta_simple(file.path('data/orfan','orfan_all7_M_orf_nt.fasta'))
stopifnot(length(unique(nchar(nseqs)))==1L)
nt_cols <- c(A='#7bc8a4',C='#5f9fd6',G='#f2c04a',T='#e58488',N='#d4d7db')
plot_nt <- function(first,last) {
  d <- do.call(rbind,lapply(names(nseqs), function(n) data.frame(
    sample=n,pos=first:last,residue=strsplit(substring(nseqs[[n]],first,last),'')[[1]])))
  d$sample <- factor(d$sample,levels=rev(names(nseqs)))
  ggplot(d,aes(x=pos,y=sample)) +
    geom_tile(aes(fill=residue),width=.98,height=.98,color='white',linewidth=.25) +
    geom_text(aes(label=residue),size=2.1,color='#242424') +
    scale_fill_manual(values=nt_cols,guide='none') +
    scale_x_continuous(breaks=seq(first,last,10),expand=expansion(mult=0)) +
    labs(x='Nucleotide position',y=NULL,title=paste('ORFan',first,'-',last,'nt')) +
    theme_classic(base_family='Arial') +
    theme(axis.ticks.y=element_blank(),axis.line=element_blank(),
          plot.title=element_text(face='bold'))
}
np <- wrap_plots(lapply(seq(1,360,60),function(i)plot_nt(i,i+59)),ncol=1)
ggsave(file.path('build','Yoldia_ORFan_ggplot2_nucleotide_alignment.png'),np,
       width=18,height=21,units='in',dpi=200,bg='white')
ggsave(file.path('build','Yoldia_ORFan_ggplot2_nucleotide_alignment.pdf'),np,
       width=18,height=21,units='in',bg='white')
