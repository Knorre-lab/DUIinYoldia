# Adapted from Circular_maps_r.R and the GC/skew section of CircularChromosome_gff.R.
# Run from the repository root with circlize installed.
library(circlize)
dir.create("build",showWarnings=FALSE)
for (stem in c("male","female","nuculana")) {
  path <- file.path("data/maps",stem)
  dna <- paste(readLines(paste0(path,".fa"),warn=FALSE)[-1],collapse="")
  n <- nchar(dna)
  features <- read.delim(paste0(path,".gff"),header=FALSE,quote="",fill=TRUE,
                         comment.char="#",col.names=paste0("V",1:10),row.names=NULL)
  f <- subset(features,V3 %in% c("gene","tRNA","rRNA"))
  lab <- sub(".*;gene=([^;]+).*","\\1",f$V9)
  lab <- sub(".*;product=([^;]+).*","\\1",lab)
  lab <- sub(" ribosomal RNA.*","",lab)
  lab <- sub("tRNA-","",lab)
  pdf(file.path("build",paste0("map_",stem,"_R.pdf")),width=9,height=9)
  circos.clear()
  circos.par(gap.degree=0,cell.padding=c(0,0,0,0),start.degree=90,track.height=.10)
  circos.initialize(stem,xlim=c(0,n))
  bed <- data.frame(id=stem,start=f$V4-1,end=f$V5,label=lab)
  circos.genomicLabels(bed,labels.column=4,side="outside",cex=.5)
  circos.track(ylim=c(0,1),bg.border=NA)
  cols <- c(gene="#52b69d",tRNA="#465673",rRNA="#ed924b")
  for (i in seq_len(nrow(f))) {
    circos.arrow(f$V4[i]-1,f$V5[i],y=.5,width=.44,arrow.head.width=.6,
      arrow.head.length=min(100,(f$V5[i]-f$V4[i]+1)*.4),
      arrow.position=ifelse(f$V7[i]=="+","end","start"),col=cols[f$V3[i]])
  }
  pos <- seq(100,n,by=100)
  chunks <- substring(paste0(dna,dna),pos-99,pos+100)
  count <- function(b) nchar(gsub(paste0("[^",b,"]"),"",chunks))
  a <- count("A"); tt <- count("T"); g <- count("G"); cc <- count("C")
  gc <- (g+cc)/(a+tt+g+cc)
  circos.track(ylim=c(0,max(gc)),bg.border=NA)
  circos.segments(pos,0*gc,pos,gc,col=ifelse(gc<=quantile(gc,.1),"lightblue","darkblue"),lwd=2)
  circos.track(ylim=c(-1,1),bg.border=NA)
  circos.lines(pos,(a-tt)/pmax(1,a+tt),col="orange")
  circos.lines(pos,(g-cc)/pmax(1,g+cc),col="red")
  if (stem!="nuculana") {
    depth <- read.delim(paste0(path,".depth.tsv"),header=FALSE)
    y <- log10(1+depth$V3)
    circos.track(ylim=c(0,max(y)),bg.border=NA)
    circos.lines(depth$V2,y,area=TRUE,col="#cc847c")
  }
  circos.clear()
  dev.off()
}
